//! 38.212 下行共享信道的一条端到端切片。
//!
//! 链路：TB -> CRC24A -> 码块分段/CRC24B -> LDPC -> filler/Ncb 速率匹配
//! -> QAM -> CP-OFDM（可选两径 + comb 导频估计）-> 软解映射 -> 软解速率
//! 匹配 -> LDPC 解码 -> CRC24B -> CRC24A。
//!
//! 只做理想同步、时不变信道；没有 HARQ 合并、没有 TBS_LBRM 高层推导。

use wave_core::{Complex32, Rng, add_awgn};
use wave_fec::{
    BaseGraph, TbSegmenter, append_crc24a, check_crc24a, check_crc24b,
};
use wave_ofdm::{CombPilots, Modulation, Tap, demap_llr, map_bits};

pub mod ftn;
pub mod harq;
pub use ftn::{FtnLink, FtnLinkConfig, FtnRx};
pub use harq::{HarqSession, HarqSessionConfig};

/// 一条链路的固定配置。
#[derive(Clone, Copy, Debug)]
pub struct LinkConfig {
    /// 基图。
    pub bg: BaseGraph,
    /// 传输块净荷位数 `A`（不含 TB CRC24A）。
    pub tb_bits: usize,
    /// 数据调制。
    pub modulation: Modulation,
    /// OFDM FFT 点数。
    pub fft: usize,
    /// CP 长度。
    pub cp: usize,
    /// comb 导频间隔。
    pub pilot_spacing: usize,
    /// 每帧 OFDM 符号数。
    pub ofdm_symbols: usize,
    /// 显式 `Ncb`；0 表示 `N-2Z`。
    pub ncb: usize,
    /// 冗余版本。
    pub rv: usize,
    /// LDPC 解码最大迭代轮数。
    pub iters: usize,
}

/// 发送端逐级审计结果。
#[derive(Clone, Debug)]
pub struct TxAudit {
    pub tb_crc_ok: bool,
    pub segment_count_ok: bool,
    pub segment_crc_ok: bool,
    pub filler_ok: bool,
    pub syndrome_ok: bool,
    pub rate_lengths_ok: bool,
    pub symbol_bits_ok: bool,
    pub clean_llr_ok: bool,
}

impl TxAudit {
    /// 所有检查都通过。
    #[must_use]
    pub fn all(&self) -> bool {
        self.tb_crc_ok
            && self.segment_count_ok
            && self.segment_crc_ok
            && self.filler_ok
            && self.syndrome_ok
            && self.rate_lengths_ok
            && self.symbol_bits_ok
            && self.clean_llr_ok
    }
}

/// 一帧发送数据及其中间量。
pub struct TxFrame {
    /// 原始净荷 `A` 位。
    pub tb: Vec<u8>,
    /// 加 TB CRC24A 后的 `B=A+24` 位。
    pub tb_crc: Vec<u8>,
    /// 每段 `Kb*Z` 信息位。
    pub infos: Vec<Vec<u8>>,
    /// 每段完整码字 `N`。
    pub codewords: Vec<Vec<u8>>,
    /// 每段速率匹配后的 `E_r` 位。
    pub matched: Vec<Vec<u8>>,
    /// 拼接后的码字比特，长度等于 QAM 符号数 × 每符号比特数。
    pub coded_bits: Vec<u8>,
    /// QAM 符号。
    pub symbols: Vec<Complex32>,
    /// 每帧 OFDM 时域样本。
    pub samples: Vec<Vec<Complex32>>,
}

/// 单个码块在接收端的状态。
#[derive(Clone, Debug)]
pub struct BlockRxStatus {
    /// 码块下标 `r`。
    pub r: usize,
    /// 该块速率匹配长度 `E_r`。
    pub e_bits: usize,
    /// 该块实际承载的净荷位数。
    pub payload_bits: usize,
    /// LDPC 是否收敛且输出长度完整。
    pub converged: bool,
    /// CRC24B 是否通过；`C=1` 时没有块 CRC，为 `None`。
    pub crc24b_ok: Option<bool>,
    /// 该块净荷相对发送侧的错误数；无法比较时为 `None`。
    pub payload_errors: Option<usize>,
    /// 该块净荷 BER；无法比较时为 `None`。
    pub payload_ber: Option<f64>,
}

impl BlockRxStatus {
    /// 该块是否成功：LDPC 收敛，且（如果有 CRC24B）CRC 通过。
    #[must_use]
    pub fn ok(&self) -> bool {
        self.converged && self.crc24b_ok.unwrap_or(true)
    }
}

/// 接收端结果。
#[derive(Clone, Debug)]
pub struct RxResult {
    /// 只有 TB CRC24A 通过时才给出净荷。
    pub tb: Option<Vec<u8>>,
    pub tb_crc_ok: bool,
    /// 速率匹配比特的硬判错误数。
    pub raw_errors: usize,
    /// 速率匹配比特的硬判 BER（不依赖 LDPC 是否成功）。
    pub raw_ber: f64,
    /// 已解出码块的净荷错误数；没有码块通过 CRC24B 时为 `None`。
    pub payload_errors: Option<usize>,
    /// 已解出码块的净荷 BER；没有码块通过 CRC24B 时为 `None`。
    pub payload_ber: Option<f64>,
    /// 逐码块状态，顺序与 `C` 段一致；即使整帧失败也保留。
    pub blocks: Vec<BlockRxStatus>,
    /// TB CRC24A 失败即 BLER。
    pub bler: bool,
    /// 导频估计的复噪声总方差（genie 时用调用方给的 `sigma2`）。
    pub noise_var: f32,
}

/// 信道估计方式。
#[derive(Clone, Copy, Debug)]
pub enum Estimator<'a> {
    /// 用 comb 导频做 LS/DFT 插值。
    Pilot,
    /// 已知抽头，直接取真实频响。
    Genie(&'a [Tap]),
}

/// 一条固定配置的链路。
pub struct Link {
    cfg: LinkConfig,
    seg: TbSegmenter,
    frame: CombPilots,
    ncb: usize,
    e_per_block: Vec<usize>,
}

impl Link {
    /// 构造链路；参数非法或一帧装不下每段至少一个 QAM 符号时 panic。
    #[must_use]
    pub fn new(cfg: LinkConfig) -> Self {
        assert!(cfg.tb_bits > 0, "TB 不能为空");
        assert!(cfg.iters > 0, "解码轮数必须为正");
        assert!(cfg.rv <= 3, "rv 只有 0..3");
        let seg = TbSegmenter::new(cfg.bg, cfg.tb_bits + 24);
        let frame = CombPilots::new(cfg.fft, cfg.cp, cfg.pilot_spacing, cfg.ofdm_symbols);
        let total_bits = frame.data_symbols() * cfg.modulation.bits_per_symbol();
        let e_per_block = split_e(total_bits, seg.c(), cfg.modulation.bits_per_symbol());
        assert!(
            e_per_block.iter().all(|&e| e > 0),
            "每段至少需要一个 QAM 符号"
        );
        let ncb = if cfg.ncb == 0 {
            seg.n() - 2 * seg.z()
        } else {
            cfg.ncb
        };
        assert!(ncb > 0 && ncb <= seg.n() - 2 * seg.z(), "Ncb 超出可用缓冲");
        Self {
            cfg,
            seg,
            frame,
            ncb,
            e_per_block,
        }
    }

    /// 按 38.212 5.4.2.1 的 LBRM 规则从 `TBS_LBRM` 推导 `Ncb`，再构造链路。
    ///
    /// `I_LBRM=0` 时等价于完整缓冲；`I_LBRM=1` 时用 `min(N, floor(TBS_LBRM/(C*2/3)))`。
    /// 这里只做 38.212 的 `N_ref`/`Ncb` 换算，`TBS_LBRM` 仍由高层显式给出。
    #[must_use]
    pub fn new_lbrm(cfg: LinkConfig, tbs_lbrm: usize, i_lbrm: bool) -> Self {
        let seg = TbSegmenter::new(cfg.bg, cfg.tb_bits + 24);
        let ncb = seg.lbrm_ncb(tbs_lbrm, i_lbrm).n_cb;
        assert!(ncb > 0, "LBRM 推导出的 Ncb 必须为正");
        Self::new(LinkConfig { ncb, ..cfg })
    }

    /// 配置。
    #[must_use]
    pub fn config(&self) -> LinkConfig {
        self.cfg
    }

    /// 每段速率匹配长度 `E_r`。
    #[must_use]
    pub fn e_per_block(&self) -> &[usize] {
        &self.e_per_block
    }

    /// 分段器。
    #[must_use]
    pub fn segmenter(&self) -> &TbSegmenter {
        &self.seg
    }

    /// 发送一帧。`tb.len()` 必须等于配置的 `tb_bits`。
    #[must_use]
    pub fn transmit(&self, tb: &[u8]) -> TxFrame {
        assert_eq!(tb.len(), self.cfg.tb_bits, "TB 长度与配置不一致");
        let tb_crc = append_crc24a(tb);
        let infos = self.seg.segment(&tb_crc);
        let codewords = self.seg.encode(&tb_crc);
        let matched = self.seg.encode_rate_matched(
            &tb_crc,
            &self.e_per_block,
            self.cfg.rv,
            self.cfg.modulation.bits_per_symbol(),
            self.ncb,
        );
        let coded_bits: Vec<u8> = matched.iter().flatten().copied().collect();
        let symbols = map_bits(&coded_bits, self.cfg.modulation);
        let samples = self.frame.modulate(&symbols);
        TxFrame {
            tb: tb.to_vec(),
            tb_crc,
            infos,
            codewords,
            matched,
            coded_bits,
            symbols,
            samples,
        }
    }

    /// 逐级检查发送端：TB CRC、分段数、每段 CRC24B、filler 位置、LDPC
    /// 校验、速率匹配长度、QAM 位数、干净软解符号。
    #[must_use]
    pub fn audit(&self, tx: &TxFrame) -> TxAudit {
        let seg = &self.seg;
        let code = wave_fec::NrCode::new_with_kb(self.cfg.bg, seg.z(), seg.kb());
        let tb_crc_ok = check_crc24a(&tx.tb_crc);
        let segment_count_ok = tx.infos.len() == seg.c()
            && tx.codewords.len() == seg.c()
            && tx.matched.len() == seg.c()
            && tx.infos.iter().all(|info| info.len() == seg.k_full());
        let segment_crc_ok = if seg.has_block_crc() {
            tx.infos.iter().all(|info| {
                let end = seg.cbz() + 24;
                end <= info.len() && check_crc24b(&info[..end])
            })
        } else {
            true
        };
        let filler_ok = tx
            .infos
            .iter()
            .all(|info| info[seg.filler_start(0)..].iter().all(|&b| b == 0));
        let syndrome_ok = tx.codewords.iter().all(|cw| code.syndrome_ok(cw));
        let rate_lengths_ok = tx
            .matched
            .iter()
            .zip(&self.e_per_block)
            .all(|(bits, &e)| bits.len() == e);
        let symbol_bits_ok = tx.coded_bits.len()
            == tx.symbols.len() * self.cfg.modulation.bits_per_symbol()
            && tx.symbols.len() == self.frame.data_symbols();
        let clean_llr_ok = {
            let llr = demap_llr(&tx.symbols, 1.0e-2, self.cfg.modulation);
            llr.iter()
                .zip(&tx.coded_bits)
                .all(|(&l, &b)| (l >= 0.0) == (b == 0))
        };
        TxAudit {
            tb_crc_ok,
            segment_count_ok,
            segment_crc_ok,
            filler_ok,
            syndrome_ok,
            rate_lengths_ok,
            symbol_bits_ok,
            clean_llr_ok,
        }
    }

    /// 过信道：每个 OFDM 符号先过抽头延迟线，再加复 AWGN。
    ///
    /// `sigma2` 是复噪声总方差 `E|n|²`，每维方差是 `sigma2/2`。
    #[must_use]
    pub fn propagate(
        &self,
        tx: &TxFrame,
        taps: &[Tap],
        sigma2: f32,
        rng: &mut Rng,
    ) -> Vec<Vec<Complex32>> {
        assert!(sigma2 >= 0.0, "噪声方差不能为负");
        let sigma = (sigma2 / 2.0).sqrt();
        tx.samples
            .iter()
            .map(|symbol| {
                let mut out = if taps.is_empty() {
                    symbol.clone()
                } else {
                    self.frame.ofdm().pass_channel(symbol, taps)
                };
                if sigma2 > 0.0 {
                    add_awgn(&mut out, sigma, rng);
                }
                out
            })
            .collect()
    }

    /// 接收一帧：OFDM 解调、信道估计/MMSE、QAM 软解、软解速率匹配、
    /// LDPC 解码、CRC24B、TB CRC24A。
    #[must_use]
    pub fn receive(
        &self,
        tx: &TxFrame,
        rx: &[Vec<Complex32>],
        estimator: Estimator<'_>,
        sigma2: f32,
    ) -> RxResult {
        assert_eq!(rx.len(), self.cfg.ofdm_symbols, "接收符号数不对");
        let grids = self.frame.demodulate(rx);
        let estimate = match estimator {
            Estimator::Pilot => self.frame.estimate(&grids),
            Estimator::Genie(taps) => self.frame.genie_estimate(taps, sigma2),
        };
        let equalized = self.frame.equalize(&grids, &estimate);
        let demap_sigma2 = match estimator {
            Estimator::Pilot => estimate.noise_var.max(1.0e-9),
            Estimator::Genie(_) => sigma2.max(1.0e-9),
        };
        let llr = demap_llr(&equalized, demap_sigma2, self.cfg.modulation);
        let raw_errors = llr
            .iter()
            .zip(&tx.coded_bits)
            .filter(|&(&l, &b)| (l >= 0.0) != (b == 0))
            .count();
        let raw_ber = raw_errors as f64 / tx.coded_bits.len() as f64;

        let mut llrs = Vec::with_capacity(self.seg.c());
        let mut cursor = 0usize;
        for &e in &self.e_per_block {
            llrs.push(llr[cursor..cursor + e].to_vec());
            cursor += e;
        }

        let qm = self.cfg.modulation.bits_per_symbol();
        let mut blocks = Vec::with_capacity(self.seg.c());
        let mut block_payloads = Vec::with_capacity(self.seg.c());
        let mut all_blocks_ok = true;
        for (r, &e) in self.e_per_block.iter().enumerate() {
            let actual = self.seg.payload_len(r);
            let block = self.seg.decode_rate_matched_block(
                r,
                &llrs[r],
                e,
                self.cfg.rv,
                qm,
                self.ncb,
                self.cfg.iters,
            );
            let (converged, crc24b_ok, payload) = match block {
                Some(block) => (block.converged, block.crc24b_ok, block.payload),
                None => (false, None, Vec::new()),
            };
            let payload_errors = if payload.len() >= actual {
                Some(
                    payload[..actual]
                        .iter()
                        .zip(&tx.infos[r][..actual])
                        .filter(|(a, b)| a != b)
                        .count(),
                )
            } else {
                None
            };
            let payload_ber =
                payload_errors.map(|errors| errors as f64 / actual as f64);
            if !(converged && crc24b_ok.unwrap_or(true)) {
                all_blocks_ok = false;
            }
            block_payloads.push(payload);
            blocks.push(BlockRxStatus {
                r,
                e_bits: e,
                payload_bits: actual,
                converged,
                crc24b_ok,
                payload_errors,
                payload_ber,
            });
        }
        let decoded = if all_blocks_ok {
            let mut frame = Vec::with_capacity(self.cfg.tb_bits + 24);
            for payload in &block_payloads {
                frame.extend_from_slice(payload);
            }
            Some(frame)
        } else {
            None
        };
        let (tb, tb_crc_ok, payload_errors, payload_ber) = match decoded {
            Some(frame) if frame.len() == self.cfg.tb_bits + 24 => {
                let crc_ok = check_crc24a(&frame);
                let errors = frame[..self.cfg.tb_bits]
                    .iter()
                    .zip(&tx.tb)
                    .filter(|(a, b)| a != b)
                    .count();
                let payload_ber = errors as f64 / self.cfg.tb_bits as f64;
                (
                    if crc_ok {
                        Some(frame[..self.cfg.tb_bits].to_vec())
                    } else {
                        None
                    },
                    crc_ok,
                    Some(errors),
                    Some(payload_ber),
                )
            }
            _ => (None, false, None, None),
        };
        RxResult {
            tb,
            tb_crc_ok,
            raw_errors,
            raw_ber,
            payload_errors,
            payload_ber,
            blocks,
            bler: !tb_crc_ok,
            noise_var: estimate.noise_var,
        }
    }
}

/// 38.212 5.4.2 的 `E` 分块：前 `C-rem` 段取 floor，后 `rem` 段取 ceil，
/// 单位是 `Qm` 个比特。保证 `sum(E_r) == total` 且每段是 `Qm` 的整数倍。
fn split_e(total: usize, c: usize, qm: usize) -> Vec<usize> {
    assert!(c > 0 && qm > 0);
    let units = total / qm;
    let base = units / c;
    let rem = units % c;
    (0..c)
        .map(|r| (base + usize::from(r >= c - rem)) * qm)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn payload(n: usize, seed: u64) -> Vec<u8> {
        let mut rng = Rng::new(seed);
        (0..n).map(|_| u8::from(rng.next_u64() & 1 == 1)).collect()
    }

    fn awgn_cfg() -> LinkConfig {
        LinkConfig {
            bg: BaseGraph::Bg1,
            tb_bits: 476,
            modulation: Modulation::Qpsk,
            fft: 64,
            cp: 16,
            pilot_spacing: 4,
            ofdm_symbols: 22,
            ncb: 0,
            rv: 0,
            iters: 20,
        }
    }

    #[test]
    fn lbrm_constructor_derives_ncb_from_tbs_lbrm() {
        let cfg = LinkConfig {
            bg: BaseGraph::Bg1,
            tb_bits: 9000,
            modulation: Modulation::Qpsk,
            fft: 64,
            cp: 16,
            pilot_spacing: 4,
            ofdm_symbols: 160,
            ncb: 0,
            rv: 0,
            iters: 20,
        };
        let link = Link::new_lbrm(cfg, 10_000, true);
        assert_eq!(link.segmenter().c(), 2);
        assert_eq!(link.config().ncb, 7500, "LBRM 限幅 Ncb 未写入链路配置");
        assert_eq!(
            link.segmenter().lbrm_ncb(10_000, true).n_cb,
            link.config().ncb
        );

        let full = Link::new_lbrm(cfg, 0, false);
        assert_eq!(
            full.config().ncb,
            full.segmenter().n() - 2 * full.segmenter().z()
        );
        assert!(link.config().ncb < full.config().ncb);
    }

    #[test]
    fn audit_checks_every_stage_and_catches_bad_tb_crc() {
        let link = Link::new(awgn_cfg());
        assert_eq!(link.segmenter().c(), 1);
        assert_eq!(link.segmenter().filler(0), 28);
        let tx = link.transmit(&payload(476, 0x1234));
        let audit = link.audit(&tx);
        assert!(audit.all(), "干净发送链路审计失败: {audit:?}");
        assert_eq!(tx.matched[0].len(), link.e_per_block()[0]);
        assert_eq!(tx.coded_bits.len(), 47 * 22 * 2);

        let mut bad = link.transmit(&payload(476, 0x5678));
        bad.tb_crc[0] ^= 1;
        assert!(!link.audit(&bad).all(), "TB CRC 位翻转未被审计发现");
    }

    #[test]
    fn awgn_end_to_end_uses_pilot_and_passes_tb_crc() {
        let link = Link::new(awgn_cfg());
        let tb = payload(476, 0x0bad_f00d);
        let tx = link.transmit(&tb);
        assert!(link.audit(&tx).all());
        let mut rng = Rng::new(0x5eed_1234);
        let rx = link.propagate(&tx, &[], 1.0e-4, &mut rng);
        let out = link.receive(&tx, &rx, Estimator::Pilot, 1.0e-4);
        assert!(out.tb_crc_ok, "AWGN 高 SNR 应通过 TB CRC: {out:?}");
        assert_eq!(out.tb.as_deref(), Some(tb.as_slice()));
        assert!(!out.bler);
        assert!(out.payload_ber.unwrap_or(1.0) < 1.0e-6);
        assert_eq!(out.blocks.len(), 1);
        assert!(out.blocks[0].ok());
        assert!(out.blocks[0].crc24b_ok.is_none(), "C=1 没有块 CRC");
    }

    #[test]
    fn multipath_end_to_end_uses_pilot_estimate() {
        let link = Link::new(awgn_cfg());
        let tb = payload(476, 0x3141_5926);
        let tx = link.transmit(&tb);
        assert!(link.audit(&tx).all());
        let taps = [
            Tap {
                delay: 0,
                gain: Complex32::new(1.0, 0.0),
            },
            Tap {
                delay: 3,
                gain: Complex32::new(0.5, -0.2),
            },
        ];
        let mut rng = Rng::new(0x2718_2818);
        let rx = link.propagate(&tx, &taps, 0.02, &mut rng);
        let out = link.receive(&tx, &rx, Estimator::Pilot, 0.02);
        assert!(out.tb_crc_ok, "两径导频估计应通过 TB CRC: {out:?}");
        assert_eq!(out.tb.as_deref(), Some(tb.as_slice()));
    }

    #[test]
    fn bg2_small_block_filler_and_ncb_are_exercised() {
        let cfg = LinkConfig {
            bg: BaseGraph::Bg2,
            tb_bits: 276,
            modulation: Modulation::Qpsk,
            fft: 64,
            cp: 16,
            pilot_spacing: 4,
            ofdm_symbols: 16,
            ncb: 0,
            rv: 1,
            iters: 20,
        };
        let link = Link::new(cfg);
        assert_eq!(link.segmenter().kb(), 8);
        assert!(link.segmenter().filler(0) > 0);
        let tx = link.transmit(&payload(276, 0xabcd));
        assert!(link.audit(&tx).all());
        let mut rng = Rng::new(0x1111);
        let rx = link.propagate(&tx, &[], 1.0e-4, &mut rng);
        let out = link.receive(&tx, &rx, Estimator::Pilot, 1.0e-4);
        assert!(out.tb_crc_ok, "BG2 小码块端到端失败: {out:?}");
        assert_eq!(out.tb.as_deref(), Some(payload(276, 0xabcd).as_slice()));
    }

    #[test]
    fn bg1_two_blocks_end_to_end_awgn() {
        let cfg = LinkConfig {
            bg: BaseGraph::Bg1,
            tb_bits: 9000,
            modulation: Modulation::Qpsk,
            fft: 64,
            cp: 16,
            pilot_spacing: 4,
            ofdm_symbols: 160,
            ncb: 0,
            rv: 0,
            iters: 24,
        };
        let link = Link::new(cfg);
        assert_eq!(link.segmenter().c(), 2);
        assert!(link.segmenter().has_block_crc());
        assert_eq!(link.e_per_block().len(), 2);
        let probe = link.transmit(&payload(9000, 7));
        assert_eq!(
            link.e_per_block().iter().sum::<usize>(),
            probe.coded_bits.len()
        );
        let tb = payload(9000, 0x9000);
        let tx = link.transmit(&tb);
        let audit = link.audit(&tx);
        assert!(audit.all(), "两段发送审计失败: {audit:?}");
        assert_eq!(tx.infos.len(), 2);
        assert_eq!(tx.codewords.len(), 2);
        assert_eq!(tx.matched.len(), 2);
        let mut rng = Rng::new(0x9001);
        let rx = link.propagate(&tx, &[], 1.0e-4, &mut rng);
        let out = link.receive(&tx, &rx, Estimator::Pilot, 1.0e-4);
        assert!(out.tb_crc_ok, "两段 AWGN 应通过 TB CRC: {out:?}");
        assert_eq!(out.tb.as_deref(), Some(tb.as_slice()));
        assert!(!out.bler);
        assert_eq!(out.blocks.len(), 2);
        for (r, block) in out.blocks.iter().enumerate() {
            assert_eq!(block.r, r);
            assert_eq!(block.e_bits, link.e_per_block()[r]);
            assert_eq!(block.payload_bits, link.segmenter().payload_len(r));
            assert_eq!(block.crc24b_ok, Some(true), "r={r}");
            assert_eq!(block.payload_errors, Some(0), "r={r}");
            assert!(block.ok(), "r={r}");
        }
    }

    #[test]
    fn multi_frame_two_block_status_is_consistent_with_bler() {
        let cfg = LinkConfig {
            bg: BaseGraph::Bg1,
            tb_bits: 9000,
            modulation: Modulation::Qpsk,
            fft: 64,
            cp: 16,
            pilot_spacing: 4,
            ofdm_symbols: 160,
            ncb: 0,
            rv: 0,
            iters: 24,
        };
        let link = Link::new(cfg);
        assert_eq!(link.segmenter().c(), 2);
        let mut rng = Rng::new(0x9006);
        let mut failed_frames = 0usize;
        let mut block_fail = [0usize; 2];
        let frames = 12usize;
        for frame in 0..frames {
            let tb = payload(9000, 0x9007 + frame as u64);
            let tx = link.transmit(&tb);
            let rx = link.propagate(&tx, &[], 0.05, &mut rng);
            let out = link.receive(&tx, &rx, Estimator::Pilot, 0.05);
            assert_eq!(out.blocks.len(), 2, "frame={frame}");
            let any_bad = out.blocks.iter().any(|block| !block.ok());
            assert_eq!(
                out.bler, any_bad,
                "整体 BLER 必须等于任一块失败: frame={frame} {out:?}"
            );
            if out.bler {
                failed_frames += 1;
            }
            for (r, block) in out.blocks.iter().enumerate() {
                if !block.ok() {
                    block_fail[r] += 1;
                }
                assert!(block.crc24b_ok.is_some(), "C=2 必须有块 CRC");
            }
        }
        assert_eq!(failed_frames, 0, "高 SNR 下不应有帧失败");
        assert_eq!(block_fail, [0usize; 2], "高 SNR 下不应有块失败");
    }

    #[test]
    fn bg1_two_blocks_genie_with_larger_fft() {
        let cfg = LinkConfig {
            bg: BaseGraph::Bg1,
            tb_bits: 9000,
            modulation: Modulation::Qpsk,
            fft: 128,
            cp: 32,
            pilot_spacing: 4,
            ofdm_symbols: 128,
            ncb: 0,
            rv: 2,
            iters: 24,
        };
        let link = Link::new(cfg);
        assert_eq!(link.segmenter().c(), 2);
        let tb = payload(9000, 0x9002);
        let tx = link.transmit(&tb);
        assert!(link.audit(&tx).all());
        let taps = [
            Tap {
                delay: 0,
                gain: Complex32::new(1.0, 0.0),
            },
            Tap {
                delay: 5,
                gain: Complex32::new(0.3, -0.1),
            },
        ];
        let mut rng = Rng::new(0x9003);
        let rx = link.propagate(&tx, &taps, 0.01, &mut rng);
        let out = link.receive(&tx, &rx, Estimator::Genie(&taps), 0.01);
        assert!(out.tb_crc_ok, "128 FFT 两段 genie 应通过: {out:?}");
        assert_eq!(out.tb.as_deref(), Some(tb.as_slice()));
    }

    #[test]
    fn audit_catches_segment_crc_and_filler_mutations() {
        let cfg = LinkConfig {
            bg: BaseGraph::Bg1,
            tb_bits: 9000,
            modulation: Modulation::Qpsk,
            fft: 64,
            cp: 16,
            pilot_spacing: 4,
            ofdm_symbols: 160,
            ncb: 0,
            rv: 0,
            iters: 24,
        };
        let link = Link::new(cfg);
        let mut tx = link.transmit(&payload(9000, 0x9004));
        assert!(link.audit(&tx).all());
        tx.infos[1][37] ^= 1;
        let audit = link.audit(&tx);
        assert!(!audit.segment_crc_ok, "段 1 的 CRC24B 位翻转应被发现");
        assert!(!audit.all());
        let mut tx = link.transmit(&payload(9000, 0x9005));
        let filler_start = link.segmenter().filler_start(0);
        tx.infos[0][filler_start] ^= 1;
        let audit = link.audit(&tx);
        assert!(!audit.filler_ok, "filler 非零应被发现");
        assert!(!audit.all());
    }

    #[test]
    fn split_e_preserves_total_and_qm_quantization() {
        for c in 1..=4usize {
            for qm in [2usize, 4, 6] {
                for units in [1usize, 2, 3, 7, 16, 47 * 22] {
                    let total = units * qm;
                    let e = split_e(total, c, qm);
                    assert_eq!(e.len(), c);
                    assert_eq!(e.iter().sum::<usize>(), total, "c={c} qm={qm}");
                    assert!(e.iter().all(|&x| x % qm == 0), "c={c} qm={qm}");
                }
                for total in [0usize, qm, 2 * qm + qm / 2] {
                    if total % qm == 0 {
                        let e = split_e(total, c, qm);
                        assert_eq!(e.iter().sum::<usize>(), total);
                    }
                }
            }
        }
    }

    #[test]
    #[should_panic(expected = "Ncb 超出可用缓冲")]
    fn link_rejects_out_of_range_ncb() {
        let mut cfg = awgn_cfg();
        cfg.ncb = 10_000_000;
        let _ = Link::new(cfg);
    }
}

