//! 编码 FTN：38.212 LDPC + QPSK + rRC/FTN 波形 + IB-DFE 软检测。
//!
//! 这条链只回答一个问题：把 FTN 拉到和 OFDM 同一个"净荷 bit/s/Hz"轴上，
//! 30% 的滚降和 `1/τ` 的符号率到底换成多少频谱效率、付多少 Eb/N0。
//!
//! 口径：
//! - 净荷速率 `R=K/N`（38.212 未速率匹配的母码）；
//! - 频谱效率 `SE = 2/(1+β)·R/τ`（QPSK 两比特一符号，固定带宽 `B=(1+β)/2T`）；
//! - 噪声按波形域加，`sigma` 与 `wave_core::add_awgn` 同口径（每维标准差）。
//!
//! 没有 CRC：单码块没有块级 CRC，`bler` 用"净荷逐位比对"当判据，叫 FER 更准。

use wave_core::Complex32;
use wave_fec::{BaseGraph, NrCode};
use wave_ftn::ibdfe::{ibdfe_shaped, ibdfe_shaped_prior};
use wave_ftn::{FtnConfig, autocorrelation, correlate, modulate};

/// 链路配置。
#[derive(Clone, Copy, Debug)]
pub struct FtnLinkConfig {
    /// 38.212 基图。
    pub bg: BaseGraph,
    /// lifting 大小。
    pub z: usize,
    /// FTN 参数（`tau=1` 就是 Nyquist）。
    pub ftn: FtnConfig,
    /// IB-DFE 反馈轮数（0 等价线性 MMSE）。
    pub iterations: usize,
    /// 频域块长。
    pub block: usize,
    /// 块边缘丢弃符号数。
    pub edge: usize,
    /// LDPC 解码迭代上限。
    pub decode_iters: usize,
    /// 外迭代次数：解码后重编码符号回灌 IB-DFE。
    pub outer_iterations: usize,
}

impl Default for FtnLinkConfig {
    fn default() -> Self {
        Self {
            bg: BaseGraph::Bg1,
            z: 64,
            ftn: FtnConfig::default(),
            iterations: 4,
            block: 512,
            edge: 32,
            decode_iters: 25,
            outer_iterations: 2,
        }
    }
}

/// 编码 FTN 链路。
pub struct FtnLink {
    cfg: FtnLinkConfig,
    code: NrCode,
    taps: Vec<f32>,
}

/// 一次接收的审计读数。
#[derive(Clone, Debug)]
pub struct FtnRx {
    /// LDPC 硬判决的净荷。
    pub payload: Vec<u8>,
    /// 是否收敛。
    pub converged: bool,
    /// 迭代次数。
    pub iterations: usize,
    /// 输入 LLR 与硬判符号方向一致的比例（0..=1）。
    pub llr_sign_agreement: f64,
    /// 实际用掉的外迭代次数。
    pub outer_iterations: usize,
}

impl FtnLink {
    /// 构造，`z` 必须是 38.212 的 lifting 值。
    #[must_use]
    pub fn new(cfg: FtnLinkConfig) -> Self {
        let code = NrCode::new(cfg.bg, cfg.z);
        let taps = autocorrelation(&cfg.ftn, 10);
        Self { cfg, code, taps }
    }

    /// 配置。
    #[must_use]
    pub fn config(&self) -> FtnLinkConfig {
        self.cfg
    }

    /// 母码速率 `K/N`。
    #[must_use]
    pub fn rate(&self) -> f64 {
        self.code.k() as f64 / self.code.n() as f64
    }

    /// 净荷比特数。
    #[must_use]
    pub fn k(&self) -> usize {
        self.code.k()
    }

    /// 码字比特数。
    #[must_use]
    pub fn n(&self) -> usize {
        self.code.n()
    }

    /// 频谱效率：`2/(1+β)·R/τ`，单位 bit/s/Hz。
    #[must_use]
    pub fn spectral_efficiency(&self) -> f64 {
        2.0 / (1.0 + f64::from(self.cfg.ftn.beta)) * self.rate() / f64::from(self.cfg.ftn.tau)
    }

    /// 每符号承载的比特数（QPSK 固定为 2）。
    #[must_use]
    pub const fn bits_per_symbol(&self) -> usize {
        2
    }

    /// 发送：编码 → QPSK → FTN 波形。
    #[must_use]
    pub fn transmit(&self, payload: &[u8]) -> Vec<Complex32> {
        assert_eq!(payload.len(), self.code.k(), "净荷长度必须等于 K");
        let cw = self.code.encode(payload);
        assert_eq!(cw.len(), self.code.n());
        let symbols: Vec<Complex32> = cw
            .as_chunks::<2>().0.iter()
            .map(|bits| {
                let amp = wave_ftn::AMP;
                Complex32::new(
                    if bits[0] == 0 { amp } else { -amp },
                    if bits[1] == 0 { amp } else { -amp },
                )
            })
            .collect();
        modulate(&symbols, &self.cfg.ftn)
    }

    /// 接收：相关 → IB-DFE → LLR → LDPC。
    ///
    /// `sigma` 是波形域每维噪声标准差；噪声方差按 `2σ²/sps` 折算到符号域。
    #[must_use]
    pub fn receive(&self, waveform: &[Complex32], sigma: f32) -> FtnRx {
        let correlated = correlate(waveform, &self.cfg.ftn, 10);
        let symbols = self.code.n() / 2;
        let y = &correlated.symbols[..correlated.symbols.len().min(symbols)];
        let noise_var = 2.0 * sigma * sigma / self.cfg.ftn.sps as f32;
        let mut prior: Option<Vec<Complex32>> = None;
        let mut decoded = self.code.decode_f32(&vec![0.0; self.code.n()], 0);
        let mut agree = 0.0;
        let mut outer_used = 0;
        for outer in 0..self.cfg.outer_iterations.max(1) {
            outer_used = outer + 1;
            let out = if let Some(ref p) = prior {
                ibdfe_shaped_prior(
                    y,
                    &self.taps,
                    noise_var,
                    self.cfg.iterations,
                    self.cfg.block,
                    self.cfg.edge,
                    p,
                )
            } else {
                ibdfe_shaped(
                    y,
                    &self.taps,
                    noise_var,
                    self.cfg.iterations,
                    self.cfg.block,
                    self.cfg.edge,
                )
            };
            let mut llr = Vec::with_capacity(symbols * 2);
            let mut agree_n = 0usize;
            let mut total = 0usize;
            for i in 0..symbols {
                let (symbol, pair) = if i < out.symbols.len() {
                    (out.symbols[i], out.llr[i])
                } else {
                    (Complex32::ZERO, [0.0, 0.0])
                };
                agree_n += usize::from((symbol.re >= 0.0) == (pair[0] >= 0.0));
                agree_n += usize::from((symbol.im >= 0.0) == (pair[1] >= 0.0));
                total += 2;
                llr.push(pair[0]);
                llr.push(pair[1]);
            }
            agree = agree_n as f64 / total as f64;
            decoded = self.code.decode_f32(&llr, self.cfg.decode_iters);
            if decoded.converged {
                break;
            }
            let payload = self.code.encode(&decoded.bits[..self.code.k()]);
            prior = Some(
                payload
                    .as_chunks::<2>().0.iter()
                    .map(|bits| {
                        let amp = wave_ftn::AMP;
                        Complex32::new(
                            if bits[0] == 0 { amp } else { -amp },
                            if bits[1] == 0 { amp } else { -amp },
                        )
                    })
                    .collect(),
            );
        }
        FtnRx {
            payload: decoded.bits[..self.code.k()].to_vec(),
            converged: decoded.converged,
            iterations: decoded.iterations,
            llr_sign_agreement: agree,
            outer_iterations: outer_used,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wave_core::Rng;

    fn payload(k: usize, seed: u64) -> Vec<u8> {
        let mut rng = Rng::new(seed);
        (0..k).map(|_| u8::from(rng.next_u64() & 1 == 1)).collect()
    }

    fn clean(ftn: FtnConfig) -> FtnRx {
        let link = FtnLink::new(FtnLinkConfig {
            ftn,
            ..FtnLinkConfig::default()
        });
        let payload = payload(link.k(), 0xA5);
        let waveform = link.transmit(&payload);
        let rx = link.receive(&waveform, 0.0);
        assert_eq!(rx.payload, payload, "无噪声链路应还原净荷");
        assert!(rx.converged);
        rx
    }

    #[test]
    fn rate_and_spectral_efficiency() {
        let link = FtnLink::new(FtnLinkConfig {
            ftn: FtnConfig {
                tau: 1.0,
                ..FtnConfig::default()
            },
            ..FtnLinkConfig::default()
        });
        assert!((link.rate() - (1408.0 / 4352.0)).abs() < 1e-6);
        let se = link.spectral_efficiency();
        assert!((se - 2.0 / 1.3 * link.rate()).abs() < 1e-6);
        let ftn = FtnLink::new(FtnLinkConfig::default());
        assert!(ftn.spectral_efficiency() > se, "τ<1 应换到更高 SE");
    }

    #[test]
    fn nyquist_clean_chain_is_exact() {
        clean(FtnConfig {
            tau: 1.0,
            ..FtnConfig::default()
        });
    }

    #[test]
    fn ftn_08_clean_chain_is_exact() {
        clean(FtnConfig {
            tau: 0.8,
            ..FtnConfig::default()
        });
    }

    #[test]
    fn ftn_07_clean_chain_is_exact() {
        clean(FtnConfig {
            tau: 0.7,
            ..FtnConfig::default()
        });
    }

    #[test]
    fn noise_degrades_but_high_snr_decodes() {
        let link = FtnLink::new(FtnLinkConfig {
            ftn: FtnConfig {
                tau: 0.8,
                ..FtnConfig::default()
            },
            ..FtnLinkConfig::default()
        });
        let payload = payload(link.k(), 0xB6);
        // 高 SNR：Eb/N0=20 dB 时 σ² = 4/(R·EbN0)。
        let sigma = (4.0 / (link.rate() * 100.0)).sqrt() as f32;
        let mut correct = 0usize;
        let mut rng = Rng::new(0xC7);
        for _ in 0..5 {
            let mut waveform = link.transmit(&payload);
            wave_core::add_awgn(&mut waveform, sigma, &mut rng);
            if link.receive(&waveform, sigma).payload == payload {
                correct += 1;
            }
        }
        assert!(correct >= 4, "20 dB 只解对 {correct}/5 帧");
    }
}
