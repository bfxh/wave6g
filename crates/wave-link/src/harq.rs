//! 跨帧 HARQ 会话：ACK 清空、RV 序列、CBG 重传与资源记账。
//!
//! 这一层把 `CbHarqBuffer` 按码块组织起来，判"帧成功"用 **TB CRC24A**，
//! 而不是只看码块 CRC24B。CBG 模式下重传只发失败块，记账按"实际发送的
//! 编码比特"和"折算的 OFDM 符号"两列给出。
//!
//! 边界：资源映射是折算（`ceil(E / (data_bins*bps))`），不是真实 RE 映射；
//! 信道是每块独立的 AWGN，不做衰落。

use wave_fec::{BaseGraph, BlockDecode, CbHarqBuffer, TbSegmenter, append_crc24a, check_crc24a};

/// 会话配置。
#[derive(Clone, Debug)]
pub struct HarqSessionConfig {
    /// 基图。
    pub bg: BaseGraph,
    /// TB 比特数（含 24 位 CRC24A）。
    pub tb_bits: usize,
    /// 每块速率匹配后的比特数 `E`。
    pub e_per_block: Vec<usize>,
    /// 软缓冲上限 `Ncb`；0 表示不限制。
    pub ncb: usize,
    /// 调制阶数（QPSK=2）。
    pub qm: usize,
    /// 一个 OFDM 符号的数据比特数（用于资源折算）。
    pub bits_per_ofdm_symbol: usize,
}

/// 一次 HARQ 会话。
pub struct HarqSession {
    seg: TbSegmenter,
    buffers: Vec<CbHarqBuffer>,
    config: HarqSessionConfig,
    transmitted_bits: usize,
    transmitted_blocks: usize,
}

impl HarqSession {
    /// 构造。
    #[must_use]
    pub fn new(config: HarqSessionConfig) -> Self {
        let seg = TbSegmenter::new(config.bg, config.tb_bits);
        assert_eq!(
            config.e_per_block.len(),
            seg.c(),
            "E 的块数和分段数必须一致"
        );
        let buffers = (0..seg.c()).map(|_| CbHarqBuffer::new(&seg)).collect();
        Self {
            seg,
            buffers,
            config,
            transmitted_bits: 0,
            transmitted_blocks: 0,
        }
    }

    /// 分段器。
    #[must_use]
    pub fn segmenter(&self) -> &TbSegmenter {
        &self.seg
    }

    /// 清空所有软缓冲（ACK 或新 TB 开始）。
    pub fn reset(&mut self) {
        for buffer in &mut self.buffers {
            buffer.reset();
        }
        self.transmitted_bits = 0;
        self.transmitted_blocks = 0;
    }

    /// 发送并合并第 `r` 块的 LLR；返回该块累计的传输轮次。
    pub fn push_block(&mut self, r: usize, llr: &[f32], rv: usize) -> usize {
        let e = self.config.e_per_block[r];
        let ncb = if self.config.ncb == 0 {
            self.seg.n() - 2 * self.seg.z()
        } else {
            self.config.ncb
        };
        assert!(
            self.buffers[r].push(&self.seg, r, llr, e, rv, self.config.qm, ncb),
            "块 {r} 的 LLR 长度或 RV 不合法"
        );
        self.transmitted_bits += e;
        self.transmitted_blocks += 1;
        self.buffers[r].rounds()
    }

    /// 解码第 `r` 块。
    #[must_use]
    pub fn decode_block(&self, r: usize, iters: usize) -> Option<BlockDecode> {
        self.buffers[r].decode(&self.seg, r, iters)
    }

    /// 逐块状态。
    #[must_use]
    pub fn decode_blocks(&self, iters: usize) -> Vec<Option<BlockDecode>> {
        (0..self.seg.c())
            .map(|r| self.decode_block(r, iters))
            .collect()
    }

    /// 重组 TB 并校验 CRC24A；任一块失败或 CRC 不过返回 `None`。
    #[must_use]
    pub fn decode_tb(&self, iters: usize) -> Option<Vec<u8>> {
        let mut tb = Vec::with_capacity(self.config.tb_bits);
        for r in 0..self.seg.c() {
            let block = self.decode_block(r, iters)?;
            if !block.ok() {
                return None;
            }
            tb.extend_from_slice(&block.payload);
        }
        check_crc24a(&tb).then_some(tb)
    }

    /// 已经发送的编码比特数。
    #[must_use]
    pub const fn transmitted_bits(&self) -> usize {
        self.transmitted_bits
    }

    /// 已经发送的码块数。
    #[must_use]
    pub const fn transmitted_blocks(&self) -> usize {
        self.transmitted_blocks
    }

    /// 折算的 OFDM 符号数。
    #[must_use]
    pub fn ofdm_symbols(&self) -> usize {
        let per_symbol = self.config.bits_per_ofdm_symbol.max(1);
        self.transmitted_bits.div_ceil(per_symbol)
    }

    /// 把净荷加上 CRC24A，得到可直接喂给会话的 TB。
    #[must_use]
    pub fn build_tb(&self, payload: &[u8]) -> Vec<u8> {
        assert_eq!(
            payload.len() + 24,
            self.config.tb_bits,
            "净荷长度应为 tb_bits-24"
        );
        append_crc24a(payload)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wave_core::Rng;
    
    fn config() -> HarqSessionConfig {
        let _seg = TbSegmenter::new(BaseGraph::Bg1, 500);
        HarqSessionConfig {
            bg: BaseGraph::Bg1,
            tb_bits: 500,
            e_per_block: vec![2000],
            ncb: 0,
            qm: 2,
            bits_per_ofdm_symbol: 96,
        }
    }

    #[test]
    fn clean_tb_passes_crc() {
        let mut session = HarqSession::new(config());
        let seg = session.segmenter();
        let c = seg.c();
        let payload = vec![1u8; 476];
        let tb = session.build_tb(&payload);
        let ncb = seg.n() - 2 * seg.z();
        let bits = seg.encode_rate_matched(&tb, &[2000], 0, 2, ncb);
        let llr: Vec<f32> = bits[0]
            .iter()
            .map(|&b| if b == 0 { 6.0 } else { -6.0 })
            .collect();
        assert_eq!(session.push_block(0, &llr, 0), 1);
        assert_eq!(c, 1);
        assert_eq!(session.decode_tb(20), Some(tb.clone()));
    }

    #[test]
    fn cbg_retransmits_only_failed_block() {
        let cfg = HarqSessionConfig {
            bg: BaseGraph::Bg1,
            tb_bits: 9000,
            e_per_block: vec![6000, 6000],
            ncb: 0,
            qm: 2,
            bits_per_ofdm_symbol: 96,
        };
        let mut session = HarqSession::new(cfg);
        let seg = session.segmenter();
        assert_eq!(seg.c(), 2);
        let payload: Vec<u8> = (0..9000 - 24).map(|i| u8::from(i % 3 == 0)).collect();
        let tb = session.build_tb(&payload);
        let e = [6000usize, 6000];

        let ncb = seg.n() - 2 * seg.z();
        let bits = seg.encode_rate_matched(&tb, &e, 0, 2, ncb);
        let clean: Vec<Vec<f32>> = bits
            .iter()
            .map(|b| {
                b.iter()
                    .map(|&v| if v == 0 { 8.0 } else { -8.0 })
                    .collect()
            })
            .collect();

        // 第一轮：块 0 干净、块 1 被噪声打坏，帧 CRC 不该通过。
        assert_eq!(session.push_block(0, &clean[0], 0), 1);
        let mut rng = Rng::new(0x4842);
        let noisy: Vec<f32> = clean[1]
            .iter()
            .map(|&v| v + 8.0 * rng.gaussian_f32())
            .collect();
        assert_eq!(session.push_block(1, &noisy, 0), 1);
        assert_eq!(session.transmitted_blocks(), 2);
        assert!(session.decode_tb(24).is_none(), "坏块不该过 CRC24A");

        // 第二轮：只重传失败的块 1，块 0 保留软缓冲。
        assert_eq!(session.push_block(1, &clean[1], 0), 2);
        assert_eq!(session.transmitted_blocks(), 3);
        assert_eq!(session.transmitted_bits(), 18000);
        assert_eq!(session.ofdm_symbols(), 188);
        let tb_out = session.decode_tb(24).expect("重传后应过 CRC24A");
        assert_eq!(tb_out, tb);
    }

}
