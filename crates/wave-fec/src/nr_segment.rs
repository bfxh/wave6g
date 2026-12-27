//! 38.212 5.2.2 码块分段（DL-SCH 形状）。
//!
//! 输入是**已经加过 TB CRC24A** 的传输块。本层只负责：
//! - `B > Kcb` 时按 `Kcb-24` 分段并给每段加 CRC24B；
//! - 选择 lifting，把每段补 filler 到 `Kb*Z`；
//! - 解码后校验每段 CRC24B 并拼回传输块。
//!
//! filler 按 38.212 放在码块**末尾**：`c_rk = <NULL>, k = K'..K-1`。
//! 没有做 TB CRC24A 的添加。

use crate::crc::{append_crc24b, check_crc24b};
use crate::nr::{BaseGraph, LbrmNcb, NrCode, select_lifting_kb};

/// 单个码块的软解速率匹配 + LDPC + CRC24B 结果。
#[derive(Clone, Debug)]
pub struct BlockDecode {
    /// LDPC 是否收敛且输出长度完整。
    pub converged: bool,
    /// CRC24B 是否通过；`C=1` 时没有块 CRC，为 `None`。
    pub crc24b_ok: Option<bool>,
    /// 该块实际承载的传输块净荷（长度等于 `payload_len(r)`）。
    pub payload: Vec<u8>,
}

impl BlockDecode {
    /// 该块是否成功：收敛，且（如果有 CRC24B）CRC 通过。
    #[must_use]
    pub fn ok(&self) -> bool {
        self.converged && self.crc24b_ok.unwrap_or(true)
    }
}

/// 分段后的传输块。
pub struct TbSegmenter {
    bg: BaseGraph,
    kb: usize,
    c: usize,
    k_full: usize,
    z: usize,
    kcb: usize,
    b: usize,
    cbz: usize,
    filler: usize,
    code: NrCode,
}

impl TbSegmenter {
    /// 按传输块长度 `b` 选段数、lifting 和 filler。
    ///
    /// # Panics
    ///
    /// `b == 0` 或超过该基图能承载的最大长度时 panic。
    #[must_use]
    pub fn new(bg: BaseGraph, b: usize) -> Self {
        assert!(b > 0, "传输块不能为空");
        // 38.212：BG1 Kcb=22*384，BG2 Kcb=10*384。
        let kcb = match bg {
            BaseGraph::Bg1 => 22 * 384,
            BaseGraph::Bg2 => 10 * 384,
        };
        let c = if b <= kcb {
            1
        } else {
            b.div_ceil(kcb - 24)
        };
        // 38.212：C>1 时每段载荷长度 K'=ceil(B/C)+24，最后一段不足
        // 部分补 0；C=1 时 K'=B。
        let cbz = b.div_ceil(c);
        let k = if c == 1 { b } else { cbz + 24 };
        // Kb 由 B 选，不是由单段 K 选；跨门限时两者可能不同。
        let kb = bg.kb_for(b);
        let (z, _) = select_lifting_kb(bg, k, kb);
        let k_full = kb * z;
        assert!(k_full >= k);
        let crc_len = if c > 1 { 24 } else { 0 };
        let filler = k_full - cbz - crc_len;
        let code = NrCode::new_with_kb(bg, z, kb);
        Self {
            bg,
            kb,
            c,
            k_full,
            z,
            kcb,
            b,
            cbz,
            filler,
            code,
        }
    }

    /// 基图。
    #[must_use]
    pub fn base_graph(&self) -> BaseGraph {
        self.bg
    }

    /// 码块数 `C`。
    #[must_use]
    pub fn c(&self) -> usize {
        self.c
    }

    /// 本传输块使用的 `Kb`（BG2 小块会降到 6/8/9）。
    #[must_use]
    pub fn kb(&self) -> usize {
        self.kb
    }

    /// 每段的 lifting `Z`（所有段共用）。
    #[must_use]
    pub fn z(&self) -> usize {
        self.z
    }

    /// 分段门限 `Kcb`。
    #[must_use]
    pub fn kcb(&self) -> usize {
        self.kcb
    }

    /// 每段编码前的信息位长度 `Kb*Z`。
    #[must_use]
    pub fn k_full(&self) -> usize {
        self.k_full
    }

    /// 每段速率匹配前的码字长度 `N`。
    #[must_use]
    pub fn n(&self) -> usize {
        self.code.n()
    }

    /// 按 38.212 5.4.2.1 从 `TBS_LBRM` 换算 `N_ref`/`Ncb`。
    ///
    /// 返回的 `n_cb` 可直接作为本分段器速率匹配的 `ncb` 参数。
    #[must_use]
    pub fn lbrm_ncb(&self, tbs_lbrm: usize, i_lbrm: bool) -> LbrmNcb {
        self.code.lbrm_ncb(self.c, tbs_lbrm, i_lbrm)
    }

    /// 每段载荷长度 `ceil(B/C)`（最后一段实际位更少，但码块内补 0 到这个长度）。
    #[must_use]
    pub fn cbz(&self) -> usize {
        self.cbz
    }

    /// 第 `r` 段实际承载的传输块位数（最后一段可能短于 `ceil(B/C)`）。
    #[must_use]
    pub fn payload_len(&self, r: usize) -> usize {
        let start = r * self.cbz;
        self.b.min(start + self.cbz).saturating_sub(start)
    }

    /// 每段末尾的 filler 位数（所有段相同）。
    #[must_use]
    pub fn filler(&self, r: usize) -> usize {
        assert!(r < self.c, "段下标越界");
        self.filler
    }

    /// 第 `r` 段 filler 的起始下标（`K'`）。
    #[must_use]
    pub fn filler_start(&self, r: usize) -> usize {
        assert!(r < self.c, "段下标越界");
        self.k_full - self.filler
    }

    /// 每段是否带 CRC24B。
    #[must_use]
    pub fn has_block_crc(&self) -> bool {
        self.c > 1
    }

    /// 把传输块切成每段的 `Kb*Z` 信息位：`[payload][CRC24B][filler]`。
    ///
    /// # Panics
    ///
    /// `tb.len()` 与构造时的 `b` 不同时 panic。
    #[must_use]
    pub fn segment(&self, tb: &[u8]) -> Vec<Vec<u8>> {
        assert_eq!(tb.len(), self.b, "传输块长度与构造时不一致");
        let mut out = Vec::with_capacity(self.c);
        for r in 0..self.c {
            let start = r * self.cbz;
            let actual = self.payload_len(r);
            let mut data = vec![0u8; self.cbz];
            if actual > 0 {
                data[..actual].copy_from_slice(&tb[start..start + actual]);
            }
            let framed = if self.has_block_crc() {
                append_crc24b(&data)
            } else {
                data
            };
            let mut info = vec![0u8; self.k_full];
            info[..framed.len()].copy_from_slice(&framed);
            out.push(info);
        }
        out
    }

    /// 分段并 LDPC 编码，返回每段的完整码字。
    ///
    /// # Panics
    ///
    /// `tb.len()` 与构造时的 `b` 不同时 panic。
    #[must_use]
    pub fn encode(&self, tb: &[u8]) -> Vec<Vec<u8>> {
        self.segment(tb)
            .iter()
            .map(|info| self.code.encode(info))
            .collect()
    }

    /// 分段、编码并按每段 `E` 做带 filler 跳过与 limited buffer 的速率匹配。
    ///
    /// # Panics
    ///
    /// `e_per_block.len() != C` 或传输块长度不对时 panic。
    #[must_use]
    pub fn encode_rate_matched(
        &self,
        tb: &[u8],
        e_per_block: &[usize],
        rv: usize,
        qm: usize,
        ncb: usize,
    ) -> Vec<Vec<u8>> {
        assert_eq!(e_per_block.len(), self.c, "每段的 E 个数必须等于 C");
        self.encode(tb)
            .iter()
            .enumerate()
            .map(|(r, cw)| {
                self.code.rate_match_limited(
                    cw,
                    self.filler,
                    e_per_block[r],
                    rv,
                    qm,
                    ncb,
                )
            })
            .collect()
    }

    /// 单块软解速率匹配、LDPC 解码、CRC24B。输入长度不合法或 `r` 越界返回 `None`。
    ///
    /// 不要求 CRC 通过；即使解码失败也返回状态，调用方可以逐块审计。
    #[must_use]
    pub fn decode_rate_matched_block(
        &self,
        r: usize,
        llr: &[f32],
        e_len: usize,
        rv: usize,
        qm: usize,
        ncb: usize,
        iters: usize,
    ) -> Option<BlockDecode> {
        if r >= self.c || llr.len() != e_len {
            return None;
        }
        let full = self.code.rate_dematch_limited(llr, e_len, rv, qm, ncb, self.filler);
        Some(self.decode_full_block(r, &full, iters))
    }

    /// 从完整长度的软缓冲解码一个块。`full.len()` 必须等于 `N`。
    fn decode_full_block(&self, r: usize, full: &[f32], iters: usize) -> BlockDecode {
        assert_eq!(full.len(), self.n(), "软缓冲长度必须等于 N");
        let result = self.code.decode_f32(full, iters);
        let len = self.payload_len(r);
        let converged = result.converged && result.bits.len() >= len;
        let payload = if result.bits.len() >= len {
            result.bits[..len].to_vec()
        } else {
            Vec::new()
        };
        let crc24b_ok = if self.has_block_crc() {
            let end = self.cbz + 24;
            Some(end <= result.bits.len() && check_crc24b(&result.bits[..end]))
        } else {
            None
        };
        BlockDecode {
            converged,
            crc24b_ok,
            payload,
        }
    }

    /// 软解速率匹配、LDPC 解码、CRC24B 校验后重组传输块。
    ///
    /// `llrs[r]` 是第 `r` 段长度 `E_r` 的 LLR；`ncb` 与编码端一致。
    #[must_use]
    pub fn decode_rate_matched(
        &self,
        llrs: &[Vec<f32>],
        e_per_block: &[usize],
        rv: usize,
        qm: usize,
        ncb: usize,
        iters: usize,
    ) -> Option<Vec<u8>> {
        if llrs.len() != self.c || e_per_block.len() != self.c {
            return None;
        }
        let mut tb = Vec::new();
        for (r, llr) in llrs.iter().enumerate() {
            let block = self.decode_rate_matched_block(
                r,
                llr,
                e_per_block[r],
                rv,
                qm,
                ncb,
                iters,
            )?;
            if !block.ok() {
                return None;
            }
            tb.extend_from_slice(&block.payload);
        }
        Some(tb)
    }

    /// 解码每段完整码字的 LLR，校验 CRC24B 后拼回传输块。
    ///
    /// 任一段 CRC 失败、或 LLR 长度不对时返回 `None`。
    #[must_use]
    pub fn decode(&self, llrs: &[Vec<f32>], iters: usize) -> Option<Vec<u8>> {
        if llrs.len() != self.c {
            return None;
        }
        let mut tb = Vec::new();
        for (r, llr) in llrs.iter().enumerate() {
            if llr.len() != self.n() {
                return None;
            }
            let result = self.code.decode_f32(llr, iters);
            // 不收敛时不能只看 CRC：全零帧的 CRC24B 余数也是 0，会假通过。
            if !result.converged {
                return None;
            }
            let len = self.payload_len(r);
            if self.has_block_crc() {
                let end = self.cbz + 24;
                if end > result.bits.len() || !check_crc24b(&result.bits[..end]) {
                    return None;
                }
            }
            tb.extend_from_slice(&result.bits[..len]);
        }
        Some(tb)
    }
}

/// 多码块 HARQ 软缓冲：每个块维护长度 `N` 的 LLR 累加器。
///
/// 每次 `push` 把一次传输按对应 RV 反速率匹配，再把 LLR 逐位加到缓冲。
/// filler 位固定为 `+1e6`，前 `2Z` 个强制打孔位固定为 0；软值截断在
/// `±1e6`，避免多次重传后线性增长到无意义的量级。
pub struct HarqBuffer {
    blocks: Vec<Vec<f32>>,
    rounds: usize,
}

impl HarqBuffer {
    /// 按分段器形状创建空缓冲。
    #[must_use]
    pub fn new(seg: &TbSegmenter) -> Self {
        Self {
            blocks: vec![vec![0.0; seg.n()]; seg.c()],
            rounds: 0,
        }
    }

    /// 已合并的传输次数。
    #[must_use]
    pub fn rounds(&self) -> usize {
        self.rounds
    }

    /// 清空软缓冲，准备新的 HARQ 进程。
    pub fn reset(&mut self) {
        for block in &mut self.blocks {
            block.fill(0.0);
        }
        self.rounds = 0;
    }

    /// 第 `r` 块的合并后 LLR；`r` 越界返回 `None`。
    #[must_use]
    pub fn block_llr(&self, r: usize) -> Option<&[f32]> {
        self.blocks.get(r).map(Vec::as_slice)
    }

    /// 合并一次传输。参数不合法或长度不匹配时返回 `None`，不修改缓冲。
    ///
    /// 返回合并后的传输次数。只有全部参数校验通过后才写缓冲。
    pub fn push(
        &mut self,
        seg: &TbSegmenter,
        llrs: &[Vec<f32>],
        e_per_block: &[usize],
        rv: usize,
        qm: usize,
        ncb: usize,
    ) -> Option<usize> {
        if self.blocks.len() != seg.c()
            || self.blocks.iter().any(|block| block.len() != seg.n())
            || llrs.len() != seg.c()
            || e_per_block.len() != seg.c()
            || rv > 3
            || !matches!(qm, 1 | 2 | 4 | 6 | 8)
            || ncb == 0
            || ncb > seg.n() - 2 * seg.z()
        {
            return None;
        }
        for (llr, &e) in llrs.iter().zip(e_per_block) {
            if e == 0 || llr.len() != e || e % qm != 0 {
                return None;
            }
        }
        let mut full = Vec::with_capacity(seg.n());
        for (r, (llr, &e)) in llrs.iter().zip(e_per_block).enumerate() {
            full.clear();
            full.extend_from_slice(&seg.code.rate_dematch_limited(
                llr,
                e,
                rv,
                qm,
                ncb,
                seg.filler,
            ));
            let acc = &mut self.blocks[r];
            for (a, b) in acc.iter_mut().zip(&full) {
                *a = (*a + *b).clamp(-1.0e6, 1.0e6);
            }
            // 强制打孔位没有软信息；filler 是已知的 0。
            for v in &mut acc[..2 * seg.z()] {
                *v = 0.0;
            }
            for v in &mut acc[seg.filler_start(r)..seg.k_full()] {
                *v = 1.0e6;
            }
        }
        self.rounds += 1;
        Some(self.rounds)
    }

    /// 用当前软缓冲逐块解码；返回每块状态，不要求 CRC 通过。
    #[must_use]
    pub fn decode_blocks(&self, seg: &TbSegmenter, iters: usize) -> Option<Vec<BlockDecode>> {
        if self.rounds == 0
            || self.blocks.len() != seg.c()
            || self.blocks.first().is_none_or(|b| b.len() != seg.n())
        {
            return None;
        }
        Some(
            (0..seg.c())
                .map(|r| seg.decode_full_block(r, &self.blocks[r], iters))
                .collect(),
        )
    }

    /// 用当前软缓冲解码并重组 TB；任一块失败返回 `None`。
    #[must_use]
    pub fn decode(&self, seg: &TbSegmenter, iters: usize) -> Option<Vec<u8>> {
        let blocks = self.decode_blocks(seg, iters)?;
        if blocks.iter().any(|block| !block.ok()) {
            return None;
        }
        let mut tb = Vec::new();
        for block in &blocks {
            tb.extend_from_slice(&block.payload);
        }
        Some(tb)
    }
}


/// 单码块的软缓冲：给 CBG 重传用，只合并被重传的那个块。
pub struct CbHarqBuffer {
    llr: Vec<f32>,
    rounds: usize,
}

impl CbHarqBuffer {
    /// 按分段器形状创建。
    #[must_use]
    pub fn new(seg: &TbSegmenter) -> Self {
        Self {
            llr: vec![0.0; seg.n()],
            rounds: 0,
        }
    }

    /// 已合并的传输次数。
    #[must_use]
    pub fn rounds(&self) -> usize {
        self.rounds
    }

    /// 清空（ACK 后）。
    pub fn reset(&mut self) {
        self.llr.fill(0.0);
        self.rounds = 0;
    }

    /// 合并第 `r` 块的一次传输。
    pub fn push(
        &mut self,
        seg: &TbSegmenter,
        r: usize,
        llr: &[f32],
        e: usize,
        rv: usize,
        qm: usize,
        ncb: usize,
    ) -> bool {
        if r >= seg.c()
            || llr.len() != e
            || e == 0
            || !e.is_multiple_of(qm)
            || rv > 3
            || ncb == 0
            || ncb > seg.n() - 2 * seg.z()
        {
            return false;
        }
        let full = seg
            .code
            .rate_dematch_limited(llr, e, rv, qm, ncb, seg.filler);
        for (a, b) in self.llr.iter_mut().zip(&full) {
            *a = (*a + *b).clamp(-1.0e6, 1.0e6);
        }
        for v in &mut self.llr[..2 * seg.z()] {
            *v = 0.0;
        }
        for v in &mut self.llr[seg.filler_start(r)..seg.k_full()] {
            *v = 1.0e6;
        }
        self.rounds += 1;
        true
    }

    /// 用当前软缓冲解码该块。
    #[must_use]
    pub fn decode(&self, seg: &TbSegmenter, r: usize, iters: usize) -> Option<BlockDecode> {
        if self.rounds == 0 || r >= seg.c() {
            return None;
        }
        Some(seg.decode_full_block(r, &self.llr, iters))
    }
}

/// i8 定点软缓冲：真实 UE 的软缓冲是定点的，这里把"每轮 LLR 量化 + 饱和累加"
/// 做成可判红的切片，和 `HarqBuffer` 的 f32 累加做 A/B。
pub struct HarqBufferI8 {
    blocks: Vec<Vec<i8>>,
    rounds: usize,
    scale: f32,
}

impl HarqBufferI8 {
    /// 按分段器形状创建空缓冲；`scale` 是 LLR → i8 的缩放因子。
    #[must_use]
    pub fn new(seg: &TbSegmenter, scale: f32) -> Self {
        Self {
            blocks: vec![vec![0i8; seg.n()]; seg.c()],
            rounds: 0,
            scale,
        }
    }

    /// 已合并的传输次数。
    #[must_use]
    pub fn rounds(&self) -> usize {
        self.rounds
    }

    /// 第 `r` 块的合并后 i8 LLR。
    #[must_use]
    pub fn block_llr(&self, r: usize) -> Option<&[i8]> {
        self.blocks.get(r).map(Vec::as_slice)
    }

    /// 合并一次传输：量化、饱和加到 i8 软缓冲。
    ///
    /// 参数校验和 `HarqBuffer::push` 一致，失败时不修改缓冲。
    pub fn push(
        &mut self,
        seg: &TbSegmenter,
        llrs: &[Vec<f32>],
        e_per_block: &[usize],
        rv: usize,
        qm: usize,
        ncb: usize,
    ) -> Option<usize> {
        if self.blocks.len() != seg.c()
            || self.blocks.iter().any(|block| block.len() != seg.n())
            || llrs.len() != seg.c()
            || e_per_block.len() != seg.c()
            || rv > 3
            || !matches!(qm, 1 | 2 | 4 | 6 | 8)
            || ncb == 0
            || ncb > seg.n() - 2 * seg.z()
        {
            return None;
        }
        for (llr, &e) in llrs.iter().zip(e_per_block) {
            if e == 0 || llr.len() != e || e % qm != 0 {
                return None;
            }
        }
        let mut full = Vec::with_capacity(seg.n());
        for (r, (llr, &e)) in llrs.iter().zip(e_per_block).enumerate() {
            full.clear();
            full.extend_from_slice(&seg.code.rate_dematch_limited(
                llr,
                e,
                rv,
                qm,
                ncb,
                seg.filler,
            ));
            let acc = &mut self.blocks[r];
            for (a, b) in acc.iter_mut().zip(&full) {
                #[allow(clippy::cast_possible_truncation)]
                let quantized = (b * self.scale).round().clamp(-127.0, 127.0) as i8;
                *a = a.saturating_add(quantized);
            }
            for v in &mut acc[..2 * seg.z()] {
                *v = 0;
            }
            for v in &mut acc[seg.filler_start(r)..seg.k_full()] {
                *v = 127;
            }
        }
        self.rounds += 1;
        Some(self.rounds)
    }

    /// 用 i8 软缓冲逐块解码；返回每块状态。
    #[must_use]
    pub fn decode_blocks(&self, seg: &TbSegmenter, iters: usize) -> Option<Vec<BlockDecode>> {
        if self.rounds == 0
            || self.blocks.len() != seg.c()
            || self.blocks.first().is_none_or(|b| b.len() != seg.n())
        {
            return None;
        }
        Some(
            (0..seg.c())
                .map(|r| {
                    let llr: Vec<f32> = self.blocks[r].iter().map(|&v| f32::from(v)).collect();
                    seg.decode_full_block(r, &llr, iters)
                })
                .collect(),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn payload(n: usize) -> Vec<u8> {
        (0..n).map(|i| u8::from((i * 7 + 3) % 11 < 5)).collect()
    }

    fn clean_llr(cw: &[u8]) -> Vec<f32> {
        cw.iter().map(|&b| if b == 0 { 4.0 } else { -4.0 }).collect()
    }

    #[test]
    fn small_tb_is_one_block_without_crc24b() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 500);
        assert_eq!(seg.c(), 1);
        assert!(!seg.has_block_crc());
        assert_eq!(seg.z(), 24);
        assert_eq!(seg.k_full(), 528);
        assert_eq!(seg.filler(0), 28);
        let tb = payload(500);
        let blocks = seg.segment(&tb);
        assert_eq!(blocks.len(), 1);
        assert_eq!(&blocks[0][..500], &tb[..]);
        assert!(blocks[0][500..].iter().all(|&b| b == 0));
    }

    #[test]
    fn large_tb_splits_and_crc_decodes() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 9000);
        assert_eq!(seg.c(), 2);
        assert!(seg.has_block_crc());
        assert_eq!(seg.z(), 208);
        assert_eq!(seg.n(), 68 * 208);
        assert_eq!(seg.payload_len(0), 4500);
        assert_eq!(seg.payload_len(1), 4500);
        let tb = payload(9000);
        let cws = seg.encode(&tb);
        assert_eq!(cws.len(), 2);
        let llrs: Vec<Vec<f32>> = cws.iter().map(|cw| clean_llr(cw)).collect();
        let out = seg.decode(&llrs, 20).expect("干净码字应通过 CRC24B");
        assert_eq!(out, tb);
    }

    #[test]
    fn bg2_small_blocks_use_reduced_kb() {
        for (b, kb, z, n) in [
            (100usize, 6usize, 18usize, 864usize),
            (300, 8, 40, 2000),
            (600, 9, 72, 3672),
            (800, 10, 80, 4160),
        ] {
            let seg = TbSegmenter::new(BaseGraph::Bg2, b);
            assert_eq!(seg.kb(), kb, "b={b}");
            assert_eq!(seg.z(), z, "b={b}");
            assert_eq!(seg.n(), n, "b={b}");
            let tb = payload(b);
            let cw = &seg.encode(&tb)[0];
            assert!(seg.code.syndrome_ok(cw), "b={b} 编码不满足 H·c=0");
            let out = seg
                .decode(&[clean_llr(cw)], 20)
                .expect("小码块应能解码");
            assert_eq!(out, tb, "b={b}");
        }
    }

    #[test]
    fn rate_matched_small_tb_repeats_over_filler() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 500);
        let tb = payload(500);
        let e = [2000usize];
        let ncb = seg.n() - 2 * seg.z();
        let cws = seg.encode_rate_matched(&tb, &e, 0, 2, ncb);
        let llrs: Vec<Vec<f32>> = cws
            .iter()
            .map(|cw| {
                cw.iter()
                    .map(|&b| if b == 0 { 4.0 } else { -4.0 })
                    .collect()
            })
            .collect();
        let out = seg
            .decode_rate_matched(&llrs, &e, 0, 2, ncb, 20)
            .expect("带 filler 跳过的速率匹配应可解");
        assert_eq!(out, tb);
    }

    #[test]
    fn rate_matched_large_tb_with_limited_buffer() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 9000);
        let tb = payload(9000);
        let e = [8000usize, 8000];
        let ncb = 8000usize;
        let cws = seg.encode_rate_matched(&tb, &e, 0, 2, ncb);
        let llrs: Vec<Vec<f32>> = cws
            .iter()
            .map(|cw| {
                cw.iter()
                    .map(|&b| if b == 0 { 4.0 } else { -4.0 })
                    .collect()
            })
            .collect();
        let out = seg
            .decode_rate_matched(&llrs, &e, 0, 2, ncb, 20)
            .expect("8000 位软缓冲应足够");
        assert_eq!(out, tb);
    }

    #[test]
    fn too_small_limited_buffer_fails_crc() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 9000);
        let tb = payload(9000);
        let e = [1000usize, 1000];
        let ncb = 1000usize;
        let cws = seg.encode_rate_matched(&tb, &e, 0, 2, ncb);
        let llrs: Vec<Vec<f32>> = cws
            .iter()
            .map(|cw| {
                cw.iter()
                    .map(|&b| if b == 0 { 4.0 } else { -4.0 })
                    .collect()
            })
            .collect();
        assert!(
            seg.decode_rate_matched(&llrs, &e, 0, 2, ncb, 20)
                .is_none(),
            "1000 位缓冲丢掉了太多系统位，应拒绝"
        );
    }

    #[test]
    fn decode_rejects_wrong_llr_length() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 9000);
        let tb = payload(9000);
        let cws = seg.encode(&tb);
        let llrs: Vec<Vec<f32>> = cws.iter().map(|cw| clean_llr(cw)).collect();
        let mut bad = llrs;
        bad[0].pop();
        assert!(seg.decode(&bad, 20).is_none());
        assert!(seg.decode(&llrs_placeholder(), 20).is_none());
    }

    fn llrs_placeholder() -> Vec<Vec<f32>> {
        vec![Vec::new(), Vec::new()]
    }

    #[test]
    fn reference_segmentation_bit_exact() {
        // py3gpp.nrCodeBlockSegmentLDPC 生成；文本里的 2 代表 filler(-1)。
        let text = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../data/nr/vectors/segment_vectors.txt"
        ));
        let mut lines = text.lines();
        let mut cases = 0usize;
        while let Some(header) = lines.next() {
            let Some(rest) = header.strip_prefix("case ") else {
                continue;
            };
            let mut bg = None;
            let mut b = 0usize;
            let mut c = 0usize;
            let mut expected_k = 0usize;
            let mut expected_f = 0usize;
            for kv in rest.split(' ') {
                let Some((k, v)) = kv.split_once('=') else {
                    continue;
                };
                if k == "F" {
                    // py3gpp 的 F 是 list 风格 "[28]"，这里只取数字。
                    expected_f = v
                        .trim_matches(|ch| ch == '[' || ch == ']')
                        .parse()
                        .unwrap();
                    continue;
                }
                let v: usize = v.parse().unwrap();
                match k {
                    "bg" => bg = Some(if v == 1 { BaseGraph::Bg1 } else { BaseGraph::Bg2 }),
                    "b" => b = v,
                    "c" => c = v,
                    "K" => expected_k = v,
                    _ => {}
                }
            }
            let tb: Vec<u8> = lines
                .next()
                .expect("缺 tb 行")
                .strip_prefix("tb=")
                .expect("tb 行格式")
                .bytes()
                .map(|x| u8::from(x == b'1'))
                .collect();
            let mut expected = Vec::with_capacity(c);
            for _ in 0..c {
                let block = lines
                    .next()
                    .expect("缺 block 行")
                    .split_once('=')
                    .expect("block 行格式")
                    .1;
                let bits: Vec<u8> = block.bytes().map(|x| u8::from(x == b'1')).collect();
                let marker: Vec<bool> = block.bytes().map(|x| x == b'2').collect();
                assert_eq!(bits.len(), expected_k, "段长度不对");
                let fillers = marker.iter().filter(|&&x| x).count();
                assert_eq!(fillers, expected_f, "filler 数量不对");
                expected.push((bits, marker));
            }
            let seg = TbSegmenter::new(bg.expect("缺 bg"), b);
            assert_eq!(seg.c(), c, "b={b} C 不匹配");
            assert_eq!(seg.k_full(), expected_k, "b={b} K 不匹配");
            assert_eq!(seg.filler(0), expected_f, "b={b} F 不匹配");
            let ours = seg.segment(&tb);
            for (r, (got, (want, marker))) in ours.iter().zip(expected.iter()).enumerate() {
                let filler_start = seg.filler_start(r);
                for i in 0..expected_k {
                    assert_eq!(
                        marker[i],
                        i >= filler_start,
                        "b={b} 段 {r} 第 {i} 位 filler 标记位置不对（filler_start={filler_start}）"
                    );
                    assert_eq!(got[i], want[i], "b={b} 段 {r} 第 {i} 位不一致");
                }
                assert!(
                    got[filler_start..].iter().all(|&x| x == 0),
                    "b={b} 段 {r} filler 区不是全 0"
                );
            }
            cases += 1;
        }
        assert_eq!(cases, 4, "分段向量条数不对");
    }

    #[test]
    fn reference_filler_rate_match_bit_exact() {
        // py3gpp 分段 -> nrLDPCEncode -> nrRateMatchLDPC。py3gpp 没有显式
        // Ncb，这里按 Ncb=N-2Z 对拍；filler 跳过是这条测试的重点。
        let text = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../data/nr/vectors/rate_match_filler.txt"
        ));
        let mut lines = text.lines();
        let mut cases = 0usize;
        while let Some(header) = lines.next() {
            let Some(rest) = header.strip_prefix("case ") else {
                continue;
            };
            let mut bg = None;
            let mut b = 0usize;
            let mut c = 0usize;
            let mut e_len = 0usize;
            let mut rv = 0usize;
            let mut qm = 0usize;
            let mut expected_f = 0usize;
            for kv in rest.split(' ') {
                let Some((k, v)) = kv.split_once('=') else {
                    continue;
                };
                let v: usize = v.parse().unwrap();
                match k {
                    "bg" => bg = Some(if v == 1 { BaseGraph::Bg1 } else { BaseGraph::Bg2 }),
                    "b" => b = v,
                    "c" => c = v,
                    "E" => e_len = v,
                    "rv" => rv = v,
                    "qm" => qm = v,
                    "F" => expected_f = v,
                    _ => {}
                }
            }
            let tb: Vec<u8> = lines
                .next()
                .expect("缺 tb 行")
                .strip_prefix("tb=")
                .expect("tb 行格式")
                .bytes()
                .map(|x| u8::from(x == b'1'))
                .collect();
            let expected: Vec<u8> = lines
                .next()
                .expect("缺 e 行")
                .strip_prefix("e=")
                .expect("e 行格式")
                .bytes()
                .map(|x| u8::from(x == b'1'))
                .collect();
            let seg = TbSegmenter::new(bg.expect("缺 bg"), b);
            assert_eq!(seg.c(), c, "b={b} C 不匹配");
            assert_eq!(seg.filler(0), expected_f, "b={b} F 不匹配");
            assert_eq!(expected.len(), e_len, "E 不匹配");
            assert_eq!(e_len % (qm * c), 0, "这些向量假设 E 可均分");
            let e_per = vec![e_len / c; c];
            let got = seg.encode_rate_matched(&tb, &e_per, rv, qm, seg.n() - 2 * seg.z());
            let flat: Vec<u8> = got.into_iter().flatten().collect();
            let diffs: Vec<usize> = (0..e_len).filter(|&i| flat[i] != expected[i]).collect();
            assert!(
                diffs.is_empty(),
                "filler RM b={b} rv={rv} qm={qm} E={e_len}: {} 位不一致，前几个 {:?}",
                diffs.len(),
                &diffs[..diffs.len().min(8)]
            );
            cases += 1;
        }
        assert_eq!(cases, 3, "filler 速率匹配向量条数不对");
    }

    #[test]
    fn reference_explicit_ncb_rate_match() {
        // 码字来自 py3gpp；Ncb 选择/跳 filler/重复/Qm 交织用独立 Python
        // 实现（py3gpp 的 nrRateMatchLDPC 没有 Ncb 参数）。
        let text = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../data/nr/vectors/rate_match_ncb.txt"
        ));
        let mut lines = text.lines();
        let mut cases = 0usize;
        while let Some(header) = lines.next() {
            let Some(rest) = header.strip_prefix("case ") else {
                continue;
            };
            let mut bg = None;
            let mut b = 0usize;
            let mut ncb = 0usize;
            let mut e_len = 0usize;
            let mut rv = 0usize;
            let mut qm = 0usize;
            let mut expected_f = 0usize;
            for kv in rest.split(' ') {
                let Some((k, v)) = kv.split_once('=') else {
                    continue;
                };
                let v: usize = v.parse().unwrap();
                match k {
                    "bg" => bg = Some(if v == 1 { BaseGraph::Bg1 } else { BaseGraph::Bg2 }),
                    "b" => b = v,
                    "Ncb" => ncb = v,
                    "E" => e_len = v,
                    "rv" => rv = v,
                    "qm" => qm = v,
                    "F" => expected_f = v,
                    _ => {}
                }
            }
            let tb: Vec<u8> = lines
                .next()
                .expect("缺 tb 行")
                .strip_prefix("tb=")
                .expect("tb 行格式")
                .bytes()
                .map(|x| u8::from(x == b'1'))
                .collect();
            let expected: Vec<u8> = lines
                .next()
                .expect("缺 e 行")
                .strip_prefix("e=")
                .expect("e 行格式")
                .bytes()
                .map(|x| u8::from(x == b'1'))
                .collect();
            let seg = TbSegmenter::new(bg.expect("缺 bg"), b);
            assert_eq!(seg.filler(0), expected_f);
            let got = seg.encode_rate_matched(&tb, &[e_len], rv, qm, ncb);
            let flat = &got[0];
            let diffs: Vec<usize> = (0..e_len).filter(|&i| flat[i] != expected[i]).collect();
            assert!(
                diffs.is_empty(),
                "Ncb RM b={b} Ncb={ncb} rv={rv} qm={qm}: {} 位不一致，前几个 {:?}",
                diffs.len(),
                &diffs[..diffs.len().min(8)]
            );
            cases += 1;
        }
        assert_eq!(cases, 3, "显式 Ncb 向量条数不对");
    }

    #[test]
    fn small_tb_roundtrip_without_crc() {
        let seg = TbSegmenter::new(BaseGraph::Bg2, 1200);
        assert_eq!(seg.c(), 1);
        let tb = payload(1200);
        let cw = &seg.encode(&tb)[0];
        let out = seg.decode(&[clean_llr(cw)], 20).expect("解码应成功");
        assert_eq!(out, tb);
    }

    #[test]
    fn segment_roundtrip_boundary_matrix() {
        let cases = [
            (BaseGraph::Bg1, 1usize),
            (BaseGraph::Bg1, 500),
            (BaseGraph::Bg1, 8447),
            (BaseGraph::Bg1, 8448),
            (BaseGraph::Bg1, 8449),
            (BaseGraph::Bg1, 9000),
            (BaseGraph::Bg1, 16896),
            (BaseGraph::Bg1, 24000),
            (BaseGraph::Bg2, 1),
            (BaseGraph::Bg2, 100),
            (BaseGraph::Bg2, 300),
            (BaseGraph::Bg2, 3840),
            (BaseGraph::Bg2, 3841),
            (BaseGraph::Bg2, 8000),
        ];
        for (bg, b) in cases {
            let seg = TbSegmenter::new(bg, b);
            assert_eq!(seg.base_graph(), bg);
            assert_eq!(seg.c(), if b <= seg.kcb() { 1 } else { b.div_ceil(seg.kcb() - 24) });
            assert!(seg.k_full() >= seg.cbz() + if seg.has_block_crc() { 24 } else { 0 });
            assert_eq!(seg.filler(0), seg.k_full() - seg.cbz() - if seg.has_block_crc() { 24 } else { 0 });
            let tb = payload(b);
            let cws = seg.encode(&tb);
            assert_eq!(cws.len(), seg.c());
            for (r, cw) in cws.iter().enumerate() {
                assert!(seg.code.syndrome_ok(cw), "{bg:?} b={b} 段{r} 不满足 H·c=0");
            }
            let llrs: Vec<Vec<f32>> = cws.iter().map(|cw| clean_llr(cw)).collect();
            let out = seg.decode(&llrs, 20).expect("干净分段应能解码");
            assert_eq!(out, tb, "{bg:?} b={b}");
        }
    }

    #[test]
    fn segmented_layout_and_crc24b_placement() {
        for (bg, b) in [
            (BaseGraph::Bg1, 9000usize),
            (BaseGraph::Bg1, 16897),
            (BaseGraph::Bg1, 24000),
            (BaseGraph::Bg2, 3841),
        ] {
            let seg = TbSegmenter::new(bg, b);
            assert!(seg.c() > 1);
            let tb = payload(b);
            let blocks = seg.segment(&tb);
            assert_eq!(blocks.len(), seg.c());
            let mut total_payload = 0usize;
            for (r, block) in blocks.iter().enumerate() {
                let actual = seg.payload_len(r);
                total_payload += actual;
                assert_eq!(block.len(), seg.k_full());
                assert_eq!(&block[..actual], &tb[r * seg.cbz()..r * seg.cbz() + actual]);
                assert!(block[actual..seg.cbz()].iter().all(|&x| x == 0), "尾段补零");
                let crc_end = seg.cbz() + 24;
                assert!(check_crc24b(&block[..crc_end]), "b={b} 段{r} CRC24B");
                assert!(block[seg.filler_start(r)..].iter().all(|&x| x == 0), "filler");
                let mut bad = block[..crc_end].to_vec();
                bad[actual.min(seg.cbz() - 1)] ^= 1;
                assert!(!check_crc24b(&bad), "b={b} 段{r} 单比特 CRC 未检出");
            }
            assert_eq!(total_payload, b);
        }
    }

    #[test]
    fn rate_match_rv_qm_matrix_clean() {
        let seg = TbSegmenter::new(BaseGraph::Bg2, 800);
        let tb = payload(800);
        let n = seg.n();
        let ncb = n - 2 * seg.z();
        for mult in [1usize, 2] {
            for rv in 0..4 {
                for qm in [2usize, 4, 6] {
                    let e_len = (n * mult / qm) * qm;
                    let e = [e_len];
                    let cws = seg.encode_rate_matched(&tb, &e, rv, qm, ncb);
                    assert_eq!(cws[0].len(), e_len, "E={e_len} rv={rv} qm={qm}");
                    let llrs: Vec<Vec<f32>> = cws
                        .iter()
                        .map(|cw| {
                            cw.iter()
                                .map(|&b| if b == 0 { 8.0 } else { -8.0 })
                                .collect()
                        })
                        .collect();
                    let out = seg
                        .decode_rate_matched(&llrs, &e, rv, qm, ncb, 24)
                        .unwrap_or_else(|| panic!("E={e_len} rv={rv} qm={qm} 应解码"));
                    assert_eq!(out, tb, "E={e_len} rv={rv} qm={qm}");
                }
            }
        }
    }

    #[test]
    fn limited_buffer_boundaries() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 500);
        let tb = payload(500);
        let ncb_full = seg.n() - 2 * seg.z();
        for ncb in [ncb_full, ncb_full - 1, seg.n() / 2, 1] {
            let e = [2000usize];
            let cws = seg.encode_rate_matched(&tb, &e, 0, 2, ncb);
            assert_eq!(cws[0].len(), e[0]);
            let llrs: Vec<Vec<f32>> = cws
                .iter()
                .map(|cw| {
                    cw.iter()
                        .map(|&b| if b == 0 { 4.0 } else { -4.0 })
                        .collect()
                })
                .collect();
            if ncb == ncb_full {
                assert_eq!(
                    seg.decode_rate_matched(&llrs, &e, 0, 2, ncb, 20),
                    Some(tb.clone())
                );
            } else {
                // 小码在极小软缓冲下仍可能靠重复/系统位恢复；这里只要求
                // 不 panic、返回长度正确，具体失败由 too_small_limited_buffer 覆盖。
                let _ = seg.decode_rate_matched(&llrs, &e, 0, 2, ncb, 20);
            }
        }
    }

    #[test]
    fn randomized_bg2_roundtrip() {
        let values = [
            7usize, 17, 99, 100, 101, 255, 299, 300, 301, 599, 600, 601, 799, 800, 801, 1199,
            1200, 1201, 2399, 2400, 2401, 3839, 3840, 3841, 5000, 6000, 7000,
        ];
        for b in values {
            let seg = TbSegmenter::new(BaseGraph::Bg2, b);
            let tb = payload(b);
            let cws = seg.encode(&tb);
            assert!(cws.iter().all(|cw| seg.code.syndrome_ok(cw)), "b={b}");
            let llrs: Vec<Vec<f32>> = cws.iter().map(|cw| clean_llr(cw)).collect();
            let out = seg.decode(&llrs, 20).unwrap_or_else(|| panic!("b={b}"));
            assert_eq!(out, tb, "b={b} C={}", seg.c());
        }
    }

    #[test]
    fn harq_clean_ir_combines_two_rounds() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 9000);
        let tb = payload(9000);
        let ncb = seg.n() - 2 * seg.z();
        let e = [6000usize, 6000];
        let mut harq = HarqBuffer::new(&seg);
        assert_eq!(harq.rounds(), 0);
        assert!(harq.decode(&seg, 20).is_none());
        for rv in [0usize, 1] {
            let matched = seg.encode_rate_matched(&tb, &e, rv, 2, ncb);
            let llr: Vec<Vec<f32>> = matched.iter().map(|bits| clean_llr(bits)).collect();
            assert_eq!(harq.push(&seg, &llr, &e, rv, 2, ncb), Some(rv + 1));
            let blocks = harq.decode_blocks(&seg, 20).expect("有软缓冲");
            assert_eq!(blocks.len(), 2);
            assert!(blocks.iter().all(BlockDecode::ok), "rv={rv}");
            assert_eq!(harq.decode(&seg, 20).as_deref(), Some(tb.as_slice()));
        }
        let buf = harq.block_llr(0).expect("块 0");
        assert_eq!(&buf[..2 * seg.z()], vec![0.0; 2 * seg.z()]);
        assert!(buf[seg.filler_start(0)..seg.k_full()]
            .iter()
            .all(|&v| v == 1.0e6));
    }

    #[test]
    fn harq_repetition_within_one_transmission_decodes() {
        let seg = TbSegmenter::new(BaseGraph::Bg2, 300);
        let tb = payload(300);
        let ncb = seg.n() - 2 * seg.z();
        let e = [2 * seg.n()];
        let matched = seg.encode_rate_matched(&tb, &e, 0, 2, ncb);
        let llr: Vec<Vec<f32>> = matched.iter().map(|bits| clean_llr(bits)).collect();
        let mut harq = HarqBuffer::new(&seg);
        assert_eq!(harq.push(&seg, &llr, &e, 0, 2, ncb), Some(1));
        assert_eq!(harq.decode(&seg, 20).as_deref(), Some(tb.as_slice()));
        let buf = harq.block_llr(0).expect("块 0");
        assert!(buf.iter().any(|&v| v > 4.0), "重复位置的 LLR 应相加");
    }

    #[test]
    fn harq_rejects_bad_shape_and_resets() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 9000);
        let tb = payload(9000);
        let ncb = seg.n() - 2 * seg.z();
        let e = [6000usize, 6000];
        let matched = seg.encode_rate_matched(&tb, &e, 0, 2, ncb);
        let mut llr: Vec<Vec<f32>> = matched.iter().map(|bits| clean_llr(bits)).collect();
        let mut harq = HarqBuffer::new(&seg);
        assert!(harq.push(&seg, &llr, &[6000, 5999], 0, 2, ncb).is_none());
        assert_eq!(harq.rounds(), 0);
        llr[0].pop();
        assert!(harq.push(&seg, &llr, &e, 0, 2, ncb).is_none());
        assert!(harq.decode_blocks(&seg, 20).is_none());
        let other = TbSegmenter::new(BaseGraph::Bg2, 300);
        let other_e = [2 * other.n()];
        let other_llr = vec![vec![0.0f32; other_e[0]]];
        assert!(
            harq.push(
                &other,
                &other_llr,
                &other_e,
                0,
                2,
                other.n() - 2 * other.z()
            )
            .is_none(),
            "C/N 形状不同的分段器不能写进同一条软缓冲"
        );
        assert_eq!(harq.rounds(), 0);
        let clean: Vec<Vec<f32>> = matched.iter().map(|b| clean_llr(b)).collect();
        assert_eq!(harq.push(&seg, &clean, &e, 0, 2, ncb), Some(1));
        assert!(harq.decode(&seg, 20).is_some());
        harq.reset();
        assert_eq!(harq.rounds(), 0);
        assert!(harq.decode(&seg, 20).is_none());
        assert!(harq.block_llr(0).unwrap().iter().all(|&v| v == 0.0));
    }

    #[test]
    fn harq_accepts_lbrm_limited_buffer() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 9000);
        let tb = payload(9000);
        let lbrm = seg.lbrm_ncb(10_000, true);
        assert!(lbrm.n_cb > 0 && lbrm.n_cb < seg.n() - 2 * seg.z());
        let e = [2 * lbrm.n_cb, 2 * lbrm.n_cb];
        let matched = seg.encode_rate_matched(&tb, &e, 0, 2, lbrm.n_cb);
        let llr: Vec<Vec<f32>> = matched.iter().map(|bits| clean_llr(bits)).collect();
        let mut harq = HarqBuffer::new(&seg);
        assert_eq!(harq.push(&seg, &llr, &e, 0, 2, lbrm.n_cb), Some(1));
        assert_eq!(harq.decode(&seg, 20).as_deref(), Some(tb.as_slice()));
    }

    #[test]
    fn block_decode_status_matrix() {
        let single = TbSegmenter::new(BaseGraph::Bg2, 300);
        let tb_single = payload(300);
        let ncb = single.n() - 2 * single.z();
        let e_single = [2 * single.n()];
        let matched = single.encode_rate_matched(&tb_single, &e_single, 0, 2, ncb);
        let block = single
            .decode_rate_matched_block(0, &clean_llr(&matched[0]), e_single[0], 0, 2, ncb, 20)
            .expect("单块状态");
        assert!(block.ok());
        assert!(block.crc24b_ok.is_none());
        assert_eq!(block.payload, tb_single);

        let seg = TbSegmenter::new(BaseGraph::Bg1, 9000);
        let tb = payload(9000);
        let e = [8000usize, 8000];
        let ncb = 8000usize;
        let cws = seg.encode_rate_matched(&tb, &e, 0, 2, ncb);
        let llrs: Vec<Vec<f32>> = cws
            .iter()
            .map(|cw| {
                cw.iter()
                    .map(|&b| if b == 0 { 8.0 } else { -8.0 })
                    .collect()
            })
            .collect();
        for r in 0..2 {
            let block = seg
                .decode_rate_matched_block(r, &llrs[r], e[r], 0, 2, ncb, 20)
                .expect("逐块状态");
            assert!(block.ok(), "r={r}");
            assert_eq!(block.crc24b_ok, Some(true), "r={r}");
            let start = r * seg.cbz();
            let actual = seg.payload_len(r);
            assert_eq!(block.payload, tb[start..start + actual], "r={r}");
        }

        // 构造一个 LDPC 收敛但 CRC24B 被破坏的块：块 0 仍应报 ok=false，
        // 块 1 不受影响。
        let mut infos = seg.segment(&tb);
        infos[0][seg.cbz() + 1] ^= 1;
        let bad_cw = seg.code.encode(&infos[0]);
        let bad_matched = seg.code.rate_match_limited(
            &bad_cw,
            seg.filler(0),
            e[0],
            0,
            2,
            ncb,
        );
        let bad_llr: Vec<f32> = bad_matched
            .iter()
            .map(|&b| if b == 0 { 8.0 } else { -8.0 })
            .collect();
        let bad = seg
            .decode_rate_matched_block(0, &bad_llr, e[0], 0, 2, ncb, 20)
            .expect("坏块状态");
        assert!(bad.converged, "破坏 CRC 的码字仍应是合法 LDPC 码字");
        assert_eq!(bad.crc24b_ok, Some(false));
        assert!(!bad.ok());
        let good = seg
            .decode_rate_matched_block(1, &llrs[1], e[1], 0, 2, ncb, 20)
            .expect("好块状态");
        assert!(good.ok(), "块 1 不应被块 0 的 CRC 失败拖累");
        assert_eq!(good.payload, tb[seg.cbz()..]);

        let mut mixed = llrs;
        mixed[0] = bad_llr;
        assert!(
            seg.decode_rate_matched(&mixed, &e, 0, 2, ncb, 20)
                .is_none(),
            "任一块失败时整体重组必须返回 None"
        );
    }
}
