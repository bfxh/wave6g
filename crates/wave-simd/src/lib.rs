//! AVX2 批解码内核：16 条码字、i16 后验、i8 消息。
//!
//! `wave-fec` 的批解码是标量 + 编译器自动向量化；这里把 min1/min2/符号统计
//! 显式做成 256 位整型掩码运算，绕开 min-sum 的分支。只在 `x86_64` 且运行
//! 时检测到 AVX2 时启用，否则退回 `wave_fec::decode_batch_i8`。

#![allow(clippy::needless_range_loop)]
#![allow(unsafe_code)]

use wave_fec::qc::DecodeResult;

#[cfg(target_arch = "x86_64")]
mod nr_avx2;
#[cfg(target_arch = "x86_64")]
mod nr_i8;
#[cfg(target_arch = "x86_64")]
pub use nr_avx2::{NR_BATCH, NrAvx2Scratch, NrOutcome};
#[cfg(target_arch = "x86_64")]
pub use nr_i8::{NR_I8_BATCH, NrI8Outcome, NrI8Scratch};

/// 后端标识：0 = 标量批解码，1 = AVX2。
#[must_use]
pub fn backend() -> u32 {
    if avx2_available() { 1 } else { 0 }
}

#[cfg(target_arch = "x86_64")]
fn avx2_available() -> bool {
    std::is_x86_feature_detected!("avx2")
}

#[cfg(not(target_arch = "x86_64"))]
fn avx2_available() -> bool {
    false
}

/// AVX2 内核的固定批大小。
pub const BATCH: usize = 16;

/// 可复用的 AVX2 解码工作区：构造时分配一次，热路径零分配。
pub struct Avx2Scratch {
    post: Vec<i16>,
    msgs: Vec<Vec<i8>>,
    bits: Vec<u8>,
    converged: Vec<bool>,
}

/// 一次 AVX2 批解码的结果视图，借自 [`Avx2Scratch`]。
pub struct Avx2Outcome<'a> {
    /// 实际用掉的迭代数。
    pub iterations: usize,
    /// 批大小。
    pub batch: usize,
    /// 每条码字是否收敛。
    pub converged: &'a [bool],
    /// 判决比特，按 `b * N + v` 存放。
    pub bits: &'a [u8],
}

impl Avx2Outcome<'_> {
    /// 取第 `b` 条码字的判决比特。
    ///
    /// # Panics
    ///
    /// `b >= batch` 时 panic。
    #[must_use]
    pub fn bits_of(&self, b: usize) -> &[u8] {
        assert!(b < self.batch);
        &self.bits[b * wave_fec::N..(b + 1) * wave_fec::N]
    }

    /// 是否整批收敛。
    #[must_use]
    pub fn all_converged(&self) -> bool {
        self.converged.iter().all(|&c| c)
    }
}

impl Default for Avx2Scratch {
    fn default() -> Self {
        Self::new()
    }
}

impl Avx2Scratch {
    /// 预分配 16 路工作区。
    #[must_use]
    pub fn new() -> Self {
        let rows = wave_fec::parity_rows();
        Self {
            post: vec![0i16; wave_fec::N * BATCH],
            msgs: rows.iter().map(|row| vec![0i8; row.len() * BATCH]).collect(),
            bits: vec![0u8; wave_fec::N * BATCH],
            converged: vec![false; BATCH],
        }
    }

    /// 在既有工作区上跑 AVX2 批解码，热路径零分配。
    ///
    /// # Panics
    ///
    /// 没有 AVX2、批大小不是 16、或任一条 LLR 长度不是 `N` 时 panic。
    pub fn decode_i8(&mut self, llrs: &[Vec<i8>], iters: usize) -> Avx2Outcome<'_> {
        assert!(avx2_available(), "当前 CPU 不支持 AVX2");
        assert_eq!(llrs.len(), BATCH, "AVX2 内核固定批 16");
        let n = wave_fec::N;
        for llr in llrs {
            assert_eq!(llr.len(), n);
        }
        for (b, llr) in llrs.iter().enumerate() {
            for v in 0..n {
                self.post[v * BATCH + b] = i16::from(llr[v]);
            }
        }
        // SAFETY: 已确认 AVX2 可用，批大小与缓冲区按 16 分配。
        unsafe { self.decode_loaded(iters) }
    }

    /// 扁平 LLR 入口：`llr` 按 `b * N + v` 存放，给 C ABI / 流式仿真用。
    ///
    /// # Panics
    ///
    /// 没有 AVX2、或 `llr.len()` 不是 `16 * N` 时 panic。
    pub fn decode_i8_flat(&mut self, llr: &[i8], iters: usize) -> Avx2Outcome<'_> {
        assert!(avx2_available(), "当前 CPU 不支持 AVX2");
        let n = wave_fec::N;
        assert_eq!(llr.len(), BATCH * n, "扁平 LLR 长度必须是 16 * N");
        for b in 0..BATCH {
            let src = &llr[b * n..(b + 1) * n];
            for v in 0..n {
                self.post[v * BATCH + b] = i16::from(src[v]);
            }
        }
        // SAFETY: 同上。
        unsafe { self.decode_loaded(iters) }
    }

    #[cfg(target_arch = "x86_64")]
    #[allow(unsafe_op_in_unsafe_fn)]
    #[target_feature(enable = "avx2")]
    unsafe fn decode_loaded(&mut self, iters: usize) -> Avx2Outcome<'_> {
        use std::arch::x86_64::{
            __m128i, __m256i, _mm_loadu_si128, _mm_packs_epi16, _mm_storeu_si128,
            _mm256_abs_epi16, _mm256_add_epi16, _mm256_and_si256, _mm256_blendv_epi8,
            _mm256_castsi256_si128, _mm256_cmpeq_epi16, _mm256_cmpgt_epi16,
            _mm256_cvtepi8_epi16, _mm256_extracti128_si256, _mm256_loadu_si256,
            _mm256_max_epi16, _mm256_min_epi16, _mm256_mullo_epi16, _mm256_set1_epi16,
            _mm256_setzero_si256, _mm256_slli_epi16, _mm256_storeu_si256, _mm256_sub_epi16,
        };

        let n = wave_fec::N;
        let rows = wave_fec::parity_rows();

        for row in &mut self.msgs {
            row.fill(0);
        }
        self.bits.fill(0);
        self.converged.fill(false);
        let mut used = iters;

        let zero = _mm256_setzero_si256();
        let one = _mm256_set1_epi16(1);
        let minus_one = _mm256_set1_epi16(-1);
        let lo_bound = _mm256_set1_epi16(-2048);
        let hi_bound = _mm256_set1_epi16(2048);
        let msg_lo = _mm256_set1_epi16(-127);
        let msg_hi = _mm256_set1_epi16(127);

        for it in 0..iters {
            for (r, row) in rows.iter().enumerate() {
                let mut min1 = _mm256_set1_epi16(i16::MAX);
                let mut min2 = min1;
                let mut idx1 = _mm256_setzero_si256();
                let mut negatives = _mm256_setzero_si256();

                {
                    let mrow = &self.msgs[r];
                    for (e, &v) in row.iter().enumerate() {
                        // SAFETY: 行内边索引 e < row.len()，批 16 个 i8 连续存放。
                        let msg = _mm256_cvtepi8_epi16(_mm_loadu_si128(
                            mrow.as_ptr().add(e * BATCH).cast::<__m128i>(),
                        ));
                        // SAFETY: v < N，post 按 v*16 连续 16 个 i16。
                        let pv = _mm256_loadu_si256(
                            self.post.as_ptr().add(v * BATCH).cast::<__m256i>(),
                        );
                        let ext = _mm256_sub_epi16(pv, msg);
                        let is_neg = _mm256_cmpgt_epi16(zero, ext);
                        negatives = _mm256_sub_epi16(negatives, is_neg);
                        let mag = _mm256_abs_epi16(ext);
                        let lt = _mm256_cmpgt_epi16(min1, mag);
                        let cand = _mm256_min_epi16(min2, mag);
                        min2 = _mm256_blendv_epi8(cand, min1, lt);
                        min1 = _mm256_min_epi16(min1, mag);
                        idx1 = _mm256_blendv_epi8(idx1, _mm256_set1_epi16(e as i16), lt);
                    }
                }

                let parity = _mm256_and_si256(negatives, one);
                let sign_all = _mm256_sub_epi16(one, _mm256_slli_epi16(parity, 1));

                let mrow = &mut self.msgs[r];
                for (e, &v) in row.iter().enumerate() {
                    // SAFETY: 同第一遍，e 在行内、v 在 [0, N)。
                    let old = _mm256_cvtepi8_epi16(_mm_loadu_si128(
                        mrow.as_ptr().add(e * BATCH).cast::<__m128i>(),
                    ));
                    let pv = _mm256_loadu_si256(
                        self.post.as_ptr().add(v * BATCH).cast::<__m256i>(),
                    );
                    let ext = _mm256_sub_epi16(pv, old);
                    let is_neg = _mm256_cmpgt_epi16(zero, ext);
                    let sign_ext = _mm256_blendv_epi8(one, minus_one, is_neg);
                    let is_idx1 =
                        _mm256_cmpeq_epi16(idx1, _mm256_set1_epi16(e as i16));
                    let magnitude = _mm256_blendv_epi8(min1, min2, is_idx1);
                    let signed = _mm256_mullo_epi16(
                        _mm256_mullo_epi16(sign_all, sign_ext),
                        magnitude,
                    );
                    let new_msg =
                        _mm256_min_epi16(_mm256_max_epi16(signed, msg_lo), msg_hi);

                    let low = _mm256_castsi256_si128(new_msg);
                    let high = _mm256_extracti128_si256::<1>(new_msg);
                    // SAFETY: 16 个 i16 饱和压成 16 个 i8，写回同一条边的 16 个码字。
                    _mm_storeu_si128(
                        mrow.as_mut_ptr().add(e * BATCH).cast::<__m128i>(),
                        _mm_packs_epi16(low, high),
                    );

                    let updated = _mm256_add_epi16(_mm256_sub_epi16(pv, old), new_msg);
                    let clamped =
                        _mm256_min_epi16(_mm256_max_epi16(updated, lo_bound), hi_bound);
                    // SAFETY: 同 v*16 的后验槽位，16 个 i16 连续。
                    _mm256_storeu_si256(
                        self.post.as_mut_ptr().add(v * BATCH).cast::<__m256i>(),
                        clamped,
                    );
                }
            }

            let mut all_done = true;
            for b in 0..BATCH {
                if self.converged[b] {
                    continue;
                }
                for v in 0..n {
                    self.bits[b * n + v] = u8::from(self.post[v * BATCH + b] < 0);
                }
                if wave_fec::syndrome_ok(&self.bits[b * n..(b + 1) * n]) {
                    self.converged[b] = true;
                } else {
                    all_done = false;
                }
            }
            if all_done {
                used = it + 1;
                break;
            }
        }

        Avx2Outcome {
            iterations: used,
            batch: BATCH,
            converged: &self.converged,
            bits: &self.bits,
        }
    }

    #[cfg(not(target_arch = "x86_64"))]
    unsafe fn decode_loaded(&mut self, _iters: usize) -> Avx2Outcome<'_> {
        unreachable!("非 x86_64 不存在 AVX2 路径")
    }
}

/// 16 路 i8 批解码。批大小不是 16 或没有 AVX2 时自动退回标量批解码。
///
/// 这个便捷入口每次调用会新建工作区；热路径请复用 [`Avx2Scratch`]。
///
/// # Panics
///
/// 批为空、或任一条 LLR 长度不是 `N` 时 panic。
#[must_use]
pub fn decode_batch_i8_fast(llrs: &[Vec<i8>], iters: usize) -> Vec<DecodeResult> {
    #[cfg(target_arch = "x86_64")]
    if llrs.len() == 16 && avx2_available() {
        let mut scratch = Avx2Scratch::new();
        let outcome = scratch.decode_i8(llrs, iters);
        let used = outcome.iterations;
        return (0..BATCH)
            .map(|b| DecodeResult {
                bits: outcome.bits_of(b).to_vec(),
                iterations: used,
                converged: outcome.converged[b],
            })
            .collect();
    }
    wave_fec::decode_batch_i8(llrs, iters)
}

#[cfg(test)]
mod tests {
    use super::*;
    use wave_fec::{K, N, encode, syndrome_ok};

    fn random_bits(len: usize, state: &mut u32) -> Vec<u8> {
        (0..len)
            .map(|_| {
                *state ^= *state << 13;
                *state ^= *state >> 17;
                *state ^= *state << 5;
                u8::from((*state >> 31) & 1 == 1)
            })
            .collect()
    }

    #[test]
    fn avx2_matches_scalar_batch_bit_exact() {
        if !avx2_available() {
            return;
        }
        let mut state = 0x1234_5678u32;
        let mut llrs = Vec::with_capacity(16);
        let mut infos = Vec::with_capacity(16);
        for _ in 0..16 {
            let u = random_bits(K, &mut state);
            let cw = encode(&u);
            assert!(syndrome_ok(&cw));
            infos.push(u);
            llrs.push(
                cw.iter()
                    .map(|&bit| if bit == 0 { 20i8 } else { -20 })
                    .collect::<Vec<i8>>(),
            );
        }
        let fast = decode_batch_i8_fast(&llrs, 20);
        let slow = wave_fec::decode_batch_i8(&llrs, 20);
        for b in 0..16 {
            assert_eq!(fast[b].bits, slow[b].bits, "第 {b} 条 AVX2 与标量不一致");
            assert_eq!(&fast[b].bits[..K], &infos[b][..]);
            assert_eq!(fast[b].bits.len(), N);
        }
    }

    #[test]
    fn scratch_reuse_matches_fresh_path() {
        if !avx2_available() {
            return;
        }
        let mut state = 0x5eed_1234u32;
        let mut scratch = Avx2Scratch::new();
        for round in 0..2 {
            let mut llrs = Vec::with_capacity(16);
            for _ in 0..16 {
                let u = random_bits(K, &mut state);
                let cw = encode(&u);
                llrs.push(
                    cw.iter()
                        .map(|&bit| if bit == 0 { 18i8 } else { -18 })
                        .collect::<Vec<i8>>(),
                );
            }
            let out = scratch.decode_i8(&llrs, 20);
            let reference = wave_fec::decode_batch_i8(&llrs, 20);
            for b in 0..16 {
                assert_eq!(
                    out.bits_of(b),
                    &reference[b].bits[..],
                    "第 {round} 轮第 {b} 条 scratch 与新建路径不一致"
                );
                assert_eq!(out.converged[b], reference[b].converged);
            }
        }
    }

    #[test]
    fn avx2_matches_scalar_on_noisy_llr() {
        if !avx2_available() {
            return;
        }
        let mut state = 0x0bad_f00du32;
        let mut llrs = Vec::with_capacity(16);
        for _ in 0..16 {
            let u = random_bits(K, &mut state);
            let cw = encode(&u);
            let mut llr = Vec::with_capacity(N);
            for &bit in &cw {
                state ^= state << 13;
                state ^= state >> 17;
                state ^= state << 5;
                let noise = i16::try_from((state >> 16) % 9).unwrap() - 4;
                let base = if bit == 0 { 10i16 } else { -10 };
                let value = (base + noise).clamp(-127, 127);
                llr.push(i8::try_from(value).unwrap());
            }
            llrs.push(llr);
        }
        let fast = decode_batch_i8_fast(&llrs, 20);
        let slow = wave_fec::decode_batch_i8(&llrs, 20);
        for b in 0..16 {
            assert_eq!(fast[b].bits, slow[b].bits, "带噪第 {b} 条 AVX2 与标量不一致");
            assert!(fast[b].converged, "带噪第 {b} 条未收敛");
        }
    }

    #[test]
    fn avx2_matches_scalar_without_early_exit() {
        if !avx2_available() {
            return;
        }
        let llrs: Vec<Vec<i8>> = (0..16)
            .map(|b| {
                (0..N)
                    .map(|v| if (v * 7 + b * 3) % 5 == 0 { 7i8 } else { -7 })
                    .collect()
            })
            .collect();
        let fast = decode_batch_i8_fast(&llrs, 20);
        let slow = wave_fec::decode_batch_i8(&llrs, 20);
        for b in 0..16 {
            assert_eq!(fast[b].bits, slow[b].bits, "未收敛第 {b} 条不一致");
            assert_eq!(fast[b].iterations, slow[b].iterations);
        }
    }
}
