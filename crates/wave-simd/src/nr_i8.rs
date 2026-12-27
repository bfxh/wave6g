//! 38.212 NR LDPC 的 AVX2 16 路 i8 批解码。
//!
//! 16 条码字作为 16 个 lane：后验 i16、消息 i8、无归一化因子。
//! 运算顺序与 [`wave_fec::NrCode::decode_i8`] 一致，目标是逐位相同。

#![allow(unsafe_code)]

use std::arch::x86_64::{
    __m128i, __m256i, _mm_loadu_si128, _mm_packs_epi16, _mm_storeu_si128,
    _mm256_abs_epi16, _mm256_add_epi16, _mm256_and_si256, _mm256_blendv_epi8,
    _mm256_castsi256_si128, _mm256_cmpeq_epi16, _mm256_cmpgt_epi16,
    _mm256_cvtepi8_epi16, _mm256_extracti128_si256, _mm256_loadu_si256,
    _mm256_max_epi16, _mm256_min_epi16, _mm256_movemask_epi8, _mm256_mulhrs_epi16,
    _mm256_mullo_epi16,    _mm256_set1_epi16, _mm256_setzero_si256, _mm256_slli_epi16, _mm256_storeu_si256,
    _mm256_sub_epi16,
};
use wave_fec::{BaseGraph, NrCode};

/// 固定批大小。
pub const NR_I8_BATCH: usize = 16;

/// 一次 16 路解码的结果。
pub struct NrI8Outcome<'a> {
    /// 实际迭代数（整批停止时的轮数）。
    pub iterations: usize,
    /// 每条码字是否收敛。
    pub converged: &'a [bool],
    /// 判决比特，lane-major：`v * 16 + b`。
    pub bits: &'a [u8],
}

impl NrI8Outcome<'_> {
    /// 取第 `b` 条码字的 `N` 个判决比特。
    ///
    /// # Panics
    ///
    /// `b >= 16` 时 panic。
    #[must_use]
    pub fn bits_of(&self, b: usize) -> Vec<u8> {
        assert!(b < NR_I8_BATCH);
        let n = self.bits.len() / NR_I8_BATCH;
        (0..n).map(|v| self.bits[v * NR_I8_BATCH + b]).collect()
    }
}

/// 可复用的 16 路 i8 工作区。
pub struct NrI8Scratch {
    code: NrCode,
    post: Vec<i16>,
    msgs: Vec<Vec<i8>>,
    bits: Vec<u8>,
    converged: [bool; NR_I8_BATCH],
    min1: Vec<__m256i>,
    min2: Vec<__m256i>,
    idx1: Vec<__m256i>,
    negatives: Vec<__m256i>,
    acc: Vec<u128>,
}

impl NrI8Scratch {
    /// 为一个 `(bg, z)` 配置预分配工作区。
    ///
    /// # Panics
    ///
    /// 当前 CPU 没有 AVX2 时 panic。
    #[must_use]
    pub fn new(bg: BaseGraph, z: usize) -> Self {
        assert!(avx2_available(), "当前 CPU 不支持 AVX2");
        let code = NrCode::new(bg, z);
        let n = code.n();
        let zero = unsafe { _mm256_setzero_si256() };
        Self {
            post: vec![0i16; n * NR_I8_BATCH],
            msgs: code
                .parity_rows()
                .iter()
                .map(|row| vec![0i8; row.len() * z * NR_I8_BATCH])
                .collect(),
            bits: vec![0u8; n * NR_I8_BATCH],
            code,
            converged: [false; NR_I8_BATCH],
            min1: vec![zero; z],
            min2: vec![zero; z],
            idx1: vec![zero; z],
            negatives: vec![zero; z],
            acc: vec![0u128; z],
        }
    }

    /// 码长 `N`。
    #[must_use]
    pub fn n(&self) -> usize {
        self.code.n()
    }

    /// 信息位长度 `K`。
    #[must_use]
    pub fn k(&self) -> usize {
        self.code.k()
    }

    /// 扁平入口：`llr` 按 `b * N + v` 存放，长度 `16 * N`。
    ///
    /// # Panics
    ///
    /// `llr.len() != 16 * N` 时 panic。
    pub fn decode_i8_flat(&mut self, llr: &[i8], iters: usize) -> NrI8Outcome<'_> {
        let n = self.code.n();
        assert_eq!(llr.len(), NR_I8_BATCH * n, "扁平 LLR 长度必须是 16 * N");
        for b in 0..NR_I8_BATCH {
            let src = &llr[b * n..(b + 1) * n];
            for v in 0..n {
                self.post[v * NR_I8_BATCH + b] = i16::from(src[v]);
            }
        }
        // SAFETY: `new` 已确认 AVX2 可用，输入长度已校验，缓冲区按 16 路分配。
        unsafe { self.decode_loaded(iters) }
    }

    #[allow(unsafe_op_in_unsafe_fn)]
    #[target_feature(enable = "avx2")]
    unsafe fn decode_loaded(&mut self, iters: usize) -> NrI8Outcome<'_> {
        let n = self.code.n();
        let z = self.code.z();
        let rows = self.code.parity_rows();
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
        let alpha = _mm256_set1_epi16(26_214);

        for it in 0..iters {
            for (r, row) in rows.iter().enumerate() {
                for slot in &mut self.min1 {
                    *slot = _mm256_set1_epi16(i16::MAX);
                }
                for slot in &mut self.min2 {
                    *slot = _mm256_set1_epi16(i16::MAX);
                }
                self.idx1.fill(zero);
                self.negatives.fill(zero);

                let mrow = &self.msgs[r];
                for (e, &(c, s)) in row.iter().enumerate() {
                    let s = usize::from(s) % z;
                    let base = c * z;
                    let mut v = base + s;
                    for k in 0..z {
                        // SAFETY: 边槽 e*z+k 处有 16 个连续 i8；v < N，后验 16 个 i16。
                        let msg = _mm256_cvtepi8_epi16(_mm_loadu_si128(
                            mrow.as_ptr().add((e * z + k) * NR_I8_BATCH).cast::<__m128i>(),
                        ));
                        let pv = _mm256_loadu_si256(
                            self.post.as_ptr().add(v * NR_I8_BATCH).cast::<__m256i>(),
                        );
                        let ext = _mm256_sub_epi16(pv, msg);
                        let is_neg = _mm256_cmpgt_epi16(zero, ext);
                        self.negatives[k] = _mm256_sub_epi16(self.negatives[k], is_neg);
                        let mag = _mm256_abs_epi16(ext);
                        let lt = _mm256_cmpgt_epi16(self.min1[k], mag);
                        let cand = _mm256_min_epi16(self.min2[k], mag);
                        self.min2[k] = _mm256_blendv_epi8(cand, self.min1[k], lt);
                        self.min1[k] = _mm256_min_epi16(self.min1[k], mag);
                        self.idx1[k] = _mm256_blendv_epi8(
                            self.idx1[k],
                            _mm256_set1_epi16(i16::try_from(e).expect("行内边数 < 32768")),
                            lt,
                        );
                        v += 1;
                        if v == base + z {
                            v = base;
                        }
                    }
                }

                for k in 0..z {
                    let parity = _mm256_and_si256(self.negatives[k], one);
                    let sign_all = _mm256_sub_epi16(one, _mm256_slli_epi16(parity, 1));
                    self.negatives[k] = sign_all;
                }

                let mrow = &mut self.msgs[r];
                for (e, &(c, s)) in row.iter().enumerate() {
                    let s = usize::from(s) % z;
                    let base = c * z;
                    let mut v = base + s;
                    for k in 0..z {
                        let slot = (e * z + k) * NR_I8_BATCH;
                        // SAFETY: 同上，边槽与后验槽都在分配范围内。
                        let old = _mm256_cvtepi8_epi16(_mm_loadu_si128(
                            mrow.as_ptr().add(slot).cast::<__m128i>(),
                        ));
                        let pv = _mm256_loadu_si256(
                            self.post.as_ptr().add(v * NR_I8_BATCH).cast::<__m256i>(),
                        );
                        let ext = _mm256_sub_epi16(pv, old);
                        let is_neg = _mm256_cmpgt_epi16(zero, ext);
                        let sign_ext = _mm256_blendv_epi8(one, minus_one, is_neg);
                        let is_idx1 = _mm256_cmpeq_epi16(
                            self.idx1[k],
                            _mm256_set1_epi16(i16::try_from(e).expect("行内边数 < 32768")),
                        );
                        let magnitude =
                            _mm256_blendv_epi8(self.min1[k], self.min2[k], is_idx1);
                        let signed = _mm256_mullo_epi16(
                            _mm256_mullo_epi16(self.negatives[k], sign_ext),
                            _mm256_mulhrs_epi16(magnitude, alpha),
                        );
                        let new_msg = _mm256_min_epi16(
                            _mm256_max_epi16(signed, msg_lo),
                            msg_hi,
                        );

                        let low = _mm256_castsi256_si128(new_msg);
                        let high = _mm256_extracti128_si256::<1>(new_msg);
                        // SAFETY: 16 个 i16 压成 16 个 i8，写回同一条边。
                        _mm_storeu_si128(
                            mrow.as_mut_ptr().add(slot).cast::<__m128i>(),
                            _mm_packs_epi16(low, high),
                        );

                        let updated = _mm256_add_epi16(_mm256_sub_epi16(pv, old), new_msg);
                        let clamped =
                            _mm256_min_epi16(_mm256_max_epi16(updated, lo_bound), hi_bound);
                        // SAFETY: 同 v*16 的后验槽。
                        _mm256_storeu_si256(
                            self.post.as_mut_ptr().add(v * NR_I8_BATCH).cast::<__m256i>(),
                            clamped,
                        );
                        v += 1;
                        if v == base + z {
                            v = base;
                        }
                    }
                }
            }

            // 判决：每个 i16 lane 取符号；movemask 的偶数字节位拼成 16 位。
            for v in 0..n {
                let pv = _mm256_loadu_si256(
                    self.post.as_ptr().add(v * NR_I8_BATCH).cast::<__m256i>(),
                );
                let mask = _mm256_movemask_epi8(_mm256_cmpgt_epi16(zero, pv)) as u32;
                let mut neg = 0u16;
                for b in 0..NR_I8_BATCH {
                    neg |= (((mask >> (2 * b)) & 1) as u16) << b;
                }
                for b in 0..NR_I8_BATCH {
                    if !self.converged[b] {
                        self.bits[v * NR_I8_BATCH + b] = ((neg >> b) & 1) as u8;
                    }
                }
            }

            // syndrome：16 条码字的比特打成一个 u128 逐列 XOR。
            let mut bad = 0u128;
            for row in rows {
                self.acc.fill(0);
                for &(c, s) in row {
                    let s = usize::from(s) % z;
                    let base = c * z;
                    let mut v = base + s;
                    for slot in self.acc.iter_mut() {
                        let bytes: [u8; 16] = self.bits[v * NR_I8_BATCH..v * NR_I8_BATCH + 16]
                            .try_into()
                            .expect("16 lane");
                        *slot ^= u128::from_le_bytes(bytes);
                        v += 1;
                        if v == base + z {
                            v = base;
                        }
                    }
                }
                for &a in &self.acc {
                    bad |= a;
                }
            }
            let mut all_done = true;
            for b in 0..NR_I8_BATCH {
                if !self.converged[b] {
                    if (bad >> b) & 1 == 0 {
                        self.converged[b] = true;
                    } else {
                        all_done = false;
                    }
                }
            }
            if all_done {
                used = it + 1;
                break;
            }
        }

        NrI8Outcome {
            iterations: used,
            converged: &self.converged,
            bits: &self.bits,
        }
    }
}

#[cfg(target_arch = "x86_64")]
fn avx2_available() -> bool {
    std::is_x86_feature_detected!("avx2")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn info(k: usize, seed: usize) -> Vec<u8> {
        let mut state = 0x9e37_79b9u32 ^ (seed as u32).wrapping_mul(0x85eb_ca6b);
        (0..k)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 17;
                state ^= state << 5;
                u8::from((state >> 31) & 1 == 1)
            })
            .collect()
    }

    #[test]
    fn i8_avx2_matches_scalar_clean() {
        if !avx2_available() {
            return;
        }
        let code = NrCode::new(BaseGraph::Bg1, 64);
        let n = code.n();
        let k = code.k();
        let mut flat = vec![0i8; NR_I8_BATCH * n];
        let mut infos = Vec::new();
        for b in 0..NR_I8_BATCH {
            let u = info(k, b);
            let cw = code.encode(&u);
            for v in 0..n {
                flat[b * n + v] = if cw[v] == 0 { 16 } else { -16 };
            }
            infos.push(u);
        }
        let mut scratch = NrI8Scratch::new(BaseGraph::Bg1, 64);
        let out = scratch.decode_i8_flat(&flat, 20);
        assert!(out.iterations <= 20);
        for b in 0..NR_I8_BATCH {
            let scalar = code.decode_i8(
                &flat[b * n..(b + 1) * n],
                20,
            );
            assert_eq!(out.bits_of(b), scalar.bits, "第 {b} 条 i8 与标量不一致");
            assert_eq!(out.converged[b], scalar.converged);
            assert_eq!(&out.bits_of(b)[..k], &infos[b][..]);
        }
    }

    #[test]
    fn i8_avx2_matches_scalar_noisy() {
        if !avx2_available() {
            return;
        }
        let code = NrCode::new(BaseGraph::Bg2, 32);
        let n = code.n();
        let mut flat = vec![0i8; NR_I8_BATCH * n];
        let mut state = 0x0bad_f00du32;
        for b in 0..NR_I8_BATCH {
            let u = info(code.k(), b);
            let cw = code.encode(&u);
            for v in 0..n {
                state ^= state << 13;
                state ^= state >> 17;
                state ^= state << 5;
                let noise = i16::try_from((state >> 16) % 7).expect("7") - 3;
                let base = if cw[v] == 0 { 10i16 } else { -10 };
                let value = (base + noise).clamp(-127, 127);
                #[allow(clippy::cast_possible_truncation)]
                {
                    flat[b * n + v] = value as i8;
                }
            }
        }
        let mut scratch = NrI8Scratch::new(BaseGraph::Bg2, 32);
        let out = scratch.decode_i8_flat(&flat, 20);
        for b in 0..NR_I8_BATCH {
            let scalar = code.decode_i8(
                &flat[b * n..(b + 1) * n],
                20,
            );
            assert_eq!(out.bits_of(b), scalar.bits, "带噪第 {b} 条不一致");
            assert_eq!(out.converged[b], scalar.converged);
        }
    }

    #[test]
    fn i8_extreme_llrs_match_scalar() {
        if !avx2_available() {
            return;
        }
        let code = NrCode::new(BaseGraph::Bg1, 64);
        let n = code.n();
        let mut flat = vec![0i8; NR_I8_BATCH * n];
        for b in 0..NR_I8_BATCH {
            let cw = code.encode(&info(code.k(), 100 + b));
            for v in 0..n {
                flat[b * n + v] = if cw[v] == 0 { 127 } else { -127 };
            }
        }
        let mut scratch = NrI8Scratch::new(BaseGraph::Bg1, 64);
        let out = scratch.decode_i8_flat(&flat, 20);
        for b in 0..NR_I8_BATCH {
            let scalar = code.decode_i8(&flat[b * n..(b + 1) * n], 20);
            assert_eq!(out.bits_of(b), scalar.bits, "±127 第 {b} 条");
            assert_eq!(out.converged[b], scalar.converged);
        }
    }

    #[test]
    fn i8_scratch_reuse_clears_state() {
        if !avx2_available() {
            return;
        }
        let code = NrCode::new(BaseGraph::Bg2, 32);
        let n = code.n();
        let mut a = vec![0i8; NR_I8_BATCH * n];
        let mut b = vec![0i8; NR_I8_BATCH * n];
        for lane in 0..NR_I8_BATCH {
            let cw_a = code.encode(&info(code.k(), lane));
            let cw_b = code.encode(&info(code.k(), 50 + lane));
            for v in 0..n {
                a[lane * n + v] = if cw_a[v] == 0 { 12 } else { -12 };
                b[lane * n + v] = if cw_b[v] == 0 { -7 } else { 7 };
            }
        }
        let mut scratch = NrI8Scratch::new(BaseGraph::Bg2, 32);
        let first: Vec<Vec<u8>> = {
            let out = scratch.decode_i8_flat(&a, 20);
            (0..NR_I8_BATCH).map(|lane| out.bits_of(lane).to_vec()).collect()
        };
        let second: Vec<Vec<u8>> = {
            let out = scratch.decode_i8_flat(&b, 20);
            (0..NR_I8_BATCH).map(|lane| out.bits_of(lane).to_vec()).collect()
        };
        for lane in 0..NR_I8_BATCH {
            let scalar_a = code.decode_i8(&a[lane * n..(lane + 1) * n], 20);
            let scalar_b = code.decode_i8(&b[lane * n..(lane + 1) * n], 20);
            assert_eq!(first[lane], scalar_a.bits, "第一批 lane={lane}");
            assert_eq!(second[lane], scalar_b.bits, "复用后 lane={lane}");
        }
    }
}
