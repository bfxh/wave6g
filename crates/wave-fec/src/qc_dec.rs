//! 最小 QC-LDPC 的 `no_std` 定点解码器：调用方提供 scratch，零堆分配。
//!
//! 结构与 `qc.rs` 的 `Z=32 / 4×8 / 码率 1/2` 完全一致，算法是分层归一化
//! min-sum 的 i8 消息 / i16 后验版本。校验行表是编译期常量，不再依赖
//! `OnceLock<Vec<Vec<usize>>>`。

#[cfg(test)]
use crate::qc_enc::K;
use crate::qc_enc::{MB, N, NB, Z};

/// 每条校验行的最大边数（4 条信息边 + 最多 2 条校验边）。
pub const MAX_ROW_EDGES: usize = 6;
/// 校验矩阵总边数。
pub const EDGES: usize = Z * 5 + Z * 6 * 3;

const fn shift(r: usize, c: usize) -> usize {
    (r * 7 + c * 11 + r * c * 3) % Z
}

const fn build_rows() -> [[usize; MAX_ROW_EDGES]; MB * Z] {
    let mut rows = [[0usize; MAX_ROW_EDGES]; MB * Z];
    let mut r = 0;
    while r < MB {
        let mut i = 0;
        while i < Z {
            let mut row = [0usize; MAX_ROW_EDGES];
            let mut c = 0;
            while c < NB - MB {
                row[c] = c * Z + (i + shift(r, c)) % Z;
                c += 1;
            }
            match r {
                0 => {
                    row[4] = 4 * Z + i;
                }
                1 => {
                    row[4] = 4 * Z + i;
                    row[5] = 5 * Z + i;
                }
                2 => {
                    row[4] = 5 * Z + i;
                    row[5] = 6 * Z + i;
                }
                _ => {
                    row[4] = 6 * Z + i;
                    row[5] = 7 * Z + i;
                }
            }
            rows[r * Z + i] = row;
            i += 1;
        }
        r += 1;
    }
    rows
}

/// 编译期校验行表；未使用的尾部槽位保持 0，不参与遍历。
pub const ROWS: [[usize; MAX_ROW_EDGES]; MB * Z] = build_rows();

/// 第 `row` 行的实际边数。
#[must_use]
pub const fn row_len(row: usize) -> usize {
    if row < Z { 5 } else { 6 }
}

/// 一次解码的可复用工作区：256 个后验、736 条消息、256 个判决位。
pub struct Scratch {
    post: [i16; N],
    msgs: [i8; EDGES],
    bits: [u8; N],
}

impl Scratch {
    /// 全零初始化，可放在 `static` 里。
    #[must_use]
    pub const fn new() -> Self {
        Self {
            post: [0; N],
            msgs: [0; EDGES],
            bits: [0; N],
        }
    }

    /// 最近一次解码的硬判决比特。
    #[must_use]
    pub fn bits(&self) -> &[u8; N] {
        &self.bits
    }
}

impl Default for Scratch {
    fn default() -> Self {
        Self::new()
    }
}

/// 一次解码的读数。
#[derive(Clone, Copy, Debug)]
pub struct DecodeOutcome {
    /// 实际迭代次数。
    pub iterations: usize,
    /// 是否在迭代内校验通过。
    pub converged: bool,
}

/// 用调用方 scratch 解码一条 i8 LLR；热路径不分配。
///
/// # Panics
///
/// `iters == 0` 时 panic。
#[must_use]
pub fn decode_i8_into(llr: &[i8; N], iters: usize, scratch: &mut Scratch) -> DecodeOutcome {
    assert!(iters > 0, "迭代数必须大于 0");
    let Scratch { post, msgs, bits } = scratch;

    for (p, &v) in post.iter_mut().zip(llr.iter()) {
        *p = i16::from(v);
    }
    msgs.fill(0);

    for it in 0..iters {
        let mut base = 0usize;
        for (r, row) in ROWS.iter().enumerate() {
            let len = row_len(r);
            let mrow = &mut msgs[base..base + len];

            let mut min1 = i16::MAX;
            let mut min2 = i16::MAX;
            let mut idx1 = 0usize;
            let mut negatives = 0usize;

            for (e, &v) in row[..len].iter().enumerate() {
                let ext = post[v] - i16::from(mrow[e]);
                if ext < 0 {
                    negatives += 1;
                }
                let mag = ext.abs();
                if mag < min1 {
                    min2 = min1;
                    min1 = mag;
                    idx1 = e;
                } else if mag < min2 {
                    min2 = mag;
                }
            }

            let sign_all = if negatives % 2 == 1 { -1i16 } else { 1 };
            for (e, &v) in row[..len].iter().enumerate() {
                let old = mrow[e];
                let ext = post[v] - i16::from(old);
                let sign_ext = if ext < 0 { -1i16 } else { 1 };
                let mag = if idx1 == e { min2 } else { min1 };
                let signed = (sign_all * sign_ext * mag).clamp(-127, 127);
                #[allow(clippy::cast_possible_truncation)]
                let new = signed as i8;
                post[v] = (post[v] + i16::from(new) - i16::from(old)).clamp(-2048, 2048);
                mrow[e] = new;
            }
            base += len;
        }

        for (bit, &p) in bits.iter_mut().zip(post.iter()) {
            *bit = u8::from(p < 0);
        }
        if syndrome_ok(bits) {
            return DecodeOutcome {
                iterations: it + 1,
                converged: true,
            };
        }
    }

    DecodeOutcome {
        iterations: iters,
        converged: false,
    }
}

/// 校验：`H·c = 0` 返回真。不分配内存。
#[must_use]
pub fn syndrome_ok(bits: &[u8; N]) -> bool {
    for (r, row) in ROWS.iter().enumerate() {
        let mut parity = 0u8;
        for &v in &row[..row_len(r)] {
            parity ^= bits[v];
        }
        if parity != 0 {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pseudo_bits(len: usize, seed: u32) -> Vec<u8> {
        let mut state = seed;
        (0..len)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                ((state >> 16) & 1) as u8
            })
            .collect()
    }

    fn llr_from(codeword: &[u8], amplitude: i8, flip_every: usize) -> [i8; N] {
        let mut llr = [0i8; N];
        for (i, &bit) in codeword.iter().enumerate() {
            let mut amp = amplitude.saturating_sub((i % 3) as i8);
            if flip_every != 0 && i % flip_every == 0 {
                amp = -amp;
            }
            let sign = if bit == 0 { 1 } else { -1 };
            llr[i] = sign * amp;
        }
        llr
    }

    #[test]
    fn static_rows_match_std_table() {
        let reference = crate::qc::parity_rows();
        assert_eq!(reference.len(), MB * Z);
        for (r, row) in reference.iter().enumerate() {
            assert_eq!(row.len(), row_len(r), "第 {r} 行长度不一致");
            for (e, &v) in row.iter().enumerate() {
                assert_eq!(ROWS[r][e], v, "第 {r} 行第 {e} 列不一致");
            }
        }
    }

    #[test]
    fn clean_decode_matches_std() {
        let u = pseudo_bits(K, 0x1234_5678);
        let cw = crate::qc::encode(&u);
        let llr = llr_from(&cw, 12, 0);

        let mut scratch = Scratch::new();
        let out = decode_i8_into(&llr, 20, &mut scratch);
        let reference = crate::qc::decode_i8(&llr, 20);

        assert!(out.converged);
        assert_eq!(scratch.bits(), &reference.bits[..]);
        assert_eq!(&scratch.bits()[..K], &u[..]);
    }

    #[test]
    fn noisy_decode_matches_std() {
        let u = pseudo_bits(K, 0x8765_4321);
        let cw = crate::qc::encode(&u);
        let llr = llr_from(&cw, 8, 17);

        let mut scratch = Scratch::new();
        let out = decode_i8_into(&llr, 30, &mut scratch);
        let reference = crate::qc::decode_i8(&llr, 30);

        assert_eq!(scratch.bits(), &reference.bits[..]);
        assert_eq!(out.iterations, reference.iterations);
        assert_eq!(out.converged, reference.converged);
    }

    #[test]
    fn scratch_reuse_matches_fresh() {
        let u = pseudo_bits(K, 0x0bad_f00d);
        let cw = crate::qc::encode(&u);
        let llr = llr_from(&cw, 10, 29);
        let mut scratch = Scratch::new();

        let first = decode_i8_into(&llr, 25, &mut scratch);
        let first_bits = *scratch.bits();
        let second = decode_i8_into(&llr, 25, &mut scratch);

        assert_eq!(first.converged, second.converged);
        assert_eq!(first.iterations, second.iterations);
        assert_eq!(first_bits, *scratch.bits());
    }

    #[test]
    fn syndrome_rejects_single_flip() {
        let u = pseudo_bits(K, 0xdead_beef);
        let cw = crate::qc::encode(&u);
        let mut bits = [0u8; N];
        bits.copy_from_slice(&cw);
        assert!(syndrome_ok(&bits));
        bits[23] ^= 1;
        assert!(!syndrome_ok(&bits));
    }
}
