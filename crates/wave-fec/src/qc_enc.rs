//! 最小 QC-LDPC 的 `no_std` 编码/校验内核：无堆分配、无全局状态。
//!
//! 与 `qc.rs` 的 `Z=32 / 4×8 / 码率 1/2` 结构逐位一致，供 MCU/FPGA 软核使用。
//! 解码（分层 min-sum）仍在 `qc.rs`，需要 `std`。

/// 提升因子。
pub const Z: usize = 32;
/// 块行数。
pub const MB: usize = 4;
/// 块列数。
pub const NB: usize = 8;
/// 码长（比特）。
pub const N: usize = NB * Z;
/// 信息位长度。
pub const K: usize = (NB - MB) * Z;

fn shift(r: usize, c: usize) -> usize {
    (r * 7 + c * 11 + r * c * 3) % Z
}

/// 编码：输入 `K` 个比特，写入 `N` 个比特的系统码字。
///
/// # Panics
///
/// `u.len() != K` 或 `cw.len() != N` 时 panic（嵌入式调用方应保证静态长度）。
pub fn encode_into(u: &[u8], cw: &mut [u8]) {
    assert_eq!(u.len(), K, "信息位长度必须是 {K}");
    assert_eq!(cw.len(), N, "码字长度必须是 {N}");
    cw[..K].copy_from_slice(u);

    for r in 0..MB {
        let mut acc = [0u8; Z];
        for c in 0..(NB - MB) {
            let s = shift(r, c);
            for i in 0..Z {
                acc[i] ^= u[c * Z + (i + s) % Z];
            }
        }
        if r > 0 {
            for i in 0..Z {
                acc[i] ^= cw[(MB + r - 1) * Z + i];
            }
        }
        cw[(MB + r) * Z..(MB + r + 1) * Z].copy_from_slice(&acc);
    }
}

/// 校验：`H·c = 0` 返回真。不分配内存，按需重算校验行。
#[must_use]
pub fn syndrome_ok(bits: &[u8]) -> bool {
    assert_eq!(bits.len(), N, "码字长度必须是 {N}");
    for r in 0..MB {
        for i in 0..Z {
            let mut parity = 0u8;
            for c in 0..(NB - MB) {
                parity ^= bits[c * Z + (i + shift(r, c)) % Z];
            }
            match r {
                0 => parity ^= bits[4 * Z + i],
                1 => parity ^= bits[4 * Z + i] ^ bits[5 * Z + i],
                2 => parity ^= bits[5 * Z + i] ^ bits[6 * Z + i],
                3 => parity ^= bits[6 * Z + i] ^ bits[7 * Z + i],
                _ => unreachable!(),
            }
            if parity != 0 {
                return false;
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    fn info() -> [u8; K] {
        let mut u = [0u8; K];
        let mut state = 0x1234_5678u32;
        for value in &mut u {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            *value = ((state >> 16) & 1) as u8;
        }
        u
    }

    #[test]
    fn matches_std_encoder_and_syndrome() {
        let u = info();
        let mut cw = [0u8; N];
        encode_into(&u, &mut cw);
        let reference = crate::qc::encode(&u);
        assert_eq!(&cw[..], &reference[..]);
        assert!(syndrome_ok(&cw));
    }

    #[test]
    fn detects_single_bit_flip() {
        let u = info();
        let mut cw = [0u8; N];
        encode_into(&u, &mut cw);
        cw[17] ^= 1;
        assert!(!syndrome_ok(&cw));
    }
}
