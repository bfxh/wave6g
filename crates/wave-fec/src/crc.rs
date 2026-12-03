//! 38.212 的 CRC24A：`D^24 + D^23 + D^18 + D^17 + D^14 + D^11 + D^10
//! + D^7 + D^6 + D^5 + D^4 + D^3 + D + 1`，即 `0x864CFB`。
//!
//! 与 38.212 一致，CRC 直接由信息位算寄存器余数（不额外补 24 个零），
//! 然后按高位在前追加。

const POLY: u32 = 0x0086_4CFB;
const MASK: u32 = 0x00FF_FFFF;

/// 38.212 的 CRC11：`D^11 + D^10 + D^9 + D^5 + 1`。去掉最高次后低 11 位是 `0x621`。
const POLY11: u32 = 0x621;

/// 38.212 的 CRC6：`D^6 + D^5 + 1`，低 6 位 `0x21`。
const POLY6: u32 = 0x21;

/// 38.212 的 CRC16：`D^16 + D^12 + D^5 + 1`，低 16 位 `0x1021`。
const POLY16: u32 = 0x1021;

/// 38.212 的 CRC24B：`D^24 + D^23 + D^6 + D^5 + D + 1`，低 24 位 `0x800063`。
const POLY24B: u32 = 0x0080_0063;
const MASK6: u32 = 0x3F;
const MASK11: u32 = 0x7FF;
const MASK16: u32 = 0xFFFF;

fn crc_bits(bits: &[u8], mut crc: u32, poly: u32, width: u32, mask: u32) -> u32 {
    for &bit in bits {
        let msb = (crc >> (width - 1)) & 1;
        crc = (crc << 1) & mask;
        if msb != u32::from(bit & 1) {
            crc ^= poly;
        }
    }
    crc
}

fn append_bits_into(bits: &[u8], out: &mut [u8], crc: u32, width: usize) {
    assert_eq!(
        out.len(),
        bits.len() + width,
        "输出长度必须是信息位长度 + {width}"
    );
    out[..bits.len()].copy_from_slice(bits);
    for i in 0..width {
        #[allow(clippy::cast_possible_truncation)]
        let shift = (width - 1 - i) as u32;
        out[bits.len() + i] = ((crc >> shift) & 1) as u8;
    }
}

/// 计算 24 位 CRC 余数。
#[must_use]
pub fn crc24a(bits: &[u8]) -> u32 {
    crc_bits(bits, 0, POLY, 24, MASK)
}

/// 计算 11 位 CRC 余数。
#[must_use]
pub fn crc11(bits: &[u8]) -> u32 {
    crc_bits(bits, 0, POLY11, 11, MASK11)
}

/// 计算 6 位 CRC 余数。
#[must_use]
pub fn crc6(bits: &[u8]) -> u32 {
    crc_bits(bits, 0, POLY6, 6, MASK6)
}

/// 计算 16 位 CRC 余数。
#[must_use]
pub fn crc16(bits: &[u8]) -> u32 {
    crc_bits(bits, 0, POLY16, 16, MASK16)
}

/// 计算 24 位 CRC-B 余数。
#[must_use]
pub fn crc24b(bits: &[u8]) -> u32 {
    crc_bits(bits, 0, POLY24B, 24, MASK)
}

/// 追加 6 位 CRC 到调用方缓冲区。
///
/// # Panics
///
/// `out.len() != bits.len() + 6` 时 panic。
pub fn append_crc6_into(bits: &[u8], out: &mut [u8]) {
    append_bits_into(bits, out, crc6(bits), 6);
}

/// 追加 6 位 CRC。
#[cfg(feature = "std")]
#[must_use]
pub fn append_crc6(bits: &[u8]) -> Vec<u8> {
    let mut out = vec![0u8; bits.len() + 6];
    append_crc6_into(bits, &mut out);
    out
}

/// 校验带 CRC6 的帧；长度至少 6。
#[must_use]
pub fn check_crc6(bits: &[u8]) -> bool {
    bits.len() >= 6 && crc6(bits) == 0
}

/// 追加 16 位 CRC 到调用方缓冲区。
///
/// # Panics
///
/// `out.len() != bits.len() + 16` 时 panic。
pub fn append_crc16_into(bits: &[u8], out: &mut [u8]) {
    append_bits_into(bits, out, crc16(bits), 16);
}

/// 追加 16 位 CRC。
#[cfg(feature = "std")]
#[must_use]
pub fn append_crc16(bits: &[u8]) -> Vec<u8> {
    let mut out = vec![0u8; bits.len() + 16];
    append_crc16_into(bits, &mut out);
    out
}

/// 校验带 CRC16 的帧；长度至少 16。
#[must_use]
pub fn check_crc16(bits: &[u8]) -> bool {
    bits.len() >= 16 && crc16(bits) == 0
}

/// 追加 24 位 CRC 到调用方缓冲区。
///
/// # Panics
///
/// `out.len() != bits.len() + 24` 时 panic。
pub fn append_crc24a_into(bits: &[u8], out: &mut [u8]) {
    append_bits_into(bits, out, crc24a(bits), 24);
}

/// 追加 24 位 CRC，返回 `bits.len() + 24` 的帧。
#[cfg(feature = "std")]
#[must_use]
pub fn append_crc24a(bits: &[u8]) -> Vec<u8> {
    let mut out = vec![0u8; bits.len() + 24];
    append_crc24a_into(bits, &mut out);
    out
}

/// 校验带 CRC 的帧；长度至少 24。
#[must_use]
pub fn check_crc24a(bits: &[u8]) -> bool {
    bits.len() >= 24 && crc24a(bits) == 0
}

/// 追加 11 位 CRC 到调用方缓冲区。
///
/// # Panics
///
/// `out.len() != bits.len() + 11` 时 panic。
pub fn append_crc11_into(bits: &[u8], out: &mut [u8]) {
    append_bits_into(bits, out, crc11(bits), 11);
}

/// 追加 11 位 CRC。
#[cfg(feature = "std")]
#[must_use]
pub fn append_crc11(bits: &[u8]) -> Vec<u8> {
    let mut out = vec![0u8; bits.len() + 11];
    append_crc11_into(bits, &mut out);
    out
}

/// 校验带 CRC11 的帧；长度至少 11。
#[must_use]
pub fn check_crc11(bits: &[u8]) -> bool {
    bits.len() >= 11 && crc11(bits) == 0
}

/// 追加 24 位 CRC-B 到调用方缓冲区。
///
/// # Panics
///
/// `out.len() != bits.len() + 24` 时 panic。
pub fn append_crc24b_into(bits: &[u8], out: &mut [u8]) {
    append_bits_into(bits, out, crc24b(bits), 24);
}

/// 追加 24 位 CRC-B。
#[cfg(feature = "std")]
#[must_use]
pub fn append_crc24b(bits: &[u8]) -> Vec<u8> {
    let mut out = vec![0u8; bits.len() + 24];
    append_crc24b_into(bits, &mut out);
    out
}

/// 校验带 CRC24B 的帧；长度至少 24。
#[must_use]
pub fn check_crc24b(bits: &[u8]) -> bool {
    bits.len() >= 24 && crc24b(bits) == 0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_py3gpp_vector() {
        // py3gpp 0.6.0 nrCRCEncode(info, "24A") 的输出。
        let info = [1u8, 0, 1, 1, 0, 0, 1, 0, 1];
        let expected = [
            1u8, 0, 1, 1, 0, 0, 1, 0, 1, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 1, 0, 1, 1, 1, 0, 1, 1,
            0, 1, 0, 0, 1,
        ];
        assert_eq!(append_crc24a(&info), expected);
        assert!(check_crc24a(&expected));
    }

    #[test]
    fn crc11_matches_py3gpp_vector() {
        let info = [1u8, 0, 1, 1, 0, 0, 1, 0, 1];
        let expected = [1u8, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 1, 0, 1, 1, 1, 0];
        assert_eq!(append_crc11(&info), expected);
        assert!(check_crc11(&expected));
    }

    #[test]
    fn crc6_matches_py3gpp_vector() {
        let info = [1u8, 0, 1, 1, 0, 0, 1, 0, 1];
        let expected = [1u8, 0, 1, 1, 0, 0, 1, 0, 1, 0, 1, 1, 1, 0, 1];
        assert_eq!(append_crc6(&info), expected);
        assert!(check_crc6(&expected));
    }

    #[test]
    fn crc16_matches_py3gpp_vector() {
        let info = [1u8, 0, 1, 1, 0, 0, 1, 0, 1];
        let expected = [
            1u8, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1, 0, 0, 1, 0,
        ];
        assert_eq!(append_crc16(&info), expected);
        assert!(check_crc16(&expected));
    }

    #[test]
    fn crc24b_matches_reference_vector() {
        let info = [1u8, 0, 1, 1, 0, 0, 1, 0, 1];
        let expected = [
            1u8, 0, 1, 1, 0, 0, 1, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 1, 0, 1, 1, 1, 0, 1,
            0, 1, 0, 1, 1,
        ];
        assert_eq!(append_crc24b(&info), expected);
        assert!(check_crc24b(&expected));
    }

    #[test]
    fn into_variants_match_allocating_wrappers() {
        let info: Vec<u8> = (0..77).map(|i| u8::from(i % 5 == 0)).collect();
        macro_rules! check {
            ($into:ident, $wrap:ident, $width:expr) => {{
                let mut out = vec![0u8; info.len() + $width];
                $into(&info, &mut out);
                assert_eq!(out, $wrap(&info), "{} 与包装版本不一致", stringify!($into));
            }};
        }
        check!(append_crc6_into, append_crc6, 6);
        check!(append_crc11_into, append_crc11, 11);
        check!(append_crc16_into, append_crc16, 16);
        check!(append_crc24a_into, append_crc24a, 24);
        check!(append_crc24b_into, append_crc24b, 24);
    }

    #[test]
    fn detects_single_bit_error() {
        let info: Vec<u8> = (0..100).map(|i| u8::from(i % 3 == 0)).collect();
        let framed = append_crc24a(&info);
        assert!(check_crc24a(&framed));
        for pos in [0usize, 37, 99, 100, 123] {
            let mut bad = framed.clone();
            bad[pos] ^= 1;
            assert!(!check_crc24a(&bad), "第 {pos} 位翻转未检出");
        }
    }
}
