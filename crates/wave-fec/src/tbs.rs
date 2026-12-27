//! 38.214 5.1.3.2 的 TBS 量化，以及 LBRM 的 `N_ref` 截断。
//!
//! 这里只做“给定 RE 数 / 目标码率 / 调制阶数 / 层数 → TBS”的纯算术，
//! 不涉及 MCS 表选择，也不模拟 UE 的软缓存能力。`N_ref` 按 38.212
//! 5.4.2.1 实现为 `floor(TBS_LBRM/(C·R_LBRM))`（`R_LBRM=2/3`），
//! 真实的 UE 软缓存分区还需要 `N_soft` 能力参数，本仓库不建模。

/// 38.214 表 5.1.3.2-1：`N_info <= 3824` 时的 TBS 候选（升序）。
const TBS_TABLE: [u32; 93] = [
    24, 32, 40, 48, 56, 64, 72, 80,
    88, 96, 104, 112, 120, 128, 136, 144,
    152, 160, 168, 176, 184, 192, 208, 224,
    240, 256, 272, 288, 304, 320, 336, 352,
    368, 384, 408, 432, 456, 480, 504, 528,
    552, 576, 608, 640, 672, 704, 736, 768,
    808, 848, 888, 928, 984, 1032, 1064, 1128,
    1160, 1192, 1224, 1256, 1288, 1320, 1352, 1416,
    1480, 1544, 1608, 1672, 1736, 1800, 1864, 1928,
    2024, 2088, 2152, 2216, 2280, 2408, 2472, 2536,
    2600, 2664, 2728, 2792, 2856, 2976, 3104, 3240,
    3368, 3496, 3624, 3752, 3824,
];

/// 每个 PRB 的可用 RE 数，`symbols` 为调度符号数，`dmrs`/`overhead` 为每 PRB 扣除。
#[must_use]
pub fn n_re_per_prb(symbols: u32, dmrs: u32, overhead: u32) -> u32 {
    12 * symbols - dmrs - overhead
}

/// 一个 TB 的总 RE 数：`min(156, N'_RE) * n_prb`。
#[must_use]
pub fn n_re_total(n_re_prime: u32, n_prb: u32) -> u32 {
    n_re_prime.min(156) * n_prb
}

fn tbs_table_lookup(n_info_prime: u32) -> u32 {
    for &tbs in &TBS_TABLE {
        if tbs >= n_info_prime {
            return tbs;
        }
    }
    TBS_TABLE[TBS_TABLE.len() - 1]
}

/// 38.214 5.1.3.2 的 TBS 计算。
///
/// `r_x1024` 是表里的目标码率 ×1024（例如 QPSK MCS 0 为 120）。
#[must_use]
pub fn tbs(n_re: u32, r_x1024: u32, qm: u32, layers: u32) -> u32 {
    assert!(r_x1024 > 0 && qm > 0 && layers > 0);
    let n_info = n_re as f64 * f64::from(r_x1024) / 1024.0 * f64::from(qm) * f64::from(layers);
    if n_info <= 3824.0 {
        let n = (n_info.log2().floor() as i32 - 6).max(3) as u32;
        let step = 1u32 << n;
        let n_info_prime = ((n_info / f64::from(step)).floor() as u32).saturating_mul(step).max(24);
        return tbs_table_lookup(n_info_prime);
    }
    let n = ((n_info - 24.0).log2().floor() as i32 - 5).max(0) as u32;
    let step = 1u64 << n;
    let rounded = ((n_info - 24.0) / step as f64).round() as u64 * step;
    let n_info_prime = (rounded as u32).max(3840);
    let r = f64::from(r_x1024) / 1024.0;
    let x = u64::from(n_info_prime) + 24;
    if r <= 0.25 {
        let c = x.div_ceil(3816);
        let tbs = 8 * c * (x.div_ceil(8 * c)) - 24;
        tbs as u32
    } else if n_info_prime <= 8424 {
        (8 * x.div_ceil(8) - 24) as u32
    } else {
        let c = x.div_ceil(8424);
        (8 * c * x.div_ceil(8 * c) - 24) as u32
    }
}

/// 38.212 表 5.4.2.1-1：按配置带宽的最大 PRB 数取 LBRM 的 `n_PRB,LBRM`。
#[must_use]
pub const fn lbrm_max_prb(bw_prb: u32) -> u32 {
    if bw_prb < 33 {
        32
    } else if bw_prb <= 66 {
        66
    } else if bw_prb <= 107 {
        107
    } else if bw_prb <= 135 {
        135
    } else if bw_prb <= 162 {
        162
    } else if bw_prb <= 217 {
        217
    } else {
        273
    }
}

/// LBRM 的 TBS：`N_RE=156·min(n_prb,max_prb)`，码率固定 948/1024。
///
/// `qm` 为小区配置的最大调制阶数（未配置时按 64QAM 即 6）；`layers` 为
/// UE 支持的最大层数。38.214 的 LBRM 不按实际 DMRS/开销扣 RE。
#[must_use]
pub fn tbs_lbrm(max_prb: u32, n_prb: u32, qm: u32, layers: u32) -> u32 {
    let prb = n_prb.min(max_prb);
    tbs(156 * prb, 948, qm, layers.max(1))
}

/// LBRM 每码块的循环缓冲上限：`N_ref = floor(TBS_LBRM/(C·R_LBRM))`，
/// `R_LBRM=2/3`（38.212 5.4.2.1）。
#[must_use]
pub fn n_ref(tbs_lbrm: u32, c: u32) -> u32 {
    assert!(c > 0);
    tbs_lbrm.saturating_mul(3) / (2 * c)
}

/// 环形缓冲长度：`N_cb = min(N, N_ref)`。
#[must_use]
pub fn n_cb(n: u32, n_ref: u32) -> u32 {
    n.min(n_ref)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_tbs_hits_table() {
        // 100 PRB × 12×13 RE，QPSK 120/1024，1 层：N_info=4560？不，先取小配置。
        let n_re = n_re_total(n_re_per_prb(13, 12, 0), 4);
        let t = tbs(n_re, 120, 2, 1);
        assert!(TBS_TABLE.contains(&t), "TBS={t} 不在表里");
    }

    #[test]
    fn quantization_is_monotone() {
        let n_re = n_re_total(n_re_per_prb(13, 12, 0), 52);
        let mut last = 0;
        for mcs_r in [120u32, 193, 308, 449, 602, 948] {
            let t = tbs(n_re, mcs_r, 2, 1);
            assert!(t >= last, "TBS 随码率应单调：{last} → {t}");
            last = t;
        }
    }

    #[test]
    fn large_tbs_multiple_of_8_minus_24() {
        let n_re = n_re_total(n_re_per_prb(13, 12, 0), 273);
        let t = tbs(n_re, 948, 8, 4);
        assert!(t > 8424);
        assert_eq!((t + 24) % 8, 0, "大 TBS 必须满足 (TBS+24)%8==0");
    }

    #[test]
    fn lbrm_max_prb_table() {
        assert_eq!(lbrm_max_prb(32), 32);
        assert_eq!(lbrm_max_prb(33), 66);
        assert_eq!(lbrm_max_prb(107), 107);
        assert_eq!(lbrm_max_prb(135), 135);
        assert_eq!(lbrm_max_prb(162), 162);
        assert_eq!(lbrm_max_prb(217), 217);
        assert_eq!(lbrm_max_prb(273), 273);
    }

    #[test]
    fn lbrm_caps_prb_and_nref() {
        let full = tbs_lbrm(273, 273, 8, 4);
        let capped = tbs_lbrm(100, 273, 8, 4);
        assert!(capped < full, "LBRM 截 PRB 后 TBS 应变小");
        let nr = n_ref(capped, 4);
        assert!(nr > 0);
        assert_eq!(n_cb(5000, nr), nr.min(5000));
    }
}
