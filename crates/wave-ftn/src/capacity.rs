//! FTN 的"值不值"：折叠谱容量与两个界。
//!
//! 这一层不产生比特，只回答决策问题：把同样带宽下的符号率压到 `1/τ`，
//! 到底能多传多少信息？如果容量不支持，就不该继续调检测器。
//!
//! 口径：
//! - `rc_spectrum` 是 rRC 脉冲的能量谱 `|P(f)|²`（升余弦，峰值 `T`）；
//! - `folded_spectrum` 是 DTFT 折叠谱 `H(f)=(1/τT)Σ_n |P(f-n/τT)|²`，
//!   与 `autocorrelation` 的 `h[m]` 是同一对象的两个视角（有测试对拍）；
//! - `capacity_bit_per_s` 是匹配滤波上界（假设无限复杂度均衡 + 白化）；
//! - `isi_as_noise_capacity` 是不做均衡的下界（ISI 当噪声）。
//!
//! 两者都不是"可达"读数，是判据的两端。

use crate::FtnConfig;

/// 升余弦（RC）能量谱，`T=1`，峰值 1。
///
/// rRC 的 `|P(f)|²` 就是 RC 谱：平顶到 `(1-β)/2`，滚降到 `(1+β)/2`。
#[must_use]
pub fn rc_spectrum(f: f64, beta: f64) -> f64 {
    let a = f.abs();
    let inner = (1.0 - beta) / 2.0;
    let outer = (1.0 + beta) / 2.0;
    if a <= inner {
        1.0
    } else if a >= outer {
        0.0
    } else {
        0.5 * (1.0 + (std::f64::consts::PI * (a - inner) / beta).cos())
    }
}

/// 折叠谱 `H(f)`：`τ=1` 时退化成 `rc_spectrum`。
#[must_use]
pub fn folded_spectrum(f: f64, cfg: &FtnConfig) -> f64 {
    let tau = f64::from(cfg.tau);
    let spacing = 1.0 / tau;
    let beta = f64::from(cfg.beta);
    let mut sum = 0.0;
    // rRC 支撑是 (1+β)/2，折叠周期是 1/τ，最多叠 4 项（τ≥0.5 时足够）。
    for n in -4i32..=4 {
        let shifted = f - f64::from(n) * spacing;
        sum += rc_spectrum(shifted, beta);
    }
    sum / tau
}

/// 离散抽头 `h[m]` 的 DTFT 幅值，用来和 `folded_spectrum` 对拍。
#[must_use]
pub fn taps_response(f: f64, cfg: &FtnConfig, taps: &[f32]) -> f64 {
    let tau = f64::from(cfg.tau);
    let mut re = 0.0;
    let mut im = 0.0;
    for (m, &tap) in taps.iter().enumerate() {
        let phase = -2.0 * std::f64::consts::PI * f * m as f64 * tau;
        re += f64::from(tap) * phase.cos();
        im += f64::from(tap) * phase.sin();
    }
    (re * re + im * im).sqrt()
}

/// 匹配滤波上界：`∫ log2(1 + snr·H(f)) df`，单位 bit/s（复维度）。
///
/// `snr` 是每个复符号的 `Es/N0`。
#[must_use]
pub fn capacity_bit_per_s(cfg: &FtnConfig, snr: f64, bins: usize) -> f64 {
    let tau = f64::from(cfg.tau);
    let half = 1.0 / (2.0 * tau);
    let width = 2.0 * half / bins as f64;
    let mut total = 0.0;
    for i in 0..bins {
        let f = -half + (i as f64 + 0.5) * width;
        let h = folded_spectrum(f, cfg);
        total += (1.0 + snr * h).log2() * width;
    }
    total
}

/// 同样带宽下 Nyquist（`τ=1`）的匹配滤波上界。
#[must_use]
pub fn nyquist_capacity(snr: f64, beta: f64, bins: usize) -> f64 {
    #[allow(clippy::cast_possible_truncation)]
    let cfg = FtnConfig {
        tau: 1.0,
        beta: beta as f32,
        ..FtnConfig::default()
    };
    capacity_bit_per_s(&cfg, snr, bins)
}

/// 用实际（截断）抽头算的匹配滤波上界，单位 bit/s。
///
/// 频域响应直接取 `h[m]` 的 DTFT，和 `ibdfe` / `synth_observed` 用的是
/// 同一组抽头；`capacity_bit_per_s` 的解析 RC 只当参考。
#[must_use]
pub fn capacity_from_taps(cfg: &FtnConfig, taps: &[f32], snr: f64, bins: usize) -> f64 {
    let tau = f64::from(cfg.tau);
    let half = 1.0 / (2.0 * tau);
    let width = 2.0 * half / bins as f64;
    let mut total = 0.0;
    for i in 0..bins {
        let f = -half + (i as f64 + 0.5) * width;
        let h2 = taps_response(f, cfg, taps).powi(2);
        total += (1.0 + snr * h2).log2() * width;
    }
    total
}

/// 是否把 ISI 当噪声（不做均衡）的下界，单位 bit/s。
#[must_use]
pub fn isi_as_noise_capacity(cfg: &FtnConfig, taps: &[f32], snr: f64) -> f64 {
    let h0 = f64::from(taps[0]);
    let isi: f64 = taps[1..].iter().map(|&h| f64::from(h) * f64::from(h)).sum();
    let noise = 1.0 / snr;
    let sinr = h0 * h0 / (isi + noise);
    let symbol_rate = 1.0 / f64::from(cfg.tau);
    symbol_rate * (1.0 + sinr).log2()
}

/// 固定带宽 `B=(1+β)/(2T)` 下的频谱效率。
#[must_use]
pub fn spectral_efficiency(capacity_bit_per_s: f64, beta: f64) -> f64 {
    capacity_bit_per_s / ((1.0 + beta) / 2.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::autocorrelation;

    #[test]
    fn rc_spectrum_shape() {
        let beta = 0.3f64;
        assert!((rc_spectrum(0.0, beta) - 1.0).abs() < 1e-12);
        assert!((rc_spectrum((1.0 - beta) / 2.0, beta) - 1.0).abs() < 1e-12);
        assert!((rc_spectrum((1.0 + beta) / 2.0, beta)).abs() < 1e-12);
        assert!((rc_spectrum(0.9, beta)).abs() < 1e-12);
    }

    #[test]
    fn folded_spectrum_is_periodic() {
        // 解析折叠谱以 1/τ 为周期，且 τ=1 时退化成常值（Nyquist 折叠）。
        let cfg = FtnConfig {
            tau: 0.8,
            ..FtnConfig::default()
        };
        for f in [-0.3f64, -0.1, 0.0, 0.2] {
            let a = folded_spectrum(f, &cfg);
            let b = folded_spectrum(f + 1.0 / f64::from(cfg.tau), &cfg);
            assert!((a - b).abs() < 1e-9, "f={f}: {a} vs {b}");
        }
    }

    #[test]
    fn taps_capacity_tracks_analytic_at_tau_one() {
        // τ=1 时抽头近似 δ，抽头容量应和解析值同量级（截断误差允许 ±25%）。
        let cfg = FtnConfig {
            tau: 1.0,
            ..FtnConfig::default()
        };
        let taps = autocorrelation(&cfg, 10);
        let snr = 100.0f64;
        let from_taps = capacity_from_taps(&cfg, &taps, snr, 2048);
        let analytic = capacity_bit_per_s(&cfg, snr, 2048);
        assert!(
            (from_taps - analytic).abs() / analytic < 0.25,
            "抽头 {from_taps} vs 解析 {analytic}"
        );
        let ideal = snr.log2();
        assert!((from_taps - ideal).abs() / ideal < 0.05, "τ=1 应接近 log2(1+snr)");
    }

    #[test]
    fn capacity_grows_with_snr() {
        let cfg = FtnConfig {
            tau: 0.8,
            ..FtnConfig::default()
        };
        let mut previous = 0.0;
        for snr in [1.0f64, 10.0, 100.0, 1000.0] {
            let c = capacity_bit_per_s(&cfg, snr, 2048);
            assert!(c > previous, "snr={snr}");
            previous = c;
        }
    }

    #[test]
    fn nyquist_aliases_to_flat_spectrum() {
        // rRC 是 Nyquist 脉冲：以 1/T 折叠后能量谱是常数 T，容量等于理想 Nyquist。
        let cfg = FtnConfig {
            tau: 1.0,
            ..FtnConfig::default()
        };
        for f in [-0.49f64, -0.3, -0.1, 0.0, 0.2, 0.45] {
            let value = folded_spectrum(f, &cfg);
            assert!((value - 1.0).abs() < 1e-9, "f={f} 折叠谱 {value}");
        }
        let snr = 1000.0f64;
        let se = spectral_efficiency(nyquist_capacity(snr, 0.3, 4096), 0.3);
        let ideal = 2.0 / 1.3 * snr.log2();
        assert!((se - ideal).abs() / ideal < 0.02, "se={se} 与理想 {ideal}");
    }

    #[test]
    fn isi_as_noise_is_below_matched_bound() {
        for tau in [0.8f32, 0.7] {
            let cfg = FtnConfig {
                tau,
                ..FtnConfig::default()
            };
            let taps = autocorrelation(&cfg, 10);
            for snr in [10.0f64, 100.0] {
                let matched = spectral_efficiency(capacity_bit_per_s(&cfg, snr, 2048), 0.3);
                let lower = spectral_efficiency(isi_as_noise_capacity(&cfg, &taps, snr), 0.3);
                assert!(
                    lower < matched,
                    "tau={tau} snr={snr}: 下界 {lower} 不该超过上界 {matched}"
                );
            }
        }
    }
}
