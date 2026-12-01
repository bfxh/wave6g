//! 粗定时与 CFO 估计：只用 CP 的自相关，不依赖导频。
//!
//! 适用边界：理想采样钟、单天线、CP 长度大于最大时延；CFO 只估计一个
//! 公共相位斜坡，不做残余相位跟踪。估计范围受 `|Δf| < 1/(2T_u)` 限制，
//! 即半个子载波间隔以内不会混叠。

use wave_core::Complex32;

use crate::ofdm::Ofdm;

/// 给一段时域样本乘上 `exp(j2πΔf n/fs)`，`n` 从 0 开始。
pub fn apply_cfo(samples: &mut [Complex32], cfo_hz: f32, fs_hz: f32) {
    let step = core::f32::consts::TAU * cfo_hz / fs_hz;
    for (n, sample) in samples.iter_mut().enumerate() {
        let phase = step * n as f32;
        *sample = *sample * Complex32::new(phase.cos(), phase.sin());
    }
}

/// CP 相关度：`|Σ x[o+i]·conj(x[o+n+i])|² / (Σ|x|²)²`，归一化到 0..=1。
///
/// `offset` 是符号起点（CP 的第一个样本）。越界返回 0。
#[must_use]
pub fn cp_metric(ofdm: &Ofdm, samples: &[Complex32], offset: usize) -> f32 {
    let (n, cp) = (ofdm.n(), ofdm.cp());
    if cp == 0 || offset + n + cp > samples.len() {
        return 0.0;
    }
    let mut corr = Complex32::ZERO;
    let (mut energy_a, mut energy_b) = (0.0f32, 0.0f32);
    for i in 0..cp {
        let a = samples[offset + i];
        let b = samples[offset + n + i];
        corr += a * b.conj();
        energy_a += a.norm2();
        energy_b += b.norm2();
    }
    if energy_a <= 0.0 || energy_b <= 0.0 {
        return 0.0;
    }
    corr.norm2() / (energy_a * energy_b)
}

/// 多个连续 OFDM 符号的 CP 相关度之和，用于低 SNR 下更稳的粗定时。
///
/// `symbols` 是帧内符号数；任一窗口越界就跳过该符号。
#[must_use]
pub fn cp_metric_frame(ofdm: &Ofdm, samples: &[Complex32], offset: usize, symbols: usize) -> f32 {
    let (n, cp) = (ofdm.n(), ofdm.cp());
    if cp == 0 {
        return 0.0;
    }
    let len = ofdm.symbol_len();
    let mut corr = Complex32::ZERO;
    let (mut energy_a, mut energy_b) = (0.0f32, 0.0f32);
    for s in 0..symbols {
        let base = offset + s * len;
        if base + n + cp > samples.len() {
            break;
        }
        for i in 0..cp {
            let a = samples[base + i];
            let b = samples[base + n + i];
            corr += a * b.conj();
            energy_a += a.norm2();
            energy_b += b.norm2();
        }
    }
    if energy_a <= 0.0 || energy_b <= 0.0 {
        return 0.0;
    }
    corr.norm2() / (energy_a * energy_b)
}

/// 在 `0..=max_offset` 内找 CP 相关度最大的起点。
#[must_use]
pub fn coarse_timing(ofdm: &Ofdm, samples: &[Complex32], max_offset: usize) -> usize {
    let mut best = 0usize;
    let mut best_metric = -1.0f32;
    let limit = max_offset.min(samples.len().saturating_sub(ofdm.symbol_len()));
    for offset in 0..=limit {
        let metric = cp_metric(ofdm, samples, offset);
        if metric > best_metric {
            best_metric = metric;
            best = offset;
        }
    }
    best
}

/// 用 CP 与尾部样本的相位差估计 CFO（Hz）。
///
/// 相位差 `≈ 2πΔf·N/fs`，所以 `Δf = angle / (2π·N/fs)`。
/// `offset` 应是 [`coarse_timing`] 的结果。
#[must_use]
pub fn estimate_cfo(ofdm: &Ofdm, samples: &[Complex32], offset: usize, fs_hz: f32) -> f32 {
    let (n, cp) = (ofdm.n(), ofdm.cp());
    if cp == 0 || offset + n + cp > samples.len() {
        return 0.0;
    }
    let mut corr = Complex32::ZERO;
    for i in 0..cp {
        corr += samples[offset + i] * samples[offset + n + i].conj();
    }
    // CP 在前、尾部在后，正 CFO 让尾部相位超前，`conj` 后角度取负。
    let angle = corr.im.atan2(corr.re);
    -angle / (core::f32::consts::TAU * n as f32 / fs_hz)
}

/// 多符号 CP 相位差估计 CFO：先把 `symbols` 个符号的相关值相加再取角度。
///
/// 单符号在低 SNR 时相关值可能落到噪声上，角度会跳到 ±π；多符号求和把
/// 方差压到 1/symbols，代价是要求帧内 CFO 不变。
#[must_use]
pub fn estimate_cfo_frame(
    ofdm: &Ofdm,
    samples: &[Complex32],
    offset: usize,
    symbols: usize,
    fs_hz: f32,
) -> f32 {
    let (n, cp) = (ofdm.n(), ofdm.cp());
    if cp == 0 {
        return 0.0;
    }
    let len = ofdm.symbol_len();
    let mut corr = Complex32::ZERO;
    for s in 0..symbols {
        let base = offset + s * len;
        if base + n + cp > samples.len() {
            break;
        }
        for i in 0..cp {
            corr += samples[base + i] * samples[base + n + i].conj();
        }
    }
    if corr.norm2() < 1e-12 {
        return 0.0;
    }
    let angle = corr.im.atan2(corr.re);
    -angle / (core::f32::consts::TAU * n as f32 / fs_hz)
}

#[cfg(test)]
mod tests {
    use wave_core::Rng;

    use super::*;
    use crate::qam::{Modulation, map_bits};

    fn symbol(ofdm: &Ofdm, rng: &mut Rng) -> Vec<Complex32> {
        let bits: Vec<u8> = (0..2 * ofdm.bins().len())
            .map(|_| u8::from(rng.next_u64() & 1 == 1))
            .collect();
        ofdm.modulate(&map_bits(&bits, Modulation::Qpsk))
    }

    #[test]
    fn timing_finds_prefix_offset() {
        let ofdm = Ofdm::new(64, 16);
        let mut rng = Rng::new(0x51_7c);
        let mut samples = vec![Complex32::new(0.1, -0.2); 7];
        samples.extend(symbol(&ofdm, &mut rng));
        let offset = coarse_timing(&ofdm, &samples, 12);
        assert_eq!(offset, 7, "粗定时落在 CP 起点");
    }

    #[test]
    fn cfo_estimate_and_correction() {
        let ofdm = Ofdm::new(64, 16);
        let fs = 0.96e6f32;
        let scs = fs / 64.0;
        let cfo = 0.3 * scs;
        let mut rng = Rng::new(0x0f0f);
        let mut samples = symbol(&ofdm, &mut rng);
        let samples_before = samples.clone();
        apply_cfo(&mut samples, cfo, fs);
        let estimated = estimate_cfo(&ofdm, &samples, 0, fs);
        assert!((estimated - cfo).abs() < 0.02 * scs, "估 {estimated} vs {cfo}");
        let original = ofdm.demodulate(&samples_before);
        apply_cfo(&mut samples, -estimated, fs);
        let taps = [crate::ofdm::Tap {
            delay: 0,
            gain: Complex32::new(1.0, 0.0),
        }];
        let back = ofdm.demodulate_equalized(&samples, &taps);
        for (a, b) in original.iter().zip(&back) {
            assert!((*a - *b).norm2() < 1e-3, "校正后应还原星座");
        }
    }

    #[test]
    fn multi_symbol_frame_cfo_restore() {
        let ofdm = Ofdm::new(64, 16);
        let fs = 0.96e6f32;
        let scs = fs / 64.0;
        let mut rng = Rng::new(0x77aa);
        let mut frame = Vec::new();
        let mut originals = Vec::new();
        for _ in 0..8 {
            let s = symbol(&ofdm, &mut rng);
            originals.extend(ofdm.demodulate(&s));
            frame.extend(s);
        }
        apply_cfo(&mut frame, 0.1 * scs, fs);
        let est = estimate_cfo_frame(&ofdm, &frame, 0, 8, fs);
        apply_cfo(&mut frame, -est, fs);
        for s in 0..8 {
            let y = ofdm.demodulate(&frame[s * ofdm.symbol_len()..(s + 1) * ofdm.symbol_len()]);
            for (a, b) in originals[s * ofdm.bins().len()..(s + 1) * ofdm.bins().len()].iter().zip(&y) {
                assert!((*a - *b).norm2() < 1e-3, "第 {s} 个符号未还原");
            }
        }
    }

    #[test]
    fn cfo_estimate_noise_distribution() {
        let ofdm = Ofdm::new(64, 16);
        let fs = 0.96e6f32;
        let sigma = (1.0 / (2.0 * 10f32.powf(4.0 / 10.0))).sqrt();
        let mut rng = Rng::new(0x3131);
        let mut bad = 0usize;
        for _ in 0..200 {
            let mut frame = Vec::new();
            for _ in 0..8 {
                let mut s = symbol(&ofdm, &mut rng);
                wave_core::add_awgn(&mut s, sigma, &mut rng);
                frame.extend(s);
            }
            let est = estimate_cfo_frame(&ofdm, &frame, 0, 8, fs) / (fs / 64.0);
            if est.abs() > 0.02 {
                bad += 1;
            }
        }
        println!("bad={bad}/200");
        assert!(bad <= 20, "低 SNR 的 CP-CFO 估计坏帧 {bad}/200");
    }

    #[test]
    fn zero_cfo_estimate_is_zero() {
        let ofdm = Ofdm::new(64, 16);
        let fs = 0.96e6f32;
        let mut rng = Rng::new(0x1234);
        let samples = symbol(&ofdm, &mut rng);
        assert!(estimate_cfo(&ofdm, &samples, 0, fs).abs() < 1e-3);
    }

    #[test]
    fn cfo_wide_but_estimable_near_half_scs() {
        let ofdm = Ofdm::new(64, 16);
        let fs = 0.96e6f32;
        let scs = fs / 64.0;
        let mut rng = Rng::new(0x9999);
        let mut samples = symbol(&ofdm, &mut rng);
        // 正好 0.5 scs 时相位差 = π，正负号会混叠；取 0.45 scs 验证边界内可用。
        apply_cfo(&mut samples, 0.45 * scs, fs);
        let estimated = estimate_cfo(&ofdm, &samples, 0, fs);
        assert!((estimated - 0.45 * scs).abs() < 0.03 * scs);
    }
}
