//! 3GPP TR 38.901 TDL-A / TDL-C 抽头表。
//!
//! 表里的时延是**归一化**值（Sionna 的 `TDL-A.json` / `TDL-C.json` 原样抄录），
//! 使用时按目标 RMS 时延扩展缩放，再按采样率量化成整数样本延迟。
//! 每个抽头的复增益按 `CN(0, 10^(P/10))` 独立取相位——即“块衰落”假设：
//! 一帧内信道不变，帧间重新取相位。没有多普勒，也没有空间相关性。

use wave_core::{Complex32, Rng};

use crate::ofdm::Tap;

/// 一条归一化抽头：时延（相对 RMS=1 的无量纲值）与功率（dB）。
#[derive(Clone, Copy, Debug)]
pub struct TdlTap {
    /// 归一化时延，乘以缩放因子后得到秒。
    pub delay_norm: f32,
    /// 平均功率，dB。
    pub power_db: f32,
}

/// 一份 TDL 剖面。
#[derive(Clone, Copy, Debug)]
pub struct TdlProfile {
    /// 剖面名，仅用于打印。
    pub name: &'static str,
    /// 抽头表。
    pub taps: &'static [TdlTap],
}

const fn tap(delay_norm: f32, power_db: f32) -> TdlTap {
    TdlTap {
        delay_norm,
        power_db,
    }
}

/// TDL-A（NLOS，23 抽头）。
pub const TDL_A: TdlProfile = TdlProfile {
    name: "TDLA",
    taps: &[
        tap(0.0000, -13.4), tap(0.3819, 0.0), tap(0.4025, -2.2), tap(0.5868, -4.0),
        tap(0.4610, -6.0), tap(0.5375, -8.2), tap(0.6708, -9.9), tap(0.5750, -10.5),
        tap(0.7618, -7.5), tap(1.5375, -15.9), tap(1.8978, -6.6), tap(2.2242, -16.7),
        tap(2.1718, -12.4), tap(2.4942, -15.2), tap(2.5119, -10.8), tap(3.0582, -11.3),
        tap(4.0810, -12.7), tap(4.4579, -16.2), tap(4.5695, -18.3), tap(4.7966, -18.9),
        tap(5.0066, -16.6), tap(5.3043, -19.9), tap(9.6586, -29.7),
    ],
};

/// TDL-C（NLOS，24 抽头）。
#[allow(clippy::approx_constant)] // 0.6366 是 38.901 原表的抽头幅度，不是 2/π
pub const TDL_C: TdlProfile = TdlProfile {
    name: "TDLC",
    taps: &[
        tap(0.0000, -4.4), tap(0.2099, -1.2), tap(0.2219, -3.5), tap(0.2329, -5.2),
        tap(0.2176, -2.5), tap(0.6366, 0.0), tap(0.6448, -2.2), tap(0.6560, -3.9),
        tap(0.6584, -7.4), tap(0.7935, -7.1), tap(0.8213, -10.7), tap(0.9336, -11.1),
        tap(1.2285, -5.1), tap(1.3083, -6.8), tap(2.1704, -8.7), tap(2.7105, -13.2),
        tap(4.2589, -13.9), tap(4.6003, -13.9), tap(5.4902, -15.8), tap(5.6077, -17.1),
        tap(6.3065, -16.0), tap(6.6374, -15.7), tap(7.0427, -21.6), tap(8.6523, -22.8),
    ],
};

impl TdlProfile {
    /// 线形功率归一化到总和 1 之后，抽头表自身的 RMS 时延（归一化单位）。
    #[must_use]
    pub fn rms_norm(&self) -> f32 {
        let total: f32 = self.taps.iter().map(|t| 10f32.powf(t.power_db / 10.0)).sum();
        let second: f32 = self
            .taps
            .iter()
            .map(|t| 10f32.powf(t.power_db / 10.0) * t.delay_norm * t.delay_norm)
            .sum();
        (second / total).sqrt()
    }

    /// 把归一化时延缩放成目标 RMS 时延扩展（秒）后的绝对时延。
    #[must_use]
    pub fn delays_s(&self, rms_delay_s: f32) -> Vec<f32> {
        let factor = rms_delay_s / self.rms_norm();
        self.taps.iter().map(|t| t.delay_norm * factor).collect()
    }

    /// 生成整数样本延迟的抽头，增益按 `CN(0, p)` 随机取相位。
    ///
    /// 延迟四舍五入到最近样本；`fs_hz` 越高量化误差越小。所有路径的
    /// 线形功率之和归一化为 1，方便按 SNR 直接加噪。
    #[must_use]
    pub fn sample_taps(&self, fs_hz: f32, rms_delay_s: f32, rng: &mut Rng) -> Vec<Tap> {
        let mut taps: Vec<Tap> = self
            .delays_s(rms_delay_s)
            .iter()
            .zip(self.taps)
            .map(|(&delay_s, t)| {
                let power = 10f32.powf(t.power_db / 10.0);
                let sigma = (power / 2.0).sqrt();
                Tap {
                    delay: (delay_s * fs_hz).round() as usize,
                    gain: Complex32::new(sigma * rng.gaussian_f32(), sigma * rng.gaussian_f32()),
                }
            })
            .collect();
        // 单次实现的功率和围绕 1 波动，按实现值归一化，保证加噪 SNR 的口径固定。
        let total: f32 = taps.iter().map(|t| t.gain.norm2()).sum();
        let scale = 1.0 / total.sqrt();
        for tap in &mut taps {
            tap.gain = tap.gain.scale(scale);
        }
        taps
    }

    /// 50% 相干带宽（Hz），由频域自相关 `R(Δf)=Σp e^{-j2πΔf τ}` 首次跌破 0.5 的位置给出。
    #[must_use]
    pub fn coherence_bandwidth_50(&self, rms_delay_s: f32) -> f32 {
        let delays = self.delays_s(rms_delay_s);
        let total: f32 = self.taps.iter().map(|t| 10f32.powf(t.power_db / 10.0)).sum();
        let step = 1.0e5f32;
        let mut df = 0.0f32;
        for _ in 0..10_000 {
            df += step;
            let (mut re, mut im) = (0.0f32, 0.0f32);
            for (&delay, t) in delays.iter().zip(self.taps) {
                let p = 10f32.powf(t.power_db / 10.0);
                let phase = -core::f32::consts::TAU * df * delay;
                re += p * phase.cos();
                im += p * phase.sin();
            }
            if (re * re + im * im).sqrt() / total < 0.5 {
                return df;
            }
        }
        df
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tables_have_the_documented_shape() {
        assert_eq!(TDL_A.taps.len(), 23);
        assert_eq!(TDL_C.taps.len(), 24);
        // 峰值功率：A 在第 2 抽头 0 dB，C 在第 6 抽头 0 dB。
        assert_eq!(TDL_A.taps[1].power_db, 0.0);
        assert_eq!(TDL_C.taps[5].power_db, 0.0);
        // 38.901 表里易抄错的三个点。
        assert_eq!(TDL_A.taps[10].power_db, -6.6);
        assert_eq!(TDL_A.taps[16].power_db, -12.7);
        assert_eq!(TDL_A.taps[18].power_db, -18.3);
        assert_eq!(TDL_A.taps.last().unwrap().power_db, -29.7);
        assert_eq!(TDL_C.taps.last().unwrap().power_db, -22.8);
    }

    #[test]
    fn scaling_hits_the_target_rms() {
        for profile in [TDL_A, TDL_C] {
            let delays = profile.delays_s(300e-9);
            let total: f32 = profile.taps.iter().map(|t| 10f32.powf(t.power_db / 10.0)).sum();
            let rms = (delays
                .iter()
                .zip(profile.taps)
                .map(|(&d, t)| 10f32.powf(t.power_db / 10.0) * d * d)
                .sum::<f32>()
                / total)
                .sqrt();
            assert!((rms - 300e-9).abs() < 1e-12, "{profile:?} RMS={rms}");
        }
    }

    #[test]
    fn sample_taps_keep_power_and_fit_cp() {
        let mut rng = Rng::new(7);
        let fs = 30.72e6;
        for profile in [TDL_A, TDL_C] {
            let taps = profile.sample_taps(fs, 300e-9, &mut rng);
            assert_eq!(taps.len(), profile.taps.len());
            let power: f32 = taps.iter().map(|t| t.gain.norm2()).sum();
            assert!((power - 1.0).abs() < 1e-5, "功率={power}");
            assert!(taps.iter().all(|t| t.delay <= 144), "抽头超出 4.7us CP");
        }
    }

    #[test]
    fn coherence_bandwidth_matches_rule_of_thumb() {
        // 300 ns RMS 时 50% 相干带宽的经验值在 1/(5*RMS)≈0.67 MHz 附近。
        let bw = TDL_A.coherence_bandwidth_50(300e-9);
        assert!((0.3e6..10e6).contains(&bw), "Bc={bw}");
        let bw = TDL_C.coherence_bandwidth_50(300e-9);
        assert!((0.3e6..10e6).contains(&bw), "Bc={bw}");
    }
}
