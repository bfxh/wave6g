//! 超奈奎斯特（FTN）最小切片。
//!
//! 这里不做信道编码，也不做同步：只回答三个能判红的问题——
//!
//! 1. `τ=1` 时 rRC 在整数采样点上真的没有 ISI；
//! 2. `τ<1` 时 ISI 真的出现，且能被消除；
//! 3. 同样的带宽下，符号率提升 `1/τ` 后 BER 付了多少代价。
//!
//! 判决用 QPSK 硬判，消除用"原始判决 → 减去全部 ISI → 再判"的两级结构。
//! 这是最小可用版本，不是最优检测器（最优是 BCJR/MLSE）。

#![allow(clippy::needless_range_loop)]
#![allow(clippy::too_many_arguments)]
#![forbid(unsafe_code)]

use wave_core::Complex32;

pub mod capacity;
pub mod ibdfe;

/// 默认每符号采样数（Nyquist 采样率）。
pub const SPS: usize = 16;
/// 脉冲截断窗（单位：符号周期）。
pub const SPAN: f32 = 12.0;
/// 默认滚降。
pub const BETA: f32 = 0.3;

/// 一条 FTN 链路的参数。
#[derive(Clone, Copy, Debug)]
pub struct FtnConfig {
    /// 压缩因子 `τ`：`1.0` 是 Nyquist，`<1` 是 FTN。
    pub tau: f32,
    /// rRC 滚降。
    pub beta: f32,
    /// 每符号采样数。
    pub sps: usize,
    /// 脉冲截断窗。
    pub span: f32,
}

impl Default for FtnConfig {
    fn default() -> Self {
        Self {
            tau: 0.8,
            beta: BETA,
            sps: SPS,
            span: SPAN,
        }
    }
}

/// QPSK 归一化幅度：`|a|² = 1`。
pub const AMP: f32 = core::f32::consts::FRAC_1_SQRT_2;

/// ISI 自相关 `h[m] = ∫ p(t) p(t - mτ) dt`，`m = 0..=max_lag`。
#[must_use]
pub fn autocorrelation(cfg: &FtnConfig, max_lag: usize) -> Vec<f32> {
    const DT: f32 = 1.0 / 256.0;
    let mut taps = Vec::with_capacity(max_lag + 1);
    for m in 0..=max_lag {
        let lag = m as f32 * cfg.tau;
        let edge = cfg.span + lag;
        let steps = (2.0 * edge / DT) as usize;
        let mut acc = 0.0f32;
        for i in 0..=steps {
            let t = -edge + i as f32 * DT;
            acc += wave_core::pulse::rrc_windowed(t, cfg.beta, cfg.span)
                * wave_core::pulse::rrc_windowed(t - lag, cfg.beta, cfg.span);
        }
        taps.push(acc * DT);
    }
    taps
}

/// 生成连续时间波形：`x[n] = Σ_k a_k p(n/sps - kτ)`。
#[must_use]
pub fn modulate(symbols: &[Complex32], cfg: &FtnConfig) -> Vec<Complex32> {
    let last = (symbols.len().saturating_sub(1)) as f32 * cfg.tau;
    let len = ((last + cfg.span) * cfg.sps as f32) as usize + 1;
    let mut out = vec![Complex32::ZERO; len];
    for (k, symbol) in symbols.iter().enumerate() {
        let center = k as f32 * cfg.tau * cfg.sps as f32;
        let start = ((center - cfg.span * cfg.sps as f32).max(0.0)) as usize;
        let end = ((center + cfg.span * cfg.sps as f32) as usize).min(len - 1);
        for n in start..=end {
            let t = n as f32 / cfg.sps as f32 - k as f32 * cfg.tau;
            let p = wave_core::pulse::rrc_windowed(t, cfg.beta, cfg.span);
            out[n] += symbol.scale(p);
        }
    }
    out
}

/// 匹配滤波后的采样与噪声增益。
#[derive(Clone, Debug)]
pub struct Correlated {
    /// 相关输出 `y_k`。
    pub symbols: Vec<Complex32>,
    /// `h[0..=LAG]`。
    pub taps: Vec<f32>,
    /// 相关后噪声方差相对波形噪声方差的倍数。
    pub noise_gain: f32,
}

/// 对波形做匹配相关，在 `kτ` 处取一个符号。
#[must_use]
pub fn correlate(waveform: &[Complex32], cfg: &FtnConfig, max_lag: usize) -> Correlated {
    let mut symbols = Vec::with_capacity(waveform.len());
    let mut noise_gain = 0.0f32;
    for k in 0.. {
        let center = k as f32 * cfg.tau * cfg.sps as f32;
        if center - cfg.span * cfg.sps as f32 >= waveform.len() as f32 {
            break;
        }
        let start = ((center - cfg.span * cfg.sps as f32).max(0.0)) as usize;
        let end = ((center + cfg.span * cfg.sps as f32) as usize).min(waveform.len() - 1);
        let mut acc = Complex32::ZERO;
        let mut energy = 0.0f32;
        for n in start..=end {
            let t = n as f32 / cfg.sps as f32 - k as f32 * cfg.tau;
            let p = wave_core::pulse::rrc_windowed(t, cfg.beta, cfg.span);
            acc += waveform[n].scale(p);
            energy += p * p;
        }
        symbols.push(acc.scale(1.0 / cfg.sps as f32));
        if k == 0 {
            noise_gain = energy / (cfg.sps * cfg.sps) as f32;
        }
    }
    Correlated {
        symbols,
        taps: autocorrelation(cfg, max_lag),
        noise_gain,
    }
}

pub(crate) fn slice_qpsk(value: Complex32) -> Complex32 {
    Complex32::new(
        if value.re >= 0.0 { AMP } else { -AMP },
        if value.im >= 0.0 { AMP } else { -AMP },
    )
}

#[cfg(test)]
pub(crate) mod tests_support {
    use wave_core::{Complex32, Rng};

    use crate::AMP;

    /// 固定种子的 QPSK 符号序列，供各模块测试共用。
    pub(crate) fn symbols(count: usize, rng: &mut Rng) -> Vec<Complex32> {
        (0..count)
            .map(|_| {
                Complex32::new(
                    if rng.next_u64() & 1 == 0 { AMP } else { -AMP },
                    if rng.next_u64() & 1 == 0 { AMP } else { -AMP },
                )
            })
            .collect()
    }
}

/// 多级 ISI 消除：用上一轮判决重建干扰，再减掉重判，迭代 `rounds` 次。
///
/// 这是非线性判决反馈类检测器：第一轮靠原始判决，之后每轮用更干净的判决
/// 重建 ISI。它不需要求逆，数值上比线性 MMSE 稳。
#[must_use]
pub fn cancel_isi(y: &[Complex32], taps: &[f32]) -> Vec<Complex32> {
    let h0 = taps[0];
    let lag = taps.len() - 1;
    let mut decisions: Vec<Complex32> = y.iter().map(|&v| slice_qpsk(v.scale(1.0 / h0))).collect();

    for _ in 0..3 {
        let previous = decisions.clone();
        for k in 0..y.len() {
            let mut z = y[k].scale(1.0 / h0);
            for m in 1..=lag {
                let ratio = taps[m] / h0;
                if k + m < previous.len() {
                    z = z - previous[k + m].scale(ratio);
                }
                if k >= m {
                    z = z - previous[k - m].scale(ratio);
                }
            }
            decisions[k] = slice_qpsk(z);
        }
    }
    decisions
}


/// QPSK 比特错误数（每符号 2 bit：实部 / 虚部各 1）。
#[must_use]
pub fn bit_errors(tx: &[Complex32], rx: &[Complex32]) -> usize {
    let mut errors = 0;
    for (a, b) in tx.iter().zip(rx.iter()) {
        let tx_re = u8::from(a.re < 0.0);
        let rx_re = u8::from(b.re < 0.0);
        let tx_im = u8::from(a.im < 0.0);
        let rx_im = u8::from(b.im < 0.0);
        errors += usize::from(tx_re != rx_re) + usize::from(tx_im != rx_im);
    }
    errors
}

#[cfg(test)]
mod tests {
    use super::*;
    use wave_core::{Rng, add_awgn};

    fn symbols(count: usize, rng: &mut Rng) -> Vec<Complex32> {
        (0..count)
            .map(|_| {
                Complex32::new(
                    if rng.next_u64() & 1 == 0 { AMP } else { -AMP },
                    if rng.next_u64() & 1 == 0 { AMP } else { -AMP },
                )
            })
            .collect()
    }

    #[test]
    fn nyquist_has_no_isi() {
        let cfg = FtnConfig {
            tau: 1.0,
            ..FtnConfig::default()
        };
        let taps = autocorrelation(&cfg, 3);
        for (m, tap) in taps.iter().enumerate().skip(1) {
            let ratio = tap.abs() / taps[0];
            assert!(ratio < 1e-2, "τ=1 时第 {m} 个抽头仍有 {ratio} 的相对能量");
        }
    }

    #[test]
    fn ftn_has_isi() {
        let cfg = FtnConfig::default();
        let taps = autocorrelation(&cfg, 3);
        let ratio = taps[1].abs() / taps[0];
        assert!(ratio > 0.05, "τ=0.8 的相邻 ISI 只有 {ratio}，不像 FTN");
    }

    #[test]
    fn cancellation_recovers_qpsk() {
        let cfg = FtnConfig::default();
        let mut rng = Rng::new(21);
        let tx = symbols(400, &mut rng);
        let sigma = 0.05f32;
        let mut waveform = modulate(&tx, &cfg);
        add_awgn(&mut waveform, sigma, &mut rng);
        let correlated = correlate(&waveform, &cfg, 10);
        let rx = cancel_isi(&correlated.symbols, &correlated.taps);
        let n = tx.len().min(rx.len());
        let errors = bit_errors(&tx[..n], &rx[..n]);
        assert!(
            errors < n * 2 / 100,
            "均衡后仍有 {errors}/{} bit 错",
            n * 2
        );
    }

    #[test]
    fn autocorrelation_isi_grows_as_tau_falls() {
        let mut previous = 0.0f32;
        for tau in [1.0f32, 0.95, 0.9, 0.8, 0.7] {
            let cfg = FtnConfig {
                tau,
                ..FtnConfig::default()
            };
            let taps = autocorrelation(&cfg, 5);
            assert!(taps[0] > 0.0, "tau={tau}");
            let ratio = taps[1].abs() / taps[0];
            if tau < 1.0 {
                assert!(ratio > previous, "tau={tau} 的相邻 ISI 没有随压缩增大");
            } else {
                assert!(ratio < 1e-2, "tau=1 仍有 {ratio} 的相邻 ISI");
            }
            previous = ratio;
        }
    }

    #[test]
    fn tau_one_noise_free_cancellation_is_exact() {
        let cfg = FtnConfig {
            tau: 1.0,
            ..FtnConfig::default()
        };
        let mut rng = Rng::new(0x1111);
        let tx = symbols(400, &mut rng);
        let waveform = modulate(&tx, &cfg);
        let correlated = correlate(&waveform, &cfg, 10);
        let rx = cancel_isi(&correlated.symbols, &correlated.taps);
        let n = tx.len().min(rx.len());
        assert_eq!(bit_errors(&tx[..n], &rx[..n]), 0, "τ=1 无噪声应零误码");
    }

    #[test]
    fn cancellation_not_worse_than_raw_decisions() {
        for tau in [0.9f32, 0.8] {
            let cfg = FtnConfig {
                tau,
                ..FtnConfig::default()
            };
            let mut rng = Rng::new(0x2222);
            let tx = symbols(400, &mut rng);
            let mut waveform = modulate(&tx, &cfg);
            add_awgn(&mut waveform, 0.05, &mut rng);
            let correlated = correlate(&waveform, &cfg, 10);
            let raw = bit_errors(&tx, &correlated.symbols);
            let cancelled = bit_errors(&tx, &cancel_isi(&correlated.symbols, &correlated.taps));
            assert!(
                cancelled <= raw,
                "tau={tau}: 消除后 {cancelled} 比原始判决 {raw} 更差"
            );
        }
    }

    #[test]
    fn tau_0_7_error_floor_is_bounded() {
        // 已知负结果：τ=0.7 时三级判决消除会过消除，误差平台在 2–5%、
        // 单次可能比原始判决更差。这里只锁住“没有崩”和上限，不伪装成改进。
        let cfg = FtnConfig {
            tau: 0.7,
            ..FtnConfig::default()
        };
        let mut rng = Rng::new(0x2222);
        let tx = symbols(400, &mut rng);
        let mut waveform = modulate(&tx, &cfg);
        add_awgn(&mut waveform, 0.05, &mut rng);
        let correlated = correlate(&waveform, &cfg, 10);
        let raw = bit_errors(&tx, &correlated.symbols);
        let cancelled = bit_errors(&tx, &cancel_isi(&correlated.symbols, &correlated.taps));
        let total = tx.len() * 2;
        assert!(raw < total * 8 / 100, "τ=0.7 原始判决错误率 {raw}/{total}");
        assert!(
            cancelled < total * 8 / 100,
            "τ=0.7 消除后错误率 {cancelled}/{total}"
        );
    }

    #[test]
    fn correlate_length_covers_all_symbols() {
        for tau in [1.0f32, 0.9, 0.8, 0.7] {
            let cfg = FtnConfig {
                tau,
                ..FtnConfig::default()
            };
            let symbols = [
                Complex32::new(AMP, AMP),
                Complex32::new(-AMP, AMP),
                Complex32::new(AMP, -AMP),
                Complex32::new(-AMP, -AMP),
            ];
            let waveform = modulate(&symbols, &cfg);
            let correlated = correlate(&waveform, &cfg, 10);
            assert!(correlated.symbols.len() >= symbols.len(), "tau={tau}");
            assert_eq!(correlated.taps.len(), 11);
            assert!(correlated.noise_gain > 0.0);
        }
    }

    #[test]
    fn identity_taps_preserve_qpsk_decisions() {
        let mut rng = Rng::new(0x3333);
        let tx = symbols(64, &mut rng);
        let rx = cancel_isi(&tx, &[1.0]);
        assert_eq!(bit_errors(&tx, &rx), 0);
    }
}
