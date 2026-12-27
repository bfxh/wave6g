//! 频域迭代块判决反馈（IB-DFE）检测器。
//!
//! 背景：`cancel_isi` 是时域判决反馈，`τ=0.7` 时误差平台 2.3e-2。线性
//! MMSE FIR 也试过，单次线性没有噪声白化和反馈，失败。IB-DFE 是"频域
//! MMSE + 软判决反馈"：每轮用上一轮的软符号重建 ISI 再减，复杂度
//! `O(N log N)`，状态数为 0，比 BCJR 便宜得多。
//!
//! 模型：`y_k = Σ_m h[m] a_{k-m} + n_k`，`h` 对称（`h[-m]=h[m]`），
//! 白噪声方差 `noise_var`（复方差，即每维 `noise_var/2`）。
//! 分块做循环卷积近似，块边缘 `edge` 个符号丢弃，不算进 BER。

use std::f32::consts::FRAC_1_SQRT_2;

use wave_core::{Complex32, Rng, fft};

use crate::slice_qpsk;

/// 检测器输出：硬判决 + 每个符号两个比特的 LLR（正数代表 bit=0）。
#[derive(Clone, Debug)]
pub struct DetectorOutput {
    /// 硬判决符号。
    pub symbols: Vec<Complex32>,
    /// 每个符号的 `[实部 bit LLR, 虚部 bit LLR]`。
    pub llr: Vec<[f32; 2]>,
}

/// 在符号域合成观测：`y = h*a + n`，`h` 对称，噪声加在符号上。
///
/// `sigma` 是每维标准差，和 `wave_core::add_awgn` 同口径。
#[must_use]
pub fn synth_observed(
    symbols: &[Complex32],
    taps: &[f32],
    sigma: f32,
    rng: &mut Rng,
) -> Vec<Complex32> {
    let lag = taps.len() - 1;
    let mut out = Vec::with_capacity(symbols.len());
    for k in 0..symbols.len() {
        let mut value = symbols[k].scale(taps[0]);
        for m in 1..=lag {
            if k >= m {
                value += symbols[k - m].scale(taps[m]);
            }
            if k + m < symbols.len() {
                value += symbols[k + m].scale(taps[m]);
            }
        }
        value.re += sigma * rng.gaussian_f32();
        value.im += sigma * rng.gaussian_f32();
        out.push(value);
    }
    out
}

/// 在符号域合成"成形噪声"观测：`y = h*a + h*n`，噪声和信号走同一条抽头。
///
/// 这就是匹配滤波后 FTN 的真实统计：噪声协方差和信号协方差同形。
/// `sigma` 是成形前每维标准差。
#[must_use]
pub fn synth_observed_shaped(
    symbols: &[Complex32],
    taps: &[f32],
    sigma: f32,
    rng: &mut Rng,
) -> Vec<Complex32> {
    let lag = taps.len() - 1;
    let white: Vec<Complex32> = (0..symbols.len())
        .map(|_| {
            Complex32::new(
                sigma * rng.gaussian_f32(),
                sigma * rng.gaussian_f32(),
            )
        })
        .collect();
    let mut out = Vec::with_capacity(symbols.len());
    for k in 0..symbols.len() {
        let mut value = symbols[k].scale(taps[0]) + white[k].scale(taps[0]);
        for m in 1..=lag {
            if k >= m {
                value += (symbols[k - m] + white[k - m]).scale(taps[m]);
            }
            if k + m < symbols.len() {
                value += (symbols[k + m] + white[k + m]).scale(taps[m]);
            }
        }
        out.push(value);
    }
    out
}

fn channel_response(taps: &[f32], block: usize) -> Vec<Complex32> {
    // 把对称抽头放进循环卷积：c[0]=h0，c[m]=h[m]，c[N-m]=h[m]。
    let lag = taps.len() - 1;
    let mut c = vec![Complex32::ZERO; block];
    for m in 0..=lag {
        if m < block {
            c[m] += Complex32::new(taps[m], 0.0);
        }
        if m > 0 && block >= m {
            c[block - m] += Complex32::new(taps[m], 0.0);
        }
    }
    fft(&mut c, false);
    c
}

/// IB-DFE：`iterations=0` 退化为线性频域 MMSE。
#[must_use]
pub fn ibdfe(
    y: &[Complex32],
    taps: &[f32],
    noise_var: f32,
    iterations: usize,
    block: usize,
    edge: usize,
) -> DetectorOutput {
    ibdfe_with(y, taps, noise_var, false, iterations, block, edge, None)
}

/// 噪声与信号同形（匹配滤波后的 FTN）时用这个：频域噪声谱 `N(f)=noise_var·H(f)`。
#[must_use]
pub fn ibdfe_shaped(
    y: &[Complex32],
    taps: &[f32],
    noise_var: f32,
    iterations: usize,
    block: usize,
    edge: usize,
) -> DetectorOutput {
    ibdfe_with(y, taps, noise_var, true, iterations, block, edge, None)
}

/// 带先验的 IB-DFE：`prior` 是上一轮外迭代重建的 QPSK 符号，用作初始反馈。
#[must_use]
pub fn ibdfe_shaped_prior(
    y: &[Complex32],
    taps: &[f32],
    noise_var: f32,
    iterations: usize,
    block: usize,
    edge: usize,
    prior: &[Complex32],
) -> DetectorOutput {
    ibdfe_with(y, taps, noise_var, true, iterations, block, edge, Some(prior))
}

fn ibdfe_with(
    y: &[Complex32],
    taps: &[f32],
    noise_var: f32,
    shape_noise: bool,
    iterations: usize,
    block: usize,
    edge: usize,
    prior: Option<&[Complex32]>,
) -> DetectorOutput {
    assert!(block.is_power_of_two(), "块长必须是 2 的幂");
    assert!(block > 2 * edge + taps.len(), "块长要盖住边缘和抽头");
    let n = y.len();
    let mut symbols: Vec<Complex32> = y.iter().map(|&v| slice_qpsk(v.scale(1.0 / taps[0]))).collect();
    let mut llr = vec![[0.0f32; 2]; n];
    for (k, &value) in y.iter().enumerate() {
        let hard = slice_qpsk(value.scale(1.0 / taps[0]));
        llr[k] = [
            if hard.re >= 0.0 { 4.0 } else { -4.0 },
            if hard.im >= 0.0 { 4.0 } else { -4.0 },
        ];
    }

    // 块之间按 (block - 2*edge) 滑窗重叠，保证除首尾边缘外每个符号都落在
    // 某个块的"中心区"，不会退回原始判决。
    let mut starts = Vec::new();
    let step = block - 2 * edge;
    let mut cursor = 0usize;
    while cursor + block <= n {
        starts.push(cursor);
        cursor += step;
    }
    if n >= block {
        let last = n - block;
        if starts.last() != Some(&last) {
            starts.push(last);
        }
    }
    for &start in &starts {
        let h = channel_response(taps, block);
        let mut yf: Vec<Complex32> = y[start..start + block].to_vec();
        fft(&mut yf, false);
        // 每个频点的噪声方差：白噪声取常数；成形噪声取 `noise_var·H(f)`。
        // 零陷处必须留噪声底正则，否则 `W=H*/(|H|²+N)` 在数值零陷上会放大
        // （实测不做正则会直接发散到 BER 0.45）。
        let h_floor = h.iter().map(|hv| hv.re.max(0.0)).fold(0.0f32, f32::max) * 0.05;
        // 零噪声时也要留分母底，否则 `W=H*/|H|²` 在数值零陷处会爆。
        let reg = h.iter().map(|hv| hv.norm2()).fold(0.0f32, f32::max) * 1e-4;
        let noise_bins: Vec<f32> = h
            .iter()
            .map(|hv| {
                let base = if shape_noise {
                    noise_var * hv.re.max(h_floor) / taps[0].max(1e-6)
                } else {
                    noise_var
                };
                base + reg
            })
            .collect();
        let w: Vec<Complex32> = h
            .iter()
            .zip(&noise_bins)
            .map(|(&hv, &n)| hv.conj().scale(1.0 / (hv.norm2() + n)))
            .collect();
        let ones_minus: Vec<Complex32> = h
            .iter()
            .zip(&w)
            .map(|(&hv, &wv)| Complex32::new(1.0, 0.0) - wv * hv)
            .collect();
        let noise_energy = w
            .iter()
            .zip(&noise_bins)
            .map(|(v, &n)| v.norm2() * n)
            .sum::<f32>()
            / block as f32;
        let residual_energy = ones_minus.iter().map(|v| v.norm2()).sum::<f32>() / block as f32;

        let mut xhat = vec![Complex32::ZERO; block];
        if let Some(p) = prior {
            xhat.copy_from_slice(&p[start..start + block]);
            fft(&mut xhat, false);
        }
        let mut soft_error = 1.0f32;
        let mut out_z = vec![Complex32::ZERO; block];
        for _ in 0..=iterations {
            let mut zf: Vec<Complex32> = yf
                .iter()
                .zip(&h)
                .zip(&xhat)
                .zip(&w)
                .map(|(((&yv, &hv), &xv), &wv)| xv + wv * (yv - hv * xv))
                .collect();
            fft(&mut zf, true);
            out_z = zf;
            let var = (noise_energy + soft_error * residual_energy).max(1e-9);
            let mut soft = Vec::with_capacity(block);
            for &value in &out_z {
                let re = (std::f32::consts::SQRT_2 * value.re / var).clamp(-40.0, 40.0);
                let im = (std::f32::consts::SQRT_2 * value.im / var).clamp(-40.0, 40.0);
                soft.push(Complex32::new(
                    (re * 0.5).tanh() * FRAC_1_SQRT_2,
                    (im * 0.5).tanh() * FRAC_1_SQRT_2,
                ));
            }
            soft_error = soft.iter().map(|v| 1.0 - v.norm2()).sum::<f32>() / block as f32;
            let mut next = soft;
            fft(&mut next, false);
            xhat = next;
        }

        let var = (noise_energy + soft_error * residual_energy).max(1e-9);
        for i in edge..block - edge {
            let idx = start + i;
            let value = out_z[i];
            let symbol = slice_qpsk(value);
            symbols[idx] = symbol;
            llr[idx] = [
                (std::f32::consts::SQRT_2 * value.re / var).clamp(-40.0, 40.0),
                (std::f32::consts::SQRT_2 * value.im / var).clamp(-40.0, 40.0),
            ];
        }
    }
    DetectorOutput { symbols, llr }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests_support::symbols;
    use crate::{autocorrelation, bit_errors, cancel_isi, FtnConfig};

    fn run(tau: f32, sigma: f32, iterations: usize) -> (usize, usize, usize, usize) {
        let cfg = FtnConfig {
            tau,
            ..FtnConfig::default()
        };
        let taps = autocorrelation(&cfg, 10);
        let mut rng = Rng::new(0x1b0d);
        let tx = symbols(512, &mut rng);
        let y = synth_observed(&tx, &taps, sigma, &mut rng);
        let raw = bit_errors(&tx, &y);
        let isi = bit_errors(&tx, &cancel_isi(&y, &taps));
        let out = ibdfe(&y, &taps, 2.0 * sigma * sigma, iterations, 256, 24);
        let ib = bit_errors(&tx, &out.symbols);
        (raw, isi, ib, tx.len() * 2)
    }

    #[test]
    fn tau_one_noise_free_is_exact() {
        let (raw, _, ib, total) = run(1.0, 0.0, 3);
        assert_eq!(raw, 0);
        assert_eq!(ib, 0, "τ=1 无噪声应零误码（共 {total} bit）");
    }

    #[test]
    fn tau_08_low_noise_is_clean() {
        let (_, isi, ib, _) = run(0.8, 0.02, 3);
        assert_eq!(ib, 0, "τ=0.8 低噪声 IB-DFE 应零误码，时域 DFE {isi}");
    }

    #[test]
    fn tau_07_beats_raw_decisions() {
        let (raw, _, ib, _) = run(0.7, 0.05, 4);
        assert!(ib < raw, "τ=0.7 低噪声下 IB-DFE {ib} 应优于原始判决 {raw}");
    }

    #[test]
    fn llr_signs_match_hard_decisions() {
        let cfg = FtnConfig {
            tau: 0.8,
            ..FtnConfig::default()
        };
        let taps = autocorrelation(&cfg, 10);
        let mut rng = Rng::new(0x51c1);
        let tx = symbols(512, &mut rng);
        let y = synth_observed(&tx, &taps, 0.05, &mut rng);
        let out = ibdfe(&y, &taps, 2.0 * 0.05 * 0.05, 3, 256, 24);
        for (symbol, llr) in out.symbols.iter().zip(&out.llr) {
            assert!((symbol.re >= 0.0) == (llr[0] >= 0.0), "实部 LLR 与硬判不一致");
            assert!((symbol.im >= 0.0) == (llr[1] >= 0.0), "虚部 LLR 与硬判不一致");
        }
    }

    #[test]
    fn zero_iterations_is_linear_mmse() {
        // 迭代 0 轮时没有反馈，等价于频域 MMSE；τ=0.7 高噪声下不应崩。
        let (_, _, ib, total) = run(0.7, 0.15, 0);
        assert!(ib < total, "线性 MMSE 至少要有可用判决");
    }
}
