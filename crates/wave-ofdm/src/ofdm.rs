//! CP-OFDM：理想同步下的调制与解调。

use wave_core::{Complex32, fft};

/// 一个 CP-OFDM 配置。
#[derive(Clone, Debug)]
pub struct Ofdm {
    n: usize,
    cp: usize,
    bins: Vec<usize>,
}

impl Ofdm {
    /// `n` 点 FFT、`cp` 点循环前缀，默认使用除 DC 外的全部子载波。
    ///
    /// # Panics
    ///
    /// `n` 不是 2 的幂、或 `cp >= n` 时 panic。
    #[must_use]
    pub fn new(n: usize, cp: usize) -> Self {
        assert!(n.is_power_of_two(), "FFT 长度必须是 2 的幂");
        assert!(cp < n, "CP 必须短于 FFT");
        Self {
            n,
            cp,
            bins: (1..n).collect(),
        }
    }

    /// 指定数据子载波。
    ///
    /// # Panics
    ///
    /// 任一 bin 越界时 panic。
    #[must_use]
    pub fn with_bins(n: usize, cp: usize, bins: Vec<usize>) -> Self {
        assert!(n.is_power_of_two(), "FFT 长度必须是 2 的幂");
        assert!(cp < n, "CP 必须短于 FFT");
        assert!(bins.iter().all(|&b| b < n), "子载波越界");
        Self { n, cp, bins }
    }

    /// FFT 点数。
    #[must_use]
    pub fn n(&self) -> usize {
        self.n
    }

    /// CP 长度。
    #[must_use]
    pub fn cp(&self) -> usize {
        self.cp
    }

    /// 数据子载波。
    #[must_use]
    pub fn bins(&self) -> &[usize] {
        &self.bins
    }

    /// 一个 OFDM 符号占用的时域样本数。
    #[must_use]
    pub fn symbol_len(&self) -> usize {
        self.n + self.cp
    }
}

/// 一条多径抽头。
#[derive(Clone, Copy, Debug)]
pub struct Tap {
    /// 延迟，单位是时域样本。
    pub delay: usize,
    /// 复增益。
    pub gain: Complex32,
}

impl Ofdm {
    /// 把时域符号过一遍抽头延迟线；输出长度不变，尾部截断。
    ///
    /// 只处理单个符号，要求所有 `delay <= cp`，否则 CP 不够长、结果有 ISI。
    ///
    /// # Panics
    ///
    /// 任一抽头延迟大于 CP 时 panic。
    #[must_use]
    pub fn pass_channel(&self, samples: &[Complex32], taps: &[Tap]) -> Vec<Complex32> {
        assert_eq!(samples.len(), self.symbol_len(), "时域样本数不对");
        assert!(
            taps.iter().all(|t| t.delay <= self.cp),
            "抽头延迟超过 CP，单符号模型不再成立"
        );
        let mut out = vec![Complex32::ZERO; samples.len()];
        for &tap in taps {
            for i in tap.delay..samples.len() {
                out[i] += samples[i - tap.delay] * tap.gain;
            }
        }
        out
    }

    /// 已知信道下每个数据子载波的频响。
    #[must_use]
    pub fn cfr(&self, taps: &[Tap]) -> Vec<Complex32> {
        self.bins
            .iter()
            .map(|&bin| {
                taps.iter()
                    .map(|t| {
                        let phase = -core::f32::consts::TAU * (bin * t.delay) as f32
                            / self.n as f32;
                        Complex32::new(phase.cos(), phase.sin()) * t.gain
                    })
                    .fold(Complex32::ZERO, |a, b| a + b)
            })
            .collect()
    }

    /// 解调后用已知频响做迫零均衡。
    ///
    /// # Panics
    ///
    /// `samples.len() != symbol_len()` 时 panic。
    #[must_use]
    pub fn demodulate_equalized(&self, samples: &[Complex32], taps: &[Tap]) -> Vec<Complex32> {
        let mut symbols = self.demodulate(samples);
        let h = self.cfr(taps);
        for (symbol, h) in symbols.iter_mut().zip(&h) {
            assert!(h.norm2() > 1e-12, "频响零点无法迫零");
            *symbol = (*symbol * h.conj()).scale(1.0 / h.norm2());
        }
        symbols
    }

    /// 把 `bins.len()` 个频域符号调成一个带 CP 的时域符号。
    ///
    /// # Panics
    ///
    /// `symbols.len() != bins.len()` 时 panic。
    #[must_use]
    pub fn modulate(&self, symbols: &[Complex32]) -> Vec<Complex32> {
        assert_eq!(symbols.len(), self.bins.len(), "符号数必须等于数据子载波数");
        let mut grid = vec![Complex32::ZERO; self.n];
        for (&bin, &sym) in self.bins.iter().zip(symbols) {
            grid[bin] = sym;
        }
        fft(&mut grid, true);
        // 归一化 IFFT 后每个子载波幅度是 s/n；乘 sqrt(n) 让时域平均功率约为 1。
        let scale = (self.n as f32).sqrt();
        for value in &mut grid {
            *value = value.scale(scale);
        }
        let mut out = Vec::with_capacity(self.symbol_len());
        out.extend_from_slice(&grid[self.n - self.cp..]);
        out.extend_from_slice(&grid);
        out
    }

    /// 解调一个带 CP 的时域符号，返回 `bins.len()` 个频域符号。
    ///
    /// # Panics
    ///
    /// `samples.len() != symbol_len()` 时 panic。
    #[must_use]
    pub fn demodulate(&self, samples: &[Complex32]) -> Vec<Complex32> {
        assert_eq!(samples.len(), self.symbol_len(), "时域样本数不对");
        let mut grid = samples[self.cp..].to_vec();
        fft(&mut grid, false);
        let scale = 1.0 / (self.n as f32).sqrt();
        for value in &mut grid {
            *value = value.scale(scale);
        }
        self.bins.iter().map(|&bin| grid[bin]).collect()
    }
}

#[cfg(test)]
mod tests {
    use wave_core::{Rng, add_awgn};

    use super::*;
    use crate::qam::{Modulation, demap_llr, map_bits};

    #[test]
    fn loopback_is_exact() {
        let ofdm = Ofdm::new(64, 16);
        let symbols: Vec<Complex32> = (0..ofdm.bins().len())
            .map(|i| Complex32::new((i as f32 * 0.1).sin(), (i as f32 * 0.2).cos()))
            .collect();
        let time = ofdm.modulate(&symbols);
        let back = ofdm.demodulate(&time);
        for (i, (a, b)) in symbols.iter().zip(&back).enumerate() {
            assert!((a.re - b.re).abs() < 1e-4, "第 {i} 个实部");
            assert!((a.im - b.im).abs() < 1e-4, "第 {i} 个虚部");
        }
    }

    #[test]
    fn cp_is_copy_of_tail() {
        let ofdm = Ofdm::new(32, 8);
        let symbols = vec![Complex32::new(1.0, 0.0); ofdm.bins().len()];
        let time = ofdm.modulate(&symbols);
        for k in 0..ofdm.cp() {
            assert_eq!(time[k], time[ofdm.n() + k]);
        }
    }

    #[test]
    fn multipath_equalization_recovers_constellation() {
        let ofdm = Ofdm::new(64, 16);
        let taps = [
            Tap {
                delay: 0,
                gain: Complex32::new(1.0, 0.0),
            },
            Tap {
                delay: 3,
                gain: Complex32::new(0.5, -0.2),
            },
        ];
        let bits: Vec<u8> = (0..2 * ofdm.bins().len())
            .map(|i| u8::from(i % 3 == 0))
            .collect();
        let symbols = map_bits(&bits, Modulation::Qpsk);
        let time = ofdm.modulate(&symbols);
        let received = ofdm.pass_channel(&time, &taps);
        let equalized = ofdm.demodulate_equalized(&received, &taps);
        for (i, (a, b)) in symbols.iter().zip(&equalized).enumerate() {
            assert!((a.re - b.re).abs() < 1e-3, "第 {i} 个实部");
            assert!((a.im - b.im).abs() < 1e-3, "第 {i} 个虚部");
        }
    }

    fn random_complex(rng: &mut Rng) -> Complex32 {
        Complex32::new(
            rng.gaussian_f32(),
            rng.gaussian_f32(),
        )
    }

    #[test]
    fn roundtrip_matrix_random_bins_cp() {
        let cases: Vec<(usize, usize, Vec<usize>)> = vec![
            (32, 0, (1..32).collect()),
            (32, 31, (1..32).collect()),
            (64, 8, vec![1, 3, 5, 7, 31, 63]),
            (128, 16, (1..128).filter(|b| b % 2 == 0).collect()),
            (256, 32, (1..256).filter(|b| b % 4 != 0).collect()),
        ];
        let mut rng = Rng::new(0x0f0f_2026);
        for (n, cp, bins) in cases {
            let ofdm = Ofdm::with_bins(n, cp, bins);
            assert_eq!(ofdm.symbol_len(), n + cp);
            for frame in 0..3 {
                let symbols: Vec<Complex32> = (0..ofdm.bins().len())
                    .map(|_| random_complex(&mut rng))
                    .collect();
                let time = ofdm.modulate(&symbols);
                let back = ofdm.demodulate(&time);
                assert_eq!(back.len(), symbols.len());
                for (i, (a, b)) in symbols.iter().zip(&back).enumerate() {
                    assert!(
                        (a.re - b.re).abs() < 5e-4 && (a.im - b.im).abs() < 5e-4,
                        "n={n} cp={cp} frame={frame} bin={i}: {a:?} vs {b:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn cp_copy_matrix() {
        let mut rng = Rng::new(0x2222_3333);
        for (n, cp) in [(16usize, 1usize), (32, 4), (32, 8), (64, 16), (128, 32)] {
            let ofdm = Ofdm::new(n, cp);
            let symbols: Vec<Complex32> = (0..ofdm.bins().len())
                .map(|_| random_complex(&mut rng))
                .collect();
            let time = ofdm.modulate(&symbols);
            for k in 0..cp {
                assert_eq!(time[k], time[n + k], "n={n} cp={cp} k={k}");
            }
        }
    }

    #[test]
    fn time_average_power_is_one() {
        let mut rng = Rng::new(0x4444_5555);
        for n in [32usize, 64, 128] {
            let ofdm = Ofdm::new(n, n / 4);
            let bits: Vec<u8> = (0..2 * ofdm.bins().len())
                .map(|_| u8::from(rng.next_u64() & 1 == 1))
                .collect();
            let symbols = map_bits(&bits, Modulation::Qpsk);
            let time = ofdm.modulate(&symbols);
            let avg = time.iter().map(|s| s.norm2()).sum::<f32>() / time.len() as f32;
            let expected = ofdm.bins().len() as f32 / n as f32;
            // CP 复制尾部会改变含 CP 的平均功率，只断言量级仍在 1 附近。
            assert!(
                (0.9..=1.05).contains(&avg),
                "n={n} 时域平均功率 {avg}，数据子载波占比 {expected}"
            );
        }
    }

    #[test]
    fn cfr_matches_direct_dft() {
        let ofdm = Ofdm::new(64, 16);
        let taps = [
            Tap {
                delay: 0,
                gain: Complex32::new(1.0, 0.0),
            },
            Tap {
                delay: 2,
                gain: Complex32::new(0.3, -0.1),
            },
            Tap {
                delay: 7,
                gain: Complex32::new(-0.2, 0.4),
            },
        ];
        let h = ofdm.cfr(&taps);
        for (i, &bin) in ofdm.bins().iter().enumerate() {
            let direct: Complex32 = taps
                .iter()
                .map(|t| {
                    let phase = -core::f32::consts::TAU * (bin * t.delay) as f32
                        / ofdm.n() as f32;
                    Complex32::new(phase.cos(), phase.sin()) * t.gain
                })
                .fold(Complex32::ZERO, |a, b| a + b);
            assert!(
                (h[i].re - direct.re).abs() < 1e-5 && (h[i].im - direct.im).abs() < 1e-5,
                "bin={bin}: {:?} vs {:?}",
                h[i],
                direct
            );
        }
    }

    #[test]
    fn random_multipath_equalization_matrix() {
        let mut rng = Rng::new(0x6666_7777);
        for frame in 0..6 {
            let ofdm = Ofdm::new(64, 16);
            let taps = [
                Tap {
                    delay: 0,
                    gain: Complex32::new(1.0, 0.0),
                },
                Tap {
                    delay: 1 + frame % 4,
                    gain: Complex32::new(0.1 + 0.03 * frame as f32, -0.05),
                },
                Tap {
                    delay: 5 + frame % 3,
                    gain: Complex32::new(-0.08, 0.02 + 0.01 * frame as f32),
                },
            ];
            let bits: Vec<u8> = (0..2 * ofdm.bins().len())
                .map(|_| u8::from(rng.next_u64() & 1 == 1))
                .collect();
            let symbols = map_bits(&bits, Modulation::Qpsk);
            let time = ofdm.modulate(&symbols);
            let received = ofdm.pass_channel(&time, &taps);
            let equalized = ofdm.demodulate_equalized(&received, &taps);
            for (i, (a, b)) in symbols.iter().zip(&equalized).enumerate() {
                assert!(
                    (a.re - b.re).abs() < 2e-3 && (a.im - b.im).abs() < 2e-3,
                    "frame={frame} bin={i}: {a:?} vs {b:?}"
                );
            }
        }
    }

    #[test]
    #[should_panic(expected = "子载波越界")]
    fn with_bins_rejects_out_of_range() {
        let _ = Ofdm::with_bins(64, 16, vec![1, 2, 64]);
    }

    #[test]
    #[should_panic(expected = "符号数必须等于数据子载波数")]
    fn modulate_rejects_wrong_symbol_count() {
        let ofdm = Ofdm::new(32, 8);
        let _ = ofdm.modulate(&[Complex32::new(0.0, 0.0)]);
    }

    #[test]
    fn qpsk_awgn_ber_matches_theory() {
        let ofdm = Ofdm::new(64, 16);
        let m = Modulation::Qpsk;
        let ebn0 = 10f64.powf(6.0 / 10.0);
        // 每维噪声方差；复噪声总方差 2σ²，符号能量 1。
        let sigma2_total = (1.0 / (2.0 * ebn0)) as f32;
        let sigma = (sigma2_total / 2.0).sqrt();
        let mut rng = Rng::new(0x5eed_1234);
        let mut state = 0x9e37_79b9u32;
        let frames = 200usize;
        let mut errors = 0usize;
        let mut bits_total = 0usize;
        for _ in 0..frames {
            let bits: Vec<u8> = (0..m.bits_per_symbol() * ofdm.bins().len())
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 17;
                    state ^= state << 5;
                    u8::from((state >> 31) & 1 == 1)
                })
                .collect();
            let symbols = map_bits(&bits, m);
            let mut time = ofdm.modulate(&symbols);
            add_awgn(&mut time, sigma, &mut rng);
            let back = ofdm.demodulate(&time);
            let llr = demap_llr(&back, sigma2_total, m);
            errors += bits
                .iter()
                .zip(&llr)
                .filter(|&(b, l)| (*b == 0) != (*l >= 0.0))
                .count();
            bits_total += bits.len();
        }
        let ber = errors as f64 / bits_total as f64;
        let theory = 0.5 * erfc(ebn0.sqrt());
        assert!(
            (ber - theory).abs() < 0.001,
            "OFDM QPSK BER {ber:.4e}，理论 {theory:.4e}"
        );
    }

    fn erfc(x: f64) -> f64 {
        let z = x.abs();
        let t = 1.0 / (1.0 + 0.5 * z);
        let poly = 1.000_023_68
            + t * (0.374_091_96
                + t * (0.096_784_18
                    + t * (-0.186_288_06
                        + t * (0.278_868_07
                            + t * (-1.135_203_98
                                + t * (1.488_515_87
                                    + t * (-0.822_152_23 + t * 0.170_872_77)))))));
        let ans = t * (-z * z - 1.265_512_23 + t * poly).exp();
        if x >= 0.0 { ans } else { 2.0 - ans }
    }
}
