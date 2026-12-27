//! Comb 导频、LS 信道估计与 MMSE 均衡。
//!
//! 只有**时不变**信道：同一帧内多个 OFDM 符号共用一组频域导频，接收端跨符号
//! 平均抑制噪声。没有时变追踪、没有导频 boosting、没有同步/CFO。

use wave_core::Complex32;

use crate::ofdm::Ofdm;

/// 一个 comb 导频帧。
///
/// 导频位于 `1, 1+spacing, ...` 以及最后一个子载波 `n-1`；DC 不用。
#[derive(Clone, Debug)]
pub struct CombPilots {
    ofdm: Ofdm,
    pilot_bins: Vec<usize>,
    data_bins: Vec<usize>,
    pilot: Complex32,
    symbols: usize,
}

/// 一个帧的信道估计结果。
#[derive(Clone, Debug)]
pub struct ChannelEstimate {
    /// 每个数据子载波的频响，顺序与 [`CombPilots::data_bins`] 一致。
    pub h: Vec<Complex32>,
    /// 复噪声总方差估计；符号数只有 1 时为 0（退化为 ZF）。
    pub noise_var: f32,
}

impl CombPilots {
    /// 导频符号固定为 `1+0j`，每帧 `symbols_per_frame` 个 OFDM 符号。
    ///
    /// # Panics
    ///
    /// `n` 不是 2 的幂、`cp >= n`、`spacing == 0` 或没有数据子载波时 panic。
    #[must_use]
    pub fn new(n: usize, cp: usize, spacing: usize, symbols_per_frame: usize) -> Self {
        Self::with_pilot(
            n,
            cp,
            spacing,
            symbols_per_frame,
            Complex32::new(1.0, 0.0),
        )
    }

    /// 指定非零导频符号。
    ///
    /// # Panics
    ///
    /// 参数非法或 `pilot` 为零时 panic。
    #[must_use]
    pub fn with_pilot(
        n: usize,
        cp: usize,
        spacing: usize,
        symbols_per_frame: usize,
        pilot: Complex32,
    ) -> Self {
        assert!(spacing > 0, "导频间隔必须为正");
        assert!(symbols_per_frame > 0, "每帧至少一个符号");
        assert!(pilot.norm2() > 1e-12, "导频不能为零");
        let ofdm = Ofdm::new(n, cp);
        let pilot_bins: Vec<usize> = (1..n).step_by(spacing).collect();
        assert!(pilot_bins.len() >= 2, "至少需要两个导频才能插值");
        let pilot_set = |bin: usize| pilot_bins.binary_search(&bin).is_ok();
        let data_bins: Vec<usize> = (2..n).filter(|&b| !pilot_set(b)).collect();
        assert!(!data_bins.is_empty(), "导频占满了所有子载波");
        Self {
            ofdm,
            pilot_bins,
            data_bins,
            pilot,
            symbols: symbols_per_frame,
        }
    }

    /// 底层 OFDM 配置。
    #[must_use]
    pub fn ofdm(&self) -> &Ofdm {
        &self.ofdm
    }

    /// 导频子载波。
    #[must_use]
    pub fn pilot_bins(&self) -> &[usize] {
        &self.pilot_bins
    }

    /// 数据子载波。
    #[must_use]
    pub fn data_bins(&self) -> &[usize] {
        &self.data_bins
    }

    /// 每帧符号数。
    #[must_use]
    pub fn symbols_per_frame(&self) -> usize {
        self.symbols
    }

    /// 每帧数据符号总数。
    #[must_use]
    pub fn data_symbols(&self) -> usize {
        self.data_bins.len() * self.symbols
    }

    /// 调制一帧：`data` 按“符号优先、子载波其次”填充。
    ///
    /// 返回每个 OFDM 符号的时域样本。
    ///
    /// # Panics
    ///
    /// `data.len() != data_symbols()` 时 panic。
    #[must_use]
    pub fn modulate(&self, data: &[Complex32]) -> Vec<Vec<Complex32>> {
        assert_eq!(data.len(), self.data_symbols(), "数据符号数不对");
        let mut out = Vec::with_capacity(self.symbols);
        let mut cursor = 0;
        for _ in 0..self.symbols {
            let mut grid = vec![self.pilot; self.ofdm.n() - 1];
            for &bin in &self.data_bins {
                grid[bin - 1] = data[cursor];
                cursor += 1;
            }
            out.push(self.ofdm.modulate(&grid));
        }
        out
    }

    /// 对每个接收符号做 FFT，返回 `n-1` 个频域值（子载波 1..n）。
    ///
    /// # Panics
    ///
    /// 符号数或样本数不对时 panic。
    #[must_use]
    pub fn demodulate(&self, received: &[Vec<Complex32>]) -> Vec<Vec<Complex32>> {
        assert_eq!(received.len(), self.symbols, "符号数不对");
        received
            .iter()
            .map(|samples| self.ofdm.demodulate(samples))
            .collect()
    }

    /// 从接收频域网格做 LS 估计，跨符号平均后线性插值到数据子载波。
    ///
    /// # Panics
    ///
    /// 网格符号数或每符号长度不对时 panic。
    #[must_use]
    pub fn estimate(&self, grids: &[Vec<Complex32>]) -> ChannelEstimate {
        assert_eq!(grids.len(), self.symbols, "符号数不对");
        let n = self.ofdm.n();
        assert!(
            grids.iter().all(|g| g.len() == n - 1),
            "频域网格长度必须是 n-1"
        );
        // 跨符号平均，降低导频上的噪声。
        let mut mean = vec![Complex32::ZERO; self.pilot_bins.len()];
        for grid in grids {
            for (i, &bin) in self.pilot_bins.iter().enumerate() {
                mean[i] += grid[bin - 1];
            }
        }
        let inv_pilot = self.pilot.conj().scale(1.0 / self.pilot.norm2());
        for value in &mut mean {
            *value = *value * inv_pilot;
        }
        let inv_symbols = 1.0 / self.symbols as f32;
        for value in &mut mean {
            *value = value.scale(inv_symbols);
        }

        // 残差估计复噪声总方差；单符号时无法从时间维估计，取 0。
        let noise_var = if self.symbols > 1 {
            let mut residual = 0.0f64;
            for grid in grids {
                for (i, &bin) in self.pilot_bins.iter().enumerate() {
                    // mean 是归一化后的信道估计；导频观测应为 mean * pilot。
                    let d = grid[bin - 1] - mean[i] * self.pilot;
                    residual += f64::from(d.norm2());
                }
            }
            (residual / ((self.symbols - 1) * self.pilot_bins.len()) as f64) as f32
        } else {
            0.0
        };

        let h = self
            .data_bins
            .iter()
            .map(|&bin| self.synthesize(&mean, bin))
            .collect();
        ChannelEstimate { h, noise_var }
    }

    /// 由均匀 comb 的 LS 观测做 DFT 插值。
    ///
    /// 采样间隔是 `spacing` 个子载波，能无混叠分辨的时延上限是
    /// `n/spacing` 个样本；本实现按此上限以内的时延模型重建频响，
    /// 不是简单的两点线性插值。
    fn synthesize(&self, pilot_h: &[Complex32], target: usize) -> Complex32 {
        let n = self.ofdm.n();
        let p = pilot_h.len();
        let first = self.pilot_bins[0];
        let spacing = self.pilot_bins[1] - first;
        let mut q = vec![Complex32::ZERO; p];
        for (l, value) in q.iter_mut().enumerate() {
            let mut acc = Complex32::ZERO;
            for (i, &h) in pilot_h.iter().enumerate() {
                let phase = core::f32::consts::TAU * (i * spacing * l) as f32 / n as f32;
                acc += h * Complex32::new(phase.cos(), phase.sin());
            }
            *value = acc.scale(1.0 / p as f32);
        }
        let d = target - first;
        q.iter()
            .enumerate()
            .map(|(l, &value)| {
                let phase = -core::f32::consts::TAU * (d * l) as f32 / n as f32;
                value * Complex32::new(phase.cos(), phase.sin())
            })
            .fold(Complex32::ZERO, |a, b| a + b)
    }

    /// 已知信道下的对照估计：在数据子载波上取真实频响，噪声方差由调用方给。
    #[must_use]
    pub fn genie_estimate(&self, taps: &[crate::ofdm::Tap], noise_var: f32) -> ChannelEstimate {
        let cfr = self.ofdm.cfr(taps);
        ChannelEstimate {
            h: self.data_bins.iter().map(|&b| cfr[b - 1]).collect(),
            noise_var,
        }
    }

    /// MMSE 均衡，`noise_var == 0` 时退化为迫零。
    ///
    /// 返回长度 `data_symbols()` 的数据符号，顺序同 [`Self::modulate`]。
    #[must_use]
    pub fn equalize(
        &self,
        grids: &[Vec<Complex32>],
        estimate: &ChannelEstimate,
    ) -> Vec<Complex32> {
        assert_eq!(grids.len(), self.symbols, "符号数不对");
        assert_eq!(estimate.h.len(), self.data_bins.len(), "频响长度不对");
        let mut out = Vec::with_capacity(self.data_symbols());
        for grid in grids {
            for (i, &bin) in self.data_bins.iter().enumerate() {
                let y = grid[bin - 1];
                let h = estimate.h[i];
                let denom = h.norm2() + estimate.noise_var;
                assert!(denom > 1e-12, "频响零点且无噪声估计，无法均衡");
                out.push(y * h.conj().scale(1.0 / denom));
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use wave_core::{add_awgn, Rng};

    use super::*;
    use crate::ofdm::Tap;

    fn bits(count: usize, rng: &mut Rng) -> Vec<u8> {
        (0..count)
            .map(|_| u8::from(rng.next_u64() & 1 == 1))
            .collect()
    }

    fn qpsk(bits: &[u8]) -> Vec<Complex32> {
        bits.as_chunks::<2>().0.iter()
            .map(|b| {
                let re = if b[0] == 0 { 1.0 } else { -1.0 };
                let im = if b[1] == 0 { 1.0 } else { -1.0 };
                Complex32::new(re, im).scale(std::f32::consts::FRAC_1_SQRT_2)
            })
            .collect()
    }

    fn hard_bits(symbols: &[Complex32]) -> Vec<u8> {
        let mut out = Vec::with_capacity(symbols.len() * 2);
        for s in symbols {
            out.push(u8::from(s.re < 0.0));
            out.push(u8::from(s.im < 0.0));
        }
        out
    }

    fn ber(a: &[u8], b: &[u8]) -> f64 {
        a.iter().zip(b).filter(|(x, y)| x != y).count() as f64 / a.len() as f64
    }

    #[test]
    fn pilot_layout_is_disjoint() {
        let frame = CombPilots::new(64, 16, 4, 4);
        assert_eq!(frame.pilot_bins()[0], 1);
        assert_eq!(*frame.pilot_bins().last().unwrap(), 61);
        assert!(frame.data_bins().iter().all(|b| !frame
            .pilot_bins()
            .contains(b)));
        assert_eq!(
            frame.pilot_bins().len() + frame.data_bins().len(),
            63,
            "DC 之外每个子载波必须有一个角色"
        );
        assert_eq!(frame.data_symbols(), frame.data_bins().len() * 4);
    }

    #[test]
    fn pilot_layout_matrix() {
        for spacing in [2usize, 3, 4, 5, 8, 16, 32] {
            for symbols in [1usize, 2, 5] {
                let frame = CombPilots::new(64, 16, spacing, symbols);
                let pilots = frame.pilot_bins();
                let data = frame.data_bins();
                assert!(pilots.len() >= 2, "spacing={spacing}");
                assert_eq!(pilots[0], 1);
                assert!(
                    pilots.windows(2).all(|w| w[1] - w[0] == spacing),
                    "spacing={spacing} 导频不等间隔"
                );
                assert!(pilots.iter().all(|&b| b > 0 && b < 64));
                assert!(data.iter().all(|&b| (2..64).contains(&b)));
                assert!(data.iter().all(|b| !pilots.contains(b)));
                assert_eq!(pilots.len() + data.len() + 1, 64, "DC/导频/数据覆盖");
                assert_eq!(frame.data_symbols(), data.len() * symbols);
            }
        }
    }

    #[test]
    fn scaled_pilot_loopback_is_normalized() {
        for pilot in [
            Complex32::new(2.0, 0.0),
            Complex32::new(0.0, -3.0),
            Complex32::new(1.0, 1.0),
        ] {
            let frame = CombPilots::with_pilot(64, 16, 4, 4, pilot);
            let mut rng = Rng::new(0x7777_8888);
            let payload = qpsk(&bits(frame.data_symbols() * 2, &mut rng));
            let tx = frame.modulate(&payload);
            let grids = frame.demodulate(&tx);
            let estimate = frame.estimate(&grids);
            assert!(estimate.noise_var < 1e-4, "pilot={pilot:?} noise={}", estimate.noise_var);
            for h in &estimate.h {
                assert!((h.re - 1.0).abs() < 1e-3 && h.im.abs() < 1e-3, "pilot={pilot:?}");
            }
        }
    }

    #[test]
    fn random_multipath_estimate_matrix() {
        let mut rng = Rng::new(0x9999_aaaa);
        for (spacing, symbols) in [(2usize, 4usize), (4, 8), (8, 4)] {
            let frame = CombPilots::new(64, 16, spacing, symbols);
            let taps = [
                Tap {
                    delay: 0,
                    gain: Complex32::new(1.0, 0.0),
                },
                Tap {
                    delay: 1 + spacing % 3,
                    gain: Complex32::new(0.2, -0.15),
                },
                Tap {
                    delay: 5 + spacing % 4,
                    gain: Complex32::new(-0.12, 0.08),
                },
            ];
            let payload = qpsk(&bits(frame.data_symbols() * 2, &mut rng));
            let tx = frame.modulate(&payload);
            let rx: Vec<_> = tx
                .iter()
                .map(|symbol| frame.ofdm().pass_channel(symbol, &taps))
                .collect();
            let estimate = frame.estimate(&frame.demodulate(&rx));
            let truth = frame.genie_estimate(&taps, 0.0);
            for (i, (a, b)) in estimate.h.iter().zip(&truth.h).enumerate() {
                assert!(
                    (a.re - b.re).abs() < 1e-2 && (a.im - b.im).abs() < 1e-2,
                    "spacing={spacing} symbols={symbols} bin={i}: {a:?} vs {b:?}"
                );
            }
        }
    }

    #[test]
    #[should_panic(expected = "至少需要两个导频才能插值")]
    fn pilot_spacing_too_large_panics() {
        let _ = CombPilots::new(64, 16, 64, 4);
    }

    #[test]
    fn loopback_estimate_is_flat() {
        let frame = CombPilots::new(64, 16, 4, 4);
        let mut rng = Rng::new(0x1234_5678);
        let payload = qpsk(&bits(frame.data_symbols() * 2, &mut rng));
        let tx = frame.modulate(&payload);
        let grids = frame.demodulate(&tx);
        let estimate = frame.estimate(&grids);
        assert!(estimate.noise_var < 1e-6);
        for h in &estimate.h {
            assert!((h.re - 1.0).abs() < 1e-4 && h.im.abs() < 1e-4);
        }
        let out = frame.equalize(&grids, &estimate);
        for (a, b) in payload.iter().zip(&out) {
            assert!((a.re - b.re).abs() < 1e-3, "实部");
            assert!((a.im - b.im).abs() < 1e-3, "虚部");
        }
    }

    #[test]
    fn estimate_tracks_multipath() {
        let frame = CombPilots::new(64, 16, 4, 8);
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
        let mut rng = Rng::new(0xabcd_ef01);
        let payload = qpsk(&bits(frame.data_symbols() * 2, &mut rng));
        let tx = frame.modulate(&payload);
        let rx: Vec<_> = tx
            .iter()
            .map(|symbol| frame.ofdm().pass_channel(symbol, &taps))
            .collect();
        let grids = frame.demodulate(&rx);
        let estimate = frame.estimate(&grids);
        let truth = frame.genie_estimate(&taps, 0.0);
        for (i, (a, b)) in estimate.h.iter().zip(&truth.h).enumerate() {
            assert!((a.re - b.re).abs() < 5e-3, "第 {i} 个频响实部");
            assert!((a.im - b.im).abs() < 5e-3, "第 {i} 个频响虚部");
        }
    }

    #[test]
    fn noise_estimate_matches_injected_variance() {
        let frame = CombPilots::new(64, 16, 4, 16);
        let mut rng = Rng::new(0x0bad_f00d);
        let payload = qpsk(&bits(frame.data_symbols() * 2, &mut rng));
        let tx = frame.modulate(&payload);
        let sigma = 0.1f32;
        let rx: Vec<_> = tx
            .iter()
            .map(|symbol| {
                let mut s = symbol.clone();
                add_awgn(&mut s, sigma, &mut rng);
                s
            })
            .collect();
        let estimate = frame.estimate(&frame.demodulate(&rx));
        let expected = 2.0 * sigma * sigma;
        assert!(
            (estimate.noise_var - expected).abs() < 0.1 * expected,
            "估计 {:.4}，期望 {:.4}",
            estimate.noise_var,
            expected
        );
    }

    #[test]
    fn mmse_beats_no_equalization_on_multipath() {
        let frame = CombPilots::new(64, 16, 4, 4);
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
        let ebn0 = 10f64.powf(10.0 / 10.0);
        let sigma = (1.0 / (4.0 * ebn0)).sqrt() as f32;
        let mut rng = Rng::new(0x3141_5926);
        let frames = 300usize;
        let mut err_est = 0usize;
        let mut err_raw = 0usize;
        let mut total = 0usize;
        for _ in 0..frames {
            let payload_bits = bits(frame.data_symbols() * 2, &mut rng);
            let payload = qpsk(&payload_bits);
            let tx = frame.modulate(&payload);
            let rx: Vec<_> = tx
                .iter()
                .map(|symbol| {
                    let mut s = frame.ofdm().pass_channel(symbol, &taps);
                    add_awgn(&mut s, sigma, &mut rng);
                    s
                })
                .collect();
            let grids = frame.demodulate(&rx);
            let estimate = frame.estimate(&grids);
            let out = frame.equalize(&grids, &estimate);
            err_est += hard_bits(&out)
                .iter()
                .zip(&payload_bits)
                .filter(|(a, b)| a != b)
                .count();
            // 不均衡，直接取数据子载波的原始频域值。
            let raw: Vec<Complex32> = grids
                .iter()
                .flat_map(|g| frame.data_bins().iter().map(|&b| g[b - 1]))
                .collect();
            err_raw += hard_bits(&raw)
                .iter()
                .zip(&payload_bits)
                .filter(|(a, b)| a != b)
                .count();
            total += payload_bits.len();
        }
        let ber_est = err_est as f64 / total as f64;
        let ber_raw = err_raw as f64 / total as f64;
        assert!(ber_est < 0.01, "导频 MMSE BER {ber_est:.3e} 太高");
        assert!(
            ber_est < ber_raw * 0.7,
            "导频 MMSE {ber_est:.3e} 没有明显优于不均衡 {ber_raw:.3e}"
        );
    }

    #[test]
    fn pilot_overhead_ber_is_close_to_genie() {
        let frame = CombPilots::new(64, 16, 4, 4);
        let taps = [Tap {
            delay: 0,
            gain: Complex32::new(1.0, 0.0),
        }];
        let ebn0 = 10f64.powf(8.0 / 10.0);
        let sigma = (1.0 / (4.0 * ebn0)).sqrt() as f32;
        let sigma2 = 2.0 * sigma * sigma;
        let mut rng = Rng::new(0x2718_2818);
        let mut err_est = 0usize;
        let mut err_genie = 0usize;
        let mut total = 0usize;
        for _ in 0..300 {
            let payload_bits = bits(frame.data_symbols() * 2, &mut rng);
            let payload = qpsk(&payload_bits);
            let tx = frame.modulate(&payload);
            let rx: Vec<_> = tx
                .iter()
                .map(|symbol| {
                    let mut s = symbol.clone();
                    add_awgn(&mut s, sigma, &mut rng);
                    s
                })
                .collect();
            let grids = frame.demodulate(&rx);
            let estimate = frame.estimate(&grids);
            let out = frame.equalize(&grids, &estimate);
            err_est += hard_bits(&out)
                .iter()
                .zip(&payload_bits)
                .filter(|(a, b)| a != b)
                .count();
            let genie = frame.genie_estimate(&taps, sigma2);
            let out = frame.equalize(&grids, &genie);
            err_genie += hard_bits(&out)
                .iter()
                .zip(&payload_bits)
                .filter(|(a, b)| a != b)
                .count();
            total += payload_bits.len();
        }
        let ber_est = err_est as f64 / total as f64;
        let ber_genie = err_genie as f64 / total as f64;
        assert!(ber_est < 0.005, "导频 BER {ber_est:.3e} 太高");
        assert!(
            (ber_est - ber_genie).abs() < 0.003,
            "导频 {ber_est:.3e} 与已知信道 {ber_genie:.3e} 差距过大"
        );
    }

    #[test]
    fn reference_pilot_estimate_matches_independent_numpy() {
        // 独立 NumPy 参考：直接算静态多径 CFR，构造无噪频域网格，再存数据
        // 子载波上的期望频响。py3gpp 没有通用 comb 导频接口，所以这条不是
        // py3gpp 对拍，而是独立数值参考 + 已知信道真值。
        let text = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../data/ofdm/vectors/pilot_estimate.txt"
        ));
        let mut lines = text.lines();
        let mut cases = 0usize;
        while let Some(header) = lines.next() {
            let Some(rest) = header.strip_prefix("case ") else {
                continue;
            };
            let mut n = 0usize;
            let mut cp = 0usize;
            let mut spacing = 0usize;
            let mut symbols = 0usize;
            let mut tap_count = 0usize;
            for kv in rest.split(' ') {
                let Some((k, v)) = kv.split_once('=') else {
                    continue;
                };
                let v: usize = v.parse().unwrap();
                match k {
                    "n" => n = v,
                    "cp" => cp = v,
                    "spacing" => spacing = v,
                    "symbols" => symbols = v,
                    "taps" => tap_count = v,
                    _ => {}
                }
            }
            let mut taps = Vec::with_capacity(tap_count);
            for _ in 0..tap_count {
                let line = lines.next().expect("缺 tap 行");
                let values = line.strip_prefix("tap=").expect("tap 行格式");
                let mut fields = values.split(',');
                let delay: usize = fields.next().unwrap().parse().unwrap();
                let re: f32 = fields.next().unwrap().parse().unwrap();
                let im: f32 = fields.next().unwrap().parse().unwrap();
                taps.push(Tap {
                    delay,
                    gain: Complex32::new(re, im),
                });
            }
            let grid: Vec<Complex32> = lines
                .next()
                .expect("缺 grid 行")
                .strip_prefix("grid=")
                .expect("grid 行格式")
                .split(';')
                .map(|pair| {
                    let (re, im) = pair.split_once(',').unwrap();
                    Complex32::new(re.parse().unwrap(), im.parse().unwrap())
                })
                .collect();
            let expected: Vec<Complex32> = lines
                .next()
                .expect("缺 h 行")
                .strip_prefix("h=")
                .expect("h 行格式")
                .split(';')
                .map(|pair| {
                    let (re, im) = pair.split_once(',').unwrap();
                    Complex32::new(re.parse().unwrap(), im.parse().unwrap())
                })
                .collect();
            let frame = CombPilots::new(n, cp, spacing, symbols);
            assert_eq!(grid.len(), n - 1);
            assert_eq!(expected.len(), frame.data_bins().len());
            let grids = vec![grid; symbols];
            let estimate = frame.estimate(&grids);
            assert!(estimate.noise_var < 1e-7, "无噪输入不该有噪声估计");
            for (i, (got, want)) in estimate.h.iter().zip(&expected).enumerate() {
                assert!(
                    (got.re - want.re).abs() < 2e-5 && (got.im - want.im).abs() < 2e-5,
                    "第 {i} 个数据子载波频响不一致: {got:?} vs {want:?}"
                );
            }
            // 再用真值频响核对插值边界：最大时延必须小于 n/spacing。
            assert!(taps.iter().all(|t| t.delay < n / spacing));
            cases += 1;
        }
        assert_eq!(cases, 2, "OFDM 导频向量条数不对");
    }

    #[test]
    fn ber_helper_counts() {
        assert!((ber(&[0, 1, 1], &[0, 1, 0]) - 1.0 / 3.0).abs() < 1e-12);
    }
}

