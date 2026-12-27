//! 错误率统计：置信区间与自适应停止。
//!
//! 这里只解决一个老问题：`0/200` 不是"零"，而是"没观测到"。所有 BLER/BER
//! 点都要带一个区间上界，否则不同轮次的读数没法放在一张表里比。
//!
//! 单侧 95% 上界用 Clopper–Pearson 精确解：
//! `upper = Beta^{-1}(1 - alpha; k + 1, n - k)`，`k=0` 时退化为
//! `1 - alpha^(1/n)`（0/200 → 1.497%）。不引入外部依赖，Beta 用连分式算。

#![allow(clippy::cast_precision_loss)]

/// Lanczos 近似的 `ln Γ(x)`（g=7，误差约 1e-13），只服务 `[1.0, 1e6)`。
fn ln_gamma(x: f64) -> f64 {
    const G: f64 = 7.0;
    const C: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        return std::f64::consts::PI.ln() - (std::f64::consts::PI * x).sin().ln() - ln_gamma(1.0 - x);
    }
    let x = x - 1.0;
    let mut a = C[0];
    let t = x + G + 0.5;
    for (i, &c) in C.iter().enumerate().skip(1) {
        a += c / (x + i as f64);
    }
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
}

/// 正则化不完全 Beta 的连分式（Lentz 法）。
fn betacf(x: f64, a: f64, b: f64) -> f64 {
    const TINY: f64 = 1e-300;
    const EPS: f64 = 1e-14;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < TINY {
        d = TINY;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=300 {
        let m = m as f64;
        let m2 = 2.0 * m;
        let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < TINY {
            d = TINY;
        }
        c = 1.0 + aa / c;
        if c.abs() < TINY {
            c = TINY;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < TINY {
            d = TINY;
        }
        c = 1.0 + aa / c;
        if c.abs() < TINY {
            c = TINY;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < EPS {
            break;
        }
    }
    h
}

/// 正则化不完全 Beta `I_x(a, b)`。
pub fn beta_inc(x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let front = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        front * betacf(x, a, b) / a
    } else {
        1.0 - front * betacf(1.0 - x, b, a) / b
    }
}

/// Beta 分布分位数（二分求逆），`p ∈ (0,1)`。
fn beta_quantile(p: f64, a: f64, b: f64) -> f64 {
    let (mut lo, mut hi) = (0.0f64, 1.0f64);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if beta_inc(mid, a, b) < p {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// 单侧置信区间上界（Clopper–Pearson 精确解）。
///
/// `errors=0, trials=200, confidence=0.95` 给出 1.497%，和文档里
/// “0/200 的 95% 上界约 1.5%” 是同一个口径。
#[must_use]
pub fn upper_bound(errors: usize, trials: usize, confidence: f64) -> f64 {
    assert!(confidence > 0.0 && confidence < 1.0, "置信水平必须在 (0,1)");
    if trials == 0 || errors >= trials {
        return 1.0;
    }
    beta_quantile(confidence, errors as f64 + 1.0, (trials - errors) as f64)
}

/// 一条错误计数的估计值与上界。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ErrorRate {
    /// 观测到的错误数。
    pub errors: u64,
    /// 观测的样本数（帧数或比特数）。
    pub trials: u64,
}

impl ErrorRate {
    /// 构造。
    #[must_use]
    pub const fn new(errors: u64, trials: u64) -> Self {
        Self { errors, trials }
    }

    /// 点估计；`trials=0` 时返回 NaN。
    #[must_use]
    pub fn rate(&self) -> f64 {
        if self.trials == 0 {
            f64::NAN
        } else {
            self.errors as f64 / self.trials as f64
        }
    }

    /// 单侧 95% 上界。
    #[must_use]
    pub fn upper95(&self) -> f64 {
        upper_bound(
            self.errors.min(self.trials) as usize,
            self.trials as usize,
            0.95,
        )
    }

    /// `rate,upper95` 两列 CSV 片段。
    #[must_use]
    pub fn csv(&self) -> String {
        format!("{:.6},{:.6}", self.rate(), self.upper95())
    }
}

/// 自适应停止：跑到固定错误数或帧数上限，先到者停。
///
/// 判据写在 `docs/roadmap.md`：0/200 只能当“本轮未观测到”，跑满 100 个错
/// 才有资格谈门限。
#[derive(Clone, Copy, Debug)]
pub struct AdaptiveRun {
    /// 目标错误数。
    pub target_errors: u64,
    /// 帧数上限。
    pub max_frames: u64,
}

/// 一次自适应运行的结果。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AdaptiveOutcome {
    /// 总错误数。
    pub errors: u64,
    /// 实际跑的帧数。
    pub frames: u64,
    /// 是否因错误数达标而停。
    pub hit_target: bool,
}

impl AdaptiveRun {
    /// 构造。
    #[must_use]
    pub const fn new(target_errors: u64, max_frames: u64) -> Self {
        Self {
            target_errors,
            max_frames,
        }
    }

    /// 按“每帧错误数”循环，直到错误数达标或帧数用尽。
    ///
    /// `frame` 返回该帧的错误数（0 或 1 表示帧错/对），参数是帧序号。
    pub fn run<F>(&self, mut frame: F) -> AdaptiveOutcome
    where
        F: FnMut(u64) -> u64,
    {
        let mut errors = 0u64;
        let mut frames = 0u64;
        while frames < self.max_frames {
            errors += frame(frames);
            frames += 1;
            if errors >= self.target_errors {
                break;
            }
        }
        AdaptiveOutcome {
            errors,
            frames,
            hit_target: errors >= self.target_errors,
        }
    }

    /// 结果的区间。
    #[must_use]
    pub fn interval(&self, outcome: &AdaptiveOutcome) -> ErrorRate {
        ErrorRate::new(outcome.errors, outcome.frames)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zero_error_bound_matches_rule_of_three() {
        // scipy: beta.ppf(0.95, 1, 200) = 0.014867
        let value = upper_bound(0, 200, 0.95);
        assert!((value - 0.014_867).abs() < 1e-5, "0/200 上界 {value}");
        let value = upper_bound(0, 10, 0.95);
        assert!((value - 0.258_866).abs() < 1e-4, "0/10 上界 {value}");
    }

    #[test]
    fn known_points_match_scipy() {
        // scipy: beta.ppf(0.95, 6, 95) = 0.102253
        let value = upper_bound(5, 100, 0.95);
        assert!((value - 0.102_253).abs() < 1e-4, "5/100 上界 {value}");
        // scipy: beta.ppf(0.95, 4, 197) = 0.038310
        let value = upper_bound(3, 200, 0.95);
        assert!((value - 0.038_310).abs() < 1e-4, "3/200 上界 {value}");
    }

    #[test]
    fn bounds_are_monotone_and_bounded() {
        let mut previous = 0.0f64;
        for errors in 0..=20 {
            let upper = upper_bound(errors, 200, 0.95);
            assert!(upper >= previous, "错误数增加时上界不该下降");
            assert!(upper <= 1.0);
            previous = upper;
        }
        assert_eq!(upper_bound(200, 200, 0.95), 1.0);
        assert_eq!(upper_bound(0, 0, 0.95), 1.0);
    }

    #[test]
    fn adaptive_run_stops_on_errors_or_frames() {
        let rule = AdaptiveRun::new(5, 30);
        let outcome = rule.run(|i| u64::from(i % 4 == 0));
        assert!(outcome.hit_target);
        assert_eq!(outcome.errors, 5);
        assert_eq!(outcome.frames, 17);

        let rule = AdaptiveRun::new(1000, 10);
        let outcome = rule.run(|i| u64::from(i % 3 == 0));
        assert!(!outcome.hit_target);
        assert_eq!(outcome.frames, 10);

        let interval = rule.interval(&outcome);
        assert!(interval.upper95() > interval.rate());
    }

    #[test]
    fn beta_inc_is_a_cdf() {
        // I_x(a,b) 在 0/1 处取 0/1，且单调。
        assert!(beta_inc(0.0, 2.0, 3.0).abs() < 1e-12);
        assert!((beta_inc(1.0, 2.0, 3.0) - 1.0).abs() < 1e-12);
        let mut previous = 0.0;
        for i in 1..=20 {
            let x = f64::from(i) / 21.0;
            let cdf = beta_inc(x, 2.0, 3.0);
            assert!(cdf > previous);
            previous = cdf;
        }
    }
}
