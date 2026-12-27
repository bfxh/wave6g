# 统计口径：Clopper-Pearson 上界与自适应停止

## 为什么要有这一层

仓库原来的读数习惯是“0/200 就写 0”，这在期望错误数远小于 1 时没有意义：
0/200 只说明真实错误率大概率低于约 1.5%，不是零。为了让“未观测到”有一个
可复算的数值口径，`wave-core` 新增 `stats` 模块：

- `upper_bound(errors, trials, confidence)`：单侧 Clopper-Pearson 上界，
  `P(X <= errors | p = ub) = 1 - confidence`；
- `ErrorRate { errors, trials }`：`rate()`、`upper95()`、`csv()`；
- `AdaptiveRun { target_errors, max_frames }`：跑到固定错误数或帧数上限，
  返回 `AdaptiveOutcome { errors, frames, hit_target }`。

实现用 Lanczos `ln_gamma` + 连分式 `betacf` + 正则化不完全 Beta `beta_inc`，
再用二分求 `beta_quantile`，不引入外部统计库。

## 对拍

测试直接拿 SciPy `scipy.stats.beta.ppf` 的数当参考，容差 `1e-4`：

| errors/trials | 95% 上界（本实现） |
|---|---|
| 0 / 200 | 0.014867 |
| 0 / 10 | 0.258866 |
| 5 / 100 | 0.102253 |
| 3 / 200 | 0.038310 |

`0/200 → 1.49%` 与仓库文档里一直写的“约 1.5%”一致，说明旧口径没错，
只是没有把它变成代码里的默认输出。`wave-bench` 的 `tdl` 读数已经在
`bit_errors=0` 时直接打印 `upper95` 列。

## 边界

- 只做单侧上界，不做双侧置信区间；
- `trials=0` 或 `confidence` 不在 `(0,1)` 时 panic，不返回 NaN；
- `AdaptiveRun` 只按“错误数”停，不按墙钟；`hit_target=false` 表示跑满
  `max_frames` 仍未攒够错误数，结果应报上界而不是点估计。

复算：`cargo test -p wave-core stats`。
