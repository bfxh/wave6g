# wave6g

面向 6G 候选技术的最小切片仓：**信道编码**（QC-LDPC）与**超奈奎斯特波形**（FTN）。
目标不是先铺一堆空 crate，而是让每个模块都有能判红的判据和可复算读数。
进度快照、已完成判据、待办优先级和负结果见 [`docs/roadmap.md`](docs/roadmap.md)。
当前全仓 **198 个测试**（`cargo test --workspace` 全绿）。

分支、CI、PR 与证据规则见 [`CONTRIBUTING.md`](CONTRIBUTING.md)。

## 现在有什么

| crate | 内容 | 状态 |
|---|---|---|
| `wave-core` | 复数、rRC 脉冲、AWGN（splitmix64 可复现）、基 2 FFT、Clopper-Pearson 上界与自适应停止 | 23 测试 |
| `wave-fec` | QC-LDPC 两套：M0 自造 4×8 码，以及 38.212 BG1/BG2（8 个 lifting 集、BG2 Kb=6/8/9/10 截断、通用分层 min-sum 解码、5.4.2 速率匹配/软解逆操作与 filler/Ncb、5.2.2 码块分段与 CRC24B/filler、5.4.2.1 LBRM 的 `N_ref/Ncb` 换算、多块 HARQ-IR 软合并）；另含 38.212 Polar（可靠性选位、编码、SC、SCL、CRC6/11/16/24A 的 CA-SCL、PC 位、K<=164 输入交织 iil、5.4.1 速率匹配与上行三角交织、rate-0 fast-SCL）；自造码另含 f32/i8 与 8/16/32 路批解码 | 76 测试 + 实测曲线 |
| `wave-ftn` | FTN rRC 成型、ISI 自相关、匹配相关、三级判决消除、容量/可解性下界、IB-DFE 软检测、BER/SE | 20 测试 + 实测曲线 |
| `wave-ofdm` | CP-OFDM 调制/解调；QPSK/16QAM/64QAM Gray 映射、max-log 软解映射、已知信道多径与迫零；comb 导频、跨符号 LS + DFT 插值、MMSE 均衡；38.901 TDL-A/C 抽头表；CP 粗定时/CFO 估计 | 41 测试 + 实测曲线 |
| `wave-link` | 38.212 端到端：TB CRC24A、分段/CRC24B、LDPC、filler/Ncb RM、LBRM 构造、QAM、OFDM/导频、软解、逐级审计、逐块状态、BLER；编码 FTN 链路；跨帧 `HarqSession`（TB/CBG 重传、i8 软缓冲） | 18 测试 + 实测曲线 |
| `wave-hw` | C ABI（单路 + 自造码批句柄 + 38.212 NR 8 路 f32 / 16 路 i8 句柄；批 16 自动选 AVX2） | 9 测试 |
| `wave-simd` | AVX2 内核：自造码 16 路 i8；38.212 NR 8 路 f32、16 路 i8 批解码 | 11 测试 |
| `wave-bench` | 吞吐与 BER/SE 的 CSV 读数；`wave-gate` 基线门 | — |

**没有做**：38.214 的 `N_soft`/UE 类别分区（TBS 量化已完成，见
`docs/M1-tbs-nsoft.md`）、Polar 的 rate-1/REP/SPC fast 节点与通用早停（只做了 rate-0，见
`docs/M1-polar.md`）、
OFDM 的时变信道跟踪与导频级同步（只有 CP 粗定时/CFO，见
`docs/M1-ofdm-sync.md`）、FTN 的 BCJR/MLSE（IB-DFE 与外迭代已有但没打破
`τ=0.7` 平台，见 `docs/M1-ftn-turbo.md`）、TDL 的多普勒/时变、
OTFS、GPU 内核、真实 FPGA 比特流。
见 `docs/M0.md`、`docs/M1-nr.md`、`docs/M1-polar.md`、`docs/M1-ofdm.md` 的"未做"，
以及 `docs/testing-matrix.md` 的测试覆盖、已抓 bug 与仍未覆盖边界。

## 读数（同机，release）

LDPC（N=256、K=128）：

```text
encode      0.39 µs/cw   648.4 Mbps
decode f32  4.81 µs/cw    53.2 Mbps
decode i8   4.78 µs/cw    53.5 Mbps
```

M1-a 批处理（3 次取中位）：f32 batch8 116.2 Mbps（1.94×）、i8 batch16 104.0 Mbps（1.83×）。
AVX2 16 路 i8 内核：**复用 scratch 时 0.41 µs/码字、约 625 Mbps、约 10.5× 单路**；
每次新建工作区是 0.66 µs/码字。强制 20 轮 2.9 µs/码字。
批不是越大越好：f32 batch16 掉到 82.6，i8 batch32 读数不稳。详见 `docs/M1-batch.md`。

**延迟提醒**：批处理降的是每码字的摊薄成本，不是单块墙钟延迟。16 路一批的墙钟是
16×0.65≈10.4 µs，比单路 4.5 µs 更慢；只要一块时别等批。

### 38.212 BG1/BG2

表来自 Sionna v2.0.1 转录的 38.212 表 5.3.2-1；BG1/BG2 各 8 个 lifting 集全部通过
`H·c=0`（含 BG1 i_ls=6、BG2 i_ls=3/7 的特殊校验核）。四组码字与 py3gpp 0.6.0
（内部 Sionna / Thangaraj 两条独立实现）逐位对拍，**0 位差异**。

| 基图 | Z | K | N | 编码 | 解码 f32（1 轮收敛） |
|---|---:|---:|---:|---:|---:|
| BG1 | 384 | 8448 | 26112 | 135.7 Mbps | 483.6 µs/cw，54.0 Mbps |
| BG2 | 384 | 3840 | 19968 | 107.1 Mbps | 284.4 µs/cw，70.2 Mbps |

BER（Z=384、50 码字、固定种子）：BG1（rate 0.324）在 0.5→1.0 dB 之间从
1.3e-1 掉到 0；BG2（rate 0.192）在 0.0→0.5 dB 之间从 1.8e-1 掉到 0。
粗粒度瀑布只用于证明解码器在真实 AWGN 下收敛，不报精细门限。

FEC 层已补 LBRM 的 `N_ref/Ncb` 换算与多 RV 软合并；`TBS_LBRM` 仍是显式高层输入，
没有 38.214 的完整 TBS 量化。`wave-link` 仍是单帧 `receive`，没有跨帧 HARQ 状态。
单路解码仍是标量；AVX2 8 路 f32
把 BG1 z=384 摊到 96.3 µs/码字（271 Mbps，5.0×），16 路 i8 进一步到
75.3 µs（347 Mbps）；但一批 8 条的墙钟 770 µs 比单条 484 µs 更慢。i8 的
输入 LLR 必须先按信噪比缩放（仿真实测 8×），直接四舍五入成 i8 会完全失效；
0.8 归一化后 1 dB 与 f32 同为 BER=0，0.5 dB 上 BG2 有 1.6e-4 的量化损失。

码块分段 `TbSegmenter`（38.212 5.2.2）：BG1/BG2 的 `Kcb` 为 8448/3840；`B>Kcb`
时按 `Kcb-24` 分段、每段 CRC24B；`Kb` 按 `B` 选，filler 按规范放在信息位末尾
（`[payload][CRC24B][filler]`），不再是早期实现的前置布局。BG2 小块
按 `B` 选 `Kb=6/8/9/10`，把系统列 `Kb..9` 删掉、校验列左移；100/300/600 bit 的
`Kb` 分别是 6/8/9，编码后都验了 `H·c=0`。BG1 9000 bit 分成 2 段（Z=208，
N=14144），编码/解码闭环；干净码字 100 次解码全对，解码要求 LDPC 收敛 +
CRC24B 通过。速率匹配 `rate_match_limited` 会跳过 filler 和 `Ncb` 之外的位置，
反向把 filler 置 `+1e6`；`Ncb=8000` 的 BG1 9000 bit 两段闭环通过，`Ncb=1000`
时系统位不足、CRC 拒绝。`Ncb` 也可由 `NrCode::lbrm_ncb` 从显式 `TBS_LBRM`
按 38.212 5.4.2.1 推导；底层 `rate_match_limited` 仍接收显式 `Ncb`。
输入必须已带 TB CRC24A。详见 `docs/M1-nr.md`。

### 端到端 NR 链路（P0）

新增 `wave-link`：TB CRC24A → 分段/CRC24B → LDPC → filler/Ncb 速率匹配 →
QPSK → CP-OFDM → 软解 → LDPC → CRC24B → CRC24A。发送端每一级都有审计，
三组配置 `all=true`。A=476/B=500、BG1、QPSK、22 个 OFDM 符号、`E=2068`
时，AWGN 200 帧：Eb/N0 1.37 dB BLER 0.14，3.37 dB 起 0/200。两径 + comb
导频在 1.37 dB 是 BLER 0.71，明显差于 AWGN；这是导频噪声的真实代价，不写成
“接近理想”。原始 CSV 和边界见 `docs/M1-nr-e2e.md` 与
`docs/results-m1-nr-e2e.txt`。

### 逐块状态与多块 BLER（P2）

`RxResult.blocks` 现在给出每个码块的 LDPC 收敛、CRC24B、净荷错误数；整帧
CRC24A 失败时也保留。A=9000、C=2、`E_total=15040` 的 QPSK AWGN，200 帧：
Es/N0 2.0 dB 帧 BLER 1.00，2.25 dB 0.95，2.5 dB 0.20，2.75 dB 起 0/200。
2.75 dB 的 0/200 只有 95% 上界约 1.5%，仍是“本轮未观测到”。逐块读数里
2.25 dB 的块 0/1 成功率为 0.28/0.25，2.5 dB 为 0.86/0.91；帧成功要求两块
同时通过，所以帧 BLER 比单块失败率更陡。原始 CSV 见
`docs/results-m1-nr-e2e-blocks.txt`，复算命令 `wave-bench nr_e2e_blocks`。

### HARQ-IR 与 LBRM（P2）

`NrCode::lbrm_ncb` / `TbSegmenter::lbrm_ncb` 按 38.212 5.4.2.1 从显式
`TBS_LBRM` 算 `N_ref=floor(TBS_LBRM/(C*2/3))` 和 `Ncb=min(N,N_ref)`；
`Link::new_lbrm` 可直接把结果写进链路配置。`HarqBuffer` 为每个码块维护长度
`N` 的 LLR 累加器，逐轮 `push` 做软解速率匹配并相加，filler 固定 `+1e6`、
前 `2Z` 固定 0。它只在 FEC 层，`wave-link` 尚未接入跨帧 HARQ。

A=9000、C=2、每块 `E=6000`、`Ncb=13728`、200 帧（帧成功 = 两块 LDPC 收敛且
CRC24B 通过，无 TB CRC24A/OFDM）：1 dB 时 IR（RV0/1）第 2 轮 0/200，Chase
（RV0/0）第 2 轮 BLER 0.740；0 dB 时 IR 第 2 轮 BLER 0.965、第 3 轮才归零，
Chase 第 2 轮仍全败。2 dB 起两者第 2 轮都归零，本轮没有测到额外 IR 增益。
`0/200` 的 95% 上界约 1.5%。原始 CSV 见 `docs/results-m1-nr-harq.txt`，
复算命令 `wave-bench harq`。

### 38.212 Polar

`(k,n)=(100,512)` 编码 77.8 Mbps、SC 解码 16.9 µs/码字；`(256,1024)` 编码
101.2 Mbps、SC 32.6 µs。编码与 py3gpp 四组向量逐位一致，速率匹配的重复路径
也逐位一致。SC/SCL/CA-SCL 用 500 码字、共用噪声样本读数：SC 在 2.5 dB 仍有
1.5e-3 BER；SCL（L=8，约 1.1 ms/码字）在 1.5/2.0 dB 把 BER 降到
4.1e-3/9.6e-4，FER 2.4%/0.4%。CA-SCL24 在同一个 k=124 码上把 FER 从
42%/24% 压到 5.2%/1.2%，但相对纯 SCL 仍被 24 位开销抵消；改用 CRC11 后
k=111 码上 1.5 dB FER 0.8%、2.0 dB 起为 0，短 CRC 才有净增益。后补的
CRC6/CRC16、`n_pc=3` PC 位、`K<=164` 输入交织 `iil`、上行 `I_BIL=1` 三角交织
和 rate-0 fast-SCL 都已进代码与测试；PC 位在 SCL 中按 5 级移位寄存器确定性生成，
不靠后验剪枝。详见 `docs/M1-polar.md`。

| Eb/N0 | BER | FER（40 码字） |
|---:|---:|---:|
| 2 dB | 7.6e-3 | 0.250 |
| 3 dB | 2.0e-4 | 0.025 |
| 4 dB | 0 | 0 |

FTN（QPSK、rRC β=0.3、512 符号 ×10 次）：

| τ | 频谱效率 | 4 dB | 6 dB | 8 dB | 10 dB |
|---:|---:|---:|---:|---:|---:|
| 1.0 | 2.000 bit/T | 1.49e-2 | 1.86e-3 | 7.8e-4 | 0 |
| 0.8 | 2.500 bit/T | 1.81e-2 | 3.61e-3 | 1.27e-3 | 1.0e-4 |
| 0.7 | 2.857 bit/T | 5.17e-2 | 3.18e-2 | 2.40e-2 | 2.30e-2 |

τ=0.8 比 Nyquist 多 25% 符号率，BER 代价约 0.3–0.6 dB；τ=0.7 出现错误平台，
这套三级判决消除到不了，需要 MLSE/BCJR 或更强检测。**这是负结果，不粉饰。**

CP-OFDM（FFT 64、CP 16、63 个数据子载波），无编码 QPSK 在 2/4/6 dB 与
`Q(sqrt(2Eb/N0))` 一致（3.9e-2 / 1.2e-2 / 2.4e-3）；16QAM 10 dB 为 2.0e-3，
64QAM 10 dB 仍有 2.7e-2（max-log 的损失，且样本只有 1.9 万 bit）。
两径（延迟 3、CP 16）加已知信道迫零后，6 dB 的 QPSK BER 从 2.4e-3 退到
1.5e-2：CP 消了 ISI，但 ZF 放大深衰落子载波的噪声，约 1.5 dB 代价。
再补 comb 导频（每 4 个子载波一个、25.4% 开销、4 符号平均）和 DFT 插值 + MMSE：
两径下 4/6/8/10 dB 的 BER 是 4.3e-2 / 2.4e-2 / 1.0e-2 / 3.6e-3；同 SNR 已知信道
是 3.3e-2 / 1.7e-2 / 7.6e-3 / 2.2e-3，不均衡是 7.9e-2 / 5.7e-2 / 3.9e-2 / 2.4e-2。
估计链路比不均衡好一个数量级，但离理想仍有 1.3–1.7 倍的 BER 差距，差距来自
导频噪声，不粉饰。自造 LDPC（rate 1/2）+ QPSK + OFDM 的编码链路在 2/3/4 dB
的 BER 是 7.1e-3 / 8.2e-4 / 7.8e-5；5 dB 这次为 0（上一轮 7.8e-5），是 200 码字的
统计波动或错误平台，不据此画瀑布。**导频只支持时不变信道；仍无同步、CFO。**
详见 `docs/M1-ofdm.md`。

### 统计口径（P2c）

`wave-core::stats` 用 Clopper-Pearson 单侧上界替代“0/200 当 0”：
`0/200 → 1.49%`、`0/10 → 25.9%`、`5/100 → 10.2%`（与 SciPy 对拍，`1e-4`）。
`AdaptiveRun` 支持“跑到固定错误数或帧数上限”。`wave-bench tdl` 的 0 错误行
已经直接打印 `upper95`。详见 `docs/M1-stats.md`。

### FTN 容量与 IB-DFE（P1，未破平台）

`wave-bench ftn_capacity` 把 `β=0.3`、`B=(1+β)/2=0.65` 的匹配滤波上界与
“ISI 当噪声”下界分开算：`τ=0.7` 在 10/20 dB 的理想 SE 是 7.67/14.64，
高于 Nyquist 的 5.32/10.24；但把 ISI 当噪声只剩 5.00/6.10，20 dB 已饱和。
**容量侧支持继续做 FTN，瓶颈在检测。**

`wave-bench ftn_ibdfe`（512 符号 ×10 次、块 256、4 轮）：
`τ=0.7` 的 BER 从 4 dB 的 4.258e-2 降到 10 dB 的 **4.59e-3**，
四点（4/6/8/10 dB）都低于原平台 5.36e-2 且随 SNR 下降，判据满足；
但 10 dB 仍是 `τ=0.8` IB-DFE 1.66e-3 的 2.8 倍、是 `τ=0.8` 时域 DFE
1.0e-4 的 46 倍，**不写成“打破平台”**。详见 `docs/M1-ftn-ibdfe.md`。

### 编码 FTN（P1）

`wave-bench ftn_coded`：BG1 `z=64`（`K=1408/N=4352`，`R=0.3235`）+ QPSK +
IB-DFE + LDPC，30 帧/点。净荷 SE：`τ=1` 0.4977、`τ=0.8` 0.6222、`τ=0.7` 0.7111
bit/s/Hz。FER：`τ=0.8` 在 2 dB 为 0（0/30），`τ=0.7` 在 2 dB 0.30、3 dB 为 0；
即 **+25% SE 不要 SNR，+42.9% SE 约付 1 dB**。0/30 只报 95% 上界约 9.5%。
详见 `docs/M1-ftn-coded.md`。

### 跨帧 HARQ：CBG 与 i8 软缓冲（P2a）

`wave-link::HarqSession` 按 TB 维护 `CbHarqBuffer`，`decode_tb` 要求 TB CRC24A
通过；ACK 后 `reset`。`wave-bench harq_cbg`（BG1、A=9000、C=2、`Ncb=13728`、
每块 E=6000，块 1 比块 0 低 1.5 dB 模拟频选）：1.0 dB 时 TB 模式 36000 bit、
CBG 模式 30000 bit（**−16.7%**），OFDM 符号 375→313；1.5 dB 是 34920→29280
（−16.1%）。2 dB 起两块一起成功，CBG 无额外收益。
`wave-bench harq_i8`：f32 与 i8（scale 8）在 0.5–2 dB 的逐轮成功率一致
（0 dB 第 2 轮 3 帧 vs 2 帧，100 帧分辨率下不可区分），软缓冲 1 B/LLR。
详见 `docs/M1-harq-cbg.md`。

### TDL-A / TDL-C（P2c）

`wave-ofdm::tdl` 内置 38.901 抽头表（A 23 抽头、C 24 抽头），按目标 RMS
缩放后接进 OFDM。RMS=300 ns 时 TDL-A/C 最大时延 2166.8/2097.7 ns、
50% 相干带宽 6.8/2.3 MHz。`wave-bench tdl`（FFT 2048、CP 144、48 子载波 QPSK、
完美 CSI + MMSE）：AWGN 行与理论 `Q(√Es/N0)` 对上（0 dB 0.1587、10 dB 8.0e-4）；
TDL-A 10/20 dB 为 3.519e-2/3.510e-3，TDL-C 为 4.314e-2/4.413e-3——未编码单抽头
MMSE 在频选下就是这个水平，两径行 10 dB 已 3.47e-5。详见 `docs/M1-tdl.md`。

## 跑

```powershell
$env:RUSTC_WRAPPER=''; $env:PATH='C:\msys64\mingw64\bin;'+$env:PATH
$env:CARGO_BUILD_JOBS='1'; $env:CARGO_INCREMENTAL='0'
$env:CARGO_TARGET_DIR='F:\cargo-target-wave6g'

cargo test --workspace
cargo run --release -p wave-bench -- all
cargo run --release -p wave-bench -- gate > /tmp/wb.csv
cargo run --release -p wave-bench --bin wave-gate -- baselines/wave-bench-gate.csv /tmp/wb.csv
```

`baselines/wave-bench-gate.csv` 是可复算基线（350 行）；`wave-gate` 跳过
`*_us`/`*_mbps`/`speedup` 等时间列，值 ≤1 允许 0.02 绝对误差、其余允许 2%
相对误差。`.github/workflows/ci.yml` 在免费 GitHub Actions 上跑
`cargo test --workspace` + 基线门（clippy 暂未纳入：存量代码有 25 条 lint，单独开一轮清理）。

（单作业是为了绕开本机页面文件不足；正常机器可去掉。）

## 设计判断

1. **先标准、后新候选**：5G NR 有官方向量可对拍，FTN 没有；先用 LDPC 把
   "编码满足校验、解码收敛、BER 单调"钉死，再谈新波形。
2. **解码器按 batch 设计**：单码字 min-sum 全是 `min1/min2` 分支，喂不满 SIMD；
   M1-a 已有标量批（1.8–1.9×）与 AVX2 16 路（6.5–8.1×）两条路，按延迟/吞吐选。
3. **C ABI 只承诺形状**：定长、不承诺板卡读数；自造码走 i8，38.212 NR 批走 f32/i8；无 panic 穿边界。
4. **三值不硬塞**：K3 只在判决/擦除层有意义，主链路仍是 GF(2)，否则失去可比性。
