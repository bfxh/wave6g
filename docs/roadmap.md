# wave6g 路线图

> 快照：2026-12-01，`master`，基线 `35c1c0d`（本轮改动在其后）。全仓 187 个测试通过。
> 这份路线图只把**仓库里已有代码、测试和可复算读数**算作完成；待办项是判据，
> 不是结果。零外部依赖、CPU 侧可复算仍是硬约束。

## 目标

做一个能判红、能复算的 6G 候选技术最小切片仓：

- 标准侧先把 38.212 LDPC/Polar、38.211/38.212 速率匹配、CP-OFDM/QAM/导频做对；
- 候选侧再看 FTN 这类没有官方向量的波形，并保留负结果；
- 每条结论要有测试、CSV 或文档，不用“看起来能跑”代替证据。

## 阶段状态

| 阶段 | 状态 | 主要内容 | 证据 |
|---|---|---|---|
| M0 | 完成 | 自造 4×8 QC-LDPC、f32/i8、FTN rRC 与三级判决消除、C ABI 形状 | `docs/M0.md`、`docs/results-m0*.txt` |
| M1-a | 完成 | 标量批处理、AVX2 16 路 i8、C 批句柄 | `docs/M1-batch.md`、`docs/results-m1-batch*.txt` |
| M1 标准 LDPC | 完成 | 38.212 BG1/BG2、8 个 lifting 集、BG2 Kb=6/8/9/10、分层 min-sum、速率匹配/软解、分段/CRC24B/filler | `docs/M1-nr.md`、`docs/results-m1-nr*.txt` |
| M1 Polar | 完成 | 38.212 Polar、SC/SCL/CA-SCL、CRC6/11/16/24A、PC、iil、BIL、rate-0 fast-SCL | `docs/M1-polar.md`、`docs/results-m1-polar*.txt` |
| M1 OFDM | 完成 | CP-OFDM、QPSK/16QAM/64QAM、max-log、comb 导频、DFT 插值、MMSE | `docs/M1-ofdm.md`、`docs/results-m1-ofdm*.txt` |
| M1 OFDM 同步 | **部分完成** | CP 粗定时、CFO 估计/校正、none/oracle/cp 三模式；无导频跟踪 | `docs/M1-ofdm-sync.md` |
| M1 TBS/LBRM | **部分完成** | 38.214 TBS 量化、TBS_LBRM、`N_ref/N_cb`；无 UE `N_soft` 分区 | `docs/M1-tbs-nsoft.md` |
| P0 端到端 | 完成 | TB CRC24A → 分段/CRC24B → LDPC → RM → QAM → OFDM → 软解 → CRC 回读 | `docs/M1-nr-e2e.md`、`docs/results-m1-nr-e2e.txt` |
| P1 规范补全 | 完成 | 第三方向量、filler 位置、显式 `Ncb`、`k0` 缩放 | `docs/M1-nr.md` |
| P2 逐块审计 | 完成 | `RxResult.blocks`、逐块 LDPC/CRC24B/净荷 BER、多块 BLER | `docs/M1-nr-e2e.md`、`docs/results-m1-nr-e2e-blocks.txt` |
| P2 HARQ/LBRM | 完成 | `LbrmNcb`、`HarqBuffer`、IR/Chase 读数、`Link::new_lbrm` | `docs/M1-nr.md`、`docs/results-m1-nr-harq.txt` |
| P3 Polar 规范 | 完成 | CRC6/16、PC 位、iil、上行三角交织、rate-0 fast-SCL | `docs/M1-polar.md`、`docs/results-m1-polar-list-fast.txt` |
| P3 测试矩阵 | 完成 | 93→152 的边界/组合/属性加固，再加 #11/#12 到 160 | `docs/testing-matrix.md` |
| P1 FTN 容量/IB-DFE | **部分完成** | 容量上下界、IB-DFE、编码 FTN 净荷 SE；`τ=0.7` 平台压低但未破 | `docs/M1-ftn-capacity.md`、`docs/M1-ftn-ibdfe.md`、`docs/M1-ftn-coded.md` |
| P1 FTN 外迭代 | **部分完成** | 硬判重编码反馈降低迭代数，无 FER 增益 | `docs/M1-ftn-turbo.md` |
| P2a 跨帧 HARQ | 完成 | `HarqSession`、TB/CBG 重传、i8 软缓冲、TB CRC24A 判成功 | `docs/M1-harq-cbg.md`、`docs/results-m1-harq-*.txt` |
| P2c 统计/TDL/门禁 | 完成 | Clopper-Pearson 上界、自适应停止、TDL-A/C、`wave-gate` + CI | `docs/M1-stats.md`、`docs/M1-tdl.md`、`baselines/`、`.github/workflows/ci.yml` |

当前测试分布：`wave-core` 23、`wave-fec` 71、`wave-ftn` 20、`wave-ofdm` 35、
`wave-link` 18、`wave-hw` 9、`wave-simd` 11，合计 **187**。

## 已完成能力的关键读数

| 项 | 读数 | 文档 |
|---|---|---|
| 自造 LDPC | 编码 648.4 Mbps、f32 解码 53.2 Mbps、i8 53.5 Mbps | `docs/M0.md` |
| 38.212 BG1 | z=384 编码 135.7 Mbps、f32 解码 54.0 Mbps | `docs/M1-nr.md` |
| 38.212 BG2 | z=384 编码 107.1 Mbps、f32 解码 70.2 Mbps | `docs/M1-nr.md` |
| P0 AWGN | A=476、Eb/N0 1.37 dB 时 BLER 0.14；3.37 dB 起 0/200 | `docs/M1-nr-e2e.md` |
| P2 多块 | A=9000、C=2、Es/N0 2.5 dB 帧 BLER 0.20；2.75 dB 起 0/200 | `docs/results-m1-nr-e2e-blocks.txt` |
| P2 HARQ-IR | 1 dB 时 IR 第 2 轮 0/200，Chase 0.740；2 dB 起两者都归零 | `docs/results-m1-nr-harq.txt` |
| Polar | (100,512) 编码 77.8 Mbps，SC 16.9 µs/码字 | `docs/M1-polar.md` |
| FTN τ=0.8 | 2.5 bit/T，10 dB BER 1.0e-4 | `docs/M0.md` |
| FTN τ=0.7 | 2.857 bit/T，10 dB BER 2.3e-2，错误平台 | `docs/M0.md` |
| FTN 容量 | τ=0.7 匹配上界 10/20 dB 7.67/14.64 bit/s/Hz；ISI 当噪声 5.00/6.10 | `docs/M1-ftn-capacity.md` |
| FTN IB-DFE | τ=0.7 10 dB 4.59e-3（原 5.36e-2），4/6/8/10 dB 单调降；未破平台 | `docs/M1-ftn-ibdfe.md` |
| 编码 FTN | τ=1/0.8/0.7 净荷 SE 0.4977/0.6222/0.7111；τ=0.7 3 dB FER 0/30 | `docs/M1-ftn-coded.md` |
| HARQ CBG | 1.0 dB 36000→30000 bit（−16.7%）；i8 与 f32 同成功率 | `docs/M1-harq-cbg.md` |
| TDL-A/C | 300 ns RMS、AWGN 对齐理论；TDL-A 20 dB 3.51e-3（未编码 QPSK+MMSE） | `docs/M1-tdl.md` |

这些读数是同机 release 的历史快照，不是跨机器承诺；复算命令见各文档。

## 待办优先级

### 优先级 1：FTN 软检测（#13）——IB-DFE 已做，平台未破

**现状**：容量侧已确认 `τ=0.7` 的匹配上界在 10/20 dB 是 7.67/14.64 bit/s/Hz，
高于 Nyquist；但 ISI 当噪声只有 5.00/6.10，20 dB 饱和——瓶颈是检测，不是容量。
IB-DFE（4 轮、块 256、成形噪声模型）把 `τ=0.7`、10 dB 的 BER 从 5.361e-2
压到 **4.59e-3**，4/6/8/10 dB 四点单调下降，roadmap 的“低于平台且随 SNR 降”
判据满足；但仍是 `τ=0.8` 同时域 DFE 1.0e-4 的 46 倍，**不算打破平台**。

**仍待办**：
- BCJR/MLSE 或软 turbo 反馈，目标是在 10 dB 把 `τ=0.7` 压到 1e-4 量级；
- 与 IB-DFE 同配置比较复杂度/状态数，给出可落地判断；
- 若只在无噪声/高 SNR 有效，记录为局部结果，不改写“打破平台”。

### 优先级 2a：跨帧链路层 HARQ —— 已完成

`HarqSession` 按 TB 维护软缓冲，`decode_tb` 要求 TB CRC24A 通过；ACK 后
`reset`。CBG 场景（块 1 比块 0 低 1.5 dB）1.0 dB 重传量 36000→30000 bit
（−16.7%），1.5 dB −16.1%；2 dB 起两块同成功，CBG 无额外收益。
i8 软缓冲与 f32 在 0.5–2 dB 逐轮成功率一致，内存 1/4。
仍未做：ACK/NACK 时序、进程号、`N_soft` 分区（并入 2b）。

### 优先级 2b：38.214 `TBS_LBRM` 与 `N_soft` —— TBS 完成，`N_soft` 未做

**现状**：`wave-fec/src/tbs.rs` 已实现 TBS 量化、`TBS_LBRM` 和
`N_ref/N_cb`，`wave-bench nr_tbs` 有可复算读数；但 **UE 的 `N_soft`
能力参数没有建模**，只按 `TBS_LBRM/(C·Qm·v)` 估 `N_ref`。没有 MCS 表选择，
也没有 UE 类别分区。

**仍待办**：
- 接入 `N_soft`、`K_MIMO`、`M_DL_HARQ`、`M_limit` 的 UE 能力参数；
- 38.212 表 5.4.2.1-1 的带宽→最大 PRB 映射；
- 用 3GPP 已知 TBS 向量逐项对拍。

### 优先级 3a：Polar fast 节点与通用早停

**现状**：只有 rate-0 fast-SCL；rate-1/REP/SPC、PC 辅助路径剪枝、通用早停未做。
REP 快路径试过两版（整段 beta 常量和按叶子 alpha 精确度量），干净码字能过，
但 `polar_list` 的 SC BER 从 2.2e-2 退化到 0.14–0.34，已全部回退。
实测 `polar_list` 墙钟仍在 1.07–1.09 ms/码字，瓶颈是路径深拷贝，不是节点递归。

**仍待办**：
- rate-1 的 FWHT/ML 剪枝与 SPC 的精确快节点；
- 早停（按 CRC/路径度量在叶子处截断）；
- 给出相对普通 SCL 的墙钟与复杂度读数。

### 优先级 3b：OFDM 同步、CFO 与时变信道 —— CP 粗同步已做

**现状**：`wave-ofdm/src/sync.rs` 有 CP 粗定时、CFO 估计/校正，
`wave-bench ofdm_sync` 有 none/oracle/cp 三模式读数（`docs/M1-ofdm-sync.md`）。
仍没有导频级跟踪、PSS/SSS、相位噪声和时变信道。

**仍待办**：
- 跨帧/导频辅助的残余 CFO 跟踪；
- 时变信道与相位噪声模型；
- 与 genie 已知信道对比，差距写数值。

### 后置 / 暂不做

- OTFS、GPU 内核、真实 FPGA 比特流：当前不做，避免把接口形状冒充板卡读数。
- 外部依赖、管理员权限：不引入；保持零依赖、普通用户可跑。
- 三值逻辑：只放判决/擦除层，主链路仍是 GF(2)，避免失去可比性。

## 验收协议

每个阶段完成必须同时满足：

1. `cargo test --workspace` 全绿，新增测试覆盖边界/反例；
2. 至少一条 `wave-bench` 可复算命令和 CSV，记录配置、种子、帧数；
3. README、模块文档、`docs/testing-matrix.md`、本路线图同步更新；
4. 负结果保留原始读数，不用 0/200 冒充零 BLER；0/200 只报 95% 上界。

## 复算

```powershell
$env:RUSTC_WRAPPER=''
$env:PATH='C:\msys64\mingw64\bin;'+$env:PATH
$env:RUSTFLAGS='-C debuginfo=0 -C link-arg=-Wl,--no-keep-memory -C link-arg=-Wl,--exclude-all-symbols'
$env:CARGO_BUILD_JOBS='1'
$env:CARGO_INCREMENTAL='0'
$env:CARGO_TARGET_DIR='F:\cargo-target-wave6g'

cargo test --workspace
cargo run --release -p wave-bench -- harq
cargo run --release -p wave-bench -- nr_e2e_blocks
```

提交锚点：P0 `96981b9`、Polar 补全 `5ae4db6`、逐块审计 `73d9277`、
HARQ/LBRM `31cdac3`。
