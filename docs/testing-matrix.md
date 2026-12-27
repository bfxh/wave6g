# wave6g 测试矩阵（M1 加固）

## 结论

- 全仓测试从 **93** 增加到 **152**，新增 **59** 个测试函数。
- `cargo test --workspace` 全绿：152 passed，0 failed，0 ignored。
- 本轮测试抓到一个实现 bug：`CombPilots::estimate` 在非单位导频时把导频幅度误算进噪声方差；已修。
- 本轮（93→152 加固）只覆盖理想同步、时不变信道；HARQ 已由 P2 #12 补到
  FEC 层，跨帧链路 HARQ 与 FTN 软检测仍不在本轮范围。

> 后续 P2：逐块接收状态与多块 BLER 已补，新增 `wave-fec`、`wave-link` 各 1 个测试，
> 当前全仓 **154**。下表是 93→152 加固当轮的快照，保留原始增量。
>
> 后续 P2 #12：LBRM 换算与 HARQ-IR 软合并再补 `wave-fec` 5 个测试、
> `wave-link` 1 个构造测试；到 **160**（core 18、fec 71、ftn 9、ofdm 31、
> link 11、hw 9、simd 11）。
>
> 后续 P2a/P2c（跨帧 HARQ、统计口径、TDL、门禁）：再补 27 个测试到 **187**
> （core 23、fec 71、ftn 20、ofdm 35、link 18、hw 9、simd 11）。下表仍是
> 93→152 的历史快照，不回填。

> 后续 P3（OFDM 同步、TBS）：再补 11 个测试到 **198**（ofdm 41、fec 76）。
>
## 分布

| crate | 原测试数 | 现测试数 | 增量 |
|---|---:|---:|---:|
| `wave-core` | 6 | 18 | +12 |
| `wave-fec` | 52 | 65 | +13 |
| `wave-ftn` | 3 | 9 | +6 |
| `wave-ofdm` | 15 | 31 | +16 |
| `wave-link` | 4 | 9 | +5 |
| `wave-hw` | 5 | 9 | +4 |
| `wave-simd` | 8 | 11 | +3 |
| **合计** | **93** | **152** | **+59** |

## 新增覆盖

### Polar（`wave-fec`）

- `iil_all_k_roundtrip`：`K=1..=164` 全长度 iil 编解码与解交织逆。
- `pc_variant_matrix`：`K=18/19/20/23/25`、`N=128/256`、`n_pc=0/3`、`n_pc_wm=0/1` 组合，干净 SC 还原。
- `pc_crc_clean_matrix`：`K=18..=25`、`n_pc_wm=0/1` 的 PC+CRC6+CA-SCL。
- `pc_iil_crc_clean_matrix`：`K=20/25/50/100/164` 的 PC+iil+CRC11 组合。
- `crc_single_bit_detection_matrix`：CRC6/11/16/24A 对 10 种长度、每一位单比特翻转的检出。
- `scl_l1_matches_sc_variants`：普通、iil、PC、PC+iil 四类码在随机 LLR 下 SCL L=1 与 SC 一致。
- `rate_recover_bil_lengths`：`E=0..=1024` 的 BIL 交织/解交织长度，和 `E>=N` 时逐位还原。
- `triangular_random_roundtrip_1024`：`E=0..=1024` 三角交织逆。

### NR LDPC / 分段 / 速率匹配（`wave-fec`）

- `segment_roundtrip_boundary_matrix`：BG1/BG2 在 `Kcb` 前后（8447/8448/8449、3840/3841）及 C=1/2/3 的编解码。
- `segmented_layout_and_crc24b_placement`：C>1 时每段 payload、CRC24B、尾段补零、filler 区、单比特 CRC 检出。
- `rate_match_rv_qm_matrix_clean`：`rv=0..3`、`Qm=2/4/6`、`E=N/2N` 的干净速率匹配解码。
- `limited_buffer_boundaries`：`Ncb=N-2Z / -1 / N/2 / 1` 的长度与解码边界。
- `randomized_bg2_roundtrip`：BG2 从 7 到 7000 的 27 个长度，逐段 syndrome 与干净解码。

### OFDM / QAM / 导频（`wave-ofdm`）

- `roundtrip_matrix_random_bins_cp`：`N=32/64/128/256`、`CP=0/8/16/31/32`、全子载波/稀疏子载波的随机回环。
- `cp_copy_matrix`：多组 `N/CP` 的 CP 精确等于尾部复制。
- `cfr_matches_direct_dft`：`cfr` 与直接 DFT 频响逐 bin 对上。
- `random_multipath_equalization_matrix`：6 组随机两径/三径、已知信道迫零均衡恢复 QPSK。
- `time_average_power_is_one`：含 CP 的时域平均功率量级约束。
- QAM：`random_all_orders_clean_roundtrip`、`llr_is_linear_in_inverse_variance`、`constellation_points_are_distinct_and_normalized`，以及映射/软解的非法输入 panic 边界。
- 导频：`pilot_layout_matrix` 覆盖 spacing 2/3/4/5/8/16/32；`scaled_pilot_loopback_is_normalized` 覆盖非单位导频；`random_multipath_estimate_matrix` 覆盖 spacing 2/4/8 的多径估计；`pilot_spacing_too_large_panics` 覆盖构造边界。

### 端到端（`wave-link`）

- `bg1_two_blocks_end_to_end_awgn`：`A=9000`、C=2、逐块审计、AWGN 接收。
- `bg1_two_blocks_genie_with_larger_fft`：`Nfft=128`、CP=32、两径 genie 接收。
- `audit_catches_segment_crc_and_filler_mutations`：段 CRC24B 与 filler 区翻转必须被审计发现。
- `split_e_preserves_total_and_qm_quantization`：`E` 分块总数与 Qm 量化。
- `link_rejects_out_of_range_ncb`：非法 `Ncb` 的构造边界。

### FTN（`wave-ftn`）

- `autocorrelation_isi_grows_as_tau_falls`：`τ=1/0.95/0.9/0.8/0.7` 的相邻 ISI 单调性。
- `tau_one_noise_free_cancellation_is_exact`：`τ=1` 无噪声消除零误码。
- `cancellation_not_worse_than_raw_decisions`：`τ=0.9/0.8` 消除不劣于原始判决。
- `tau_0_7_error_floor_is_bounded`：已知负结果，`τ=0.7` 的误差地板只锁上限，不伪装成改进。
- `correlate_length_covers_all_symbols`、`identity_taps_preserve_qpsk_decisions`。

### 底层与硬件（`wave-core` / `wave-simd` / `wave-hw`）

- FFT：`N=1..1024` 多尺寸回环、Parseval、DC/线性性、非 2 幂 panic。
- RNG/AWGN：种子流独立、`next_f64` 范围、高斯有限性、`sigma=0` 无操作与方差缩放。
- rRC：窗函数外零、`β` 对称、`sps/span` 抽头长度/峰值矩阵、奇点有限性。
- 复数：共轭、模平方、乘法、共轭分配律、`AddAssign`。
- SIMD：i8 `±127` 与标量逐位一致、AVX2 极端 f32、i8 工作区复用清状态。
- C ABI：空指针全部拒绝、标量批 1/2/3/7/15/17、i8 饱和 LLR、句柄复用、非法 NR `bg/z` 返回空。

## P2 #12 追加覆盖

### HARQ / LBRM（`wave-fec`）

- `lbrm_ncb_hand_values_and_boundaries`：BG1 `Z=384` 的 `N=66Z`；`C=2` 下
  `TBS_LBRM=30000/100003/100` 的 `N_ref` 整数 floor，`I_LBRM=0/1` 的 `Ncb`。
- `harq_clean_ir_combines_two_rounds`：`A=9000`、C=2、`rv=0/1` 两轮干净 LLR 合并，
  两块 CRC24B 通过、TB 还原；验证前 `2Z` 为 0、filler 为 `+1e6`。
- `harq_repetition_within_one_transmission_decodes`：BG2 一次 `E=2N` 传输内部的
  重复位置相加后解码。
- `harq_rejects_bad_shape_and_resets`：`E`/LLR 长度不匹配时 `push` 返回 `None`
  且轮次不变；`reset` 后缓冲归零、`decode` 返回 `None`。
- `harq_accepts_lbrm_limited_buffer`：`TBS_LBRM=10000`、C=2 → `Ncb=7500`，
  在限幅缓冲上合并并解码。

### 链路 LBRM 构造（`wave-link`）

- `lbrm_constructor_derives_ncb_from_tbs_lbrm`：`Link::new_lbrm` 把 `Ncb=7500`
  写入链路配置；`I_LBRM=0` 回到完整 `N-2Z`，且限幅值严格小于完整值。

## P2a/P2c 追加覆盖（160→187）

### 统计口径（`wave-core`，+5）

- `known_points_match_scipy`：0/200、0/10、5/100、3/200 与 SciPy `beta.ppf`
  对上，容差 `1e-4`。
- `zero_error_bound_matches_rule_of_three`：0 错误的 95% 上界与 `3/n` 经验规则
  同量级。
- `bounds_are_monotone_and_bounded`：错误数增加上界单调不减，且落在 `(0,1)`。
- `beta_inc_is_a_cdf`：不完全 Beta 在 `x=0/1` 取 0/1、单调。
- `adaptive_run_stops_on_errors_or_frames`：先到错误数或帧数上限即停，
  `hit_target` 标志正确。

### FTN 容量（`wave-ftn`，+6）

- `rc_spectrum_shape`：平顶到 `(1-β)/2`、滚降到 `(1+β)/2`、峰值 1。
- `folded_spectrum_is_periodic`：`τ<1` 折叠谱以 `1/τ` 为周期。
- `nyquist_aliases_to_flat_spectrum`：`τ=1` 退化为 RC 谱。
- `capacity_grows_with_snr`：容量随 SNR 单调增。
- `isi_as_noise_is_below_matched_bound`：ISI 当噪声下界 ≤ 匹配上界。
- `taps_capacity_tracks_analytic_at_tau_one`：截断抽头容量与解析在 `τ=1` 差
  ±25% 内（截断误差已知）。

### IB-DFE（`wave-ftn`，+5）

- `tau_one_noise_free_is_exact`：`τ=1` 无噪声退化为原始判决。
- `tau_08_low_noise_is_clean`：`τ=0.8`、低噪声下 BER 低于 1e-3。
- `tau_07_beats_raw_decisions`：`τ=0.7` 的 IB-DFE 低于原始判决。
- `zero_iterations_is_linear_mmse`：0 迭代与线性 MMSE 一致。
- `llr_signs_match_hard_decisions`：LLR 符号与硬判决一致（一致性检查）。

### 编码 FTN 与跨帧 HARQ（`wave-link`，+7）

- `ftn_07_clean_chain_is_exact` / `ftn_08_clean_chain_is_exact` /
  `nyquist_clean_chain_is_exact`：`τ=1/0.8/0.7` 无噪声整链还原 1408 bit 净荷。
- `noise_degrades_but_high_snr_decodes`：20 dB 5 帧至少 4 帧对。
- `rate_and_spectral_efficiency`：`R=K/N`、`SE=2/(1+β)·R/τ` 的算术。
- `clean_tb_passes_crc`：干净 TB 过 CRC24A。
- `cbg_retransmits_only_failed_block`：块 1 被打坏（8σ）→ 帧 CRC24A 不过；
  第二轮只重发块 1（transmitted_blocks 3、18000 bit、188 个 OFDM 符号）后
  CRC24A 通过，块 0 的软缓冲不被清。

### TDL（`wave-ofdm`，+4）

- `tables_have_the_documented_shape`：23/24 抽头、峰值位置、三个易抄错点、
  末抽头功率。
- `scaling_hits_the_target_rms`：按 300 ns 缩放后实测 RMS=300 ns。
- `sample_taps_keep_power_and_fit_cp`：单次实现功率归一化到 1，最大延迟
  ≤144 样本 CP。
- `coherence_bandwidth_matches_rule_of_thumb`：TDL-A/C 的 50% 相干带宽落在
  经验区间。

## 测试抓到的 bug

`CombPilots::estimate` 的噪声残差原来写成：

```text
d = grid[pilot_bin] - mean
```

`mean` 是归一化到单位导频的信道估计，只有 `pilot=1+0j` 时 `grid - mean` 才是噪声。非单位导频（如 `2+0j`、`0-3j`）会把 `pilot-1` 误算成噪声方差。修复后：

```text
d = grid[pilot_bin] - mean * pilot
```

对应回归测试：`scaled_pilot_loopback_is_normalized`。

## 新增测试暴露的假设边界（不是 bug）

- `n_pc_wm` 在 38.212 中只有 0/1；构造器还要求最小行重位置数量足够，测试不能任意取 `0..=n_pc`。
- Polar 速率匹配 `E<N` 时是穿孔；SC 对零 LLR 穿孔码不保证复原，BIL 逆操作测试只对 `E>=N` 要求逐位还原。
- NR 速率匹配要求 `E` 是 `Qm` 的整数倍。
- 小码块在极小 `Ncb` 下仍可能靠重复/系统位恢复，不能把“`Ncb=1` 必失败”写成属性。
- 含 CP 的时域平均功率不等于 `bins/N`；CP 复制尾部会改变权重。

## 仍未覆盖

- Polar rate-1/REP/SPC fast-SCL、PC 辅助路径剪枝、通用早停。
- `iil+PC+CRC6` 的 UCI 全链路 BLER 读数。
- 38.214 的 `TBS_LBRM` 完整量化、`N_soft`/UE 类别分区；当前 `TBS_LBRM` 显式输入。
- FTN BCJR/MLSE 与软 turbo 反馈；IB-DFE 把 `τ=0.7` 10 dB 压到 4.59e-3，
  但还没有到 1e-4 量级。
- TDL 的多普勒/时变、信道估计误差、同步/CFO；当前是块衰落 + 完美 CSI。
- ACK/NACK 时序与 HARQ 进程号；`HarqSession` 只有软缓冲与 RV 轮转。
- 覆盖率工具未接入；测试数来自 `cargo test --list` 的人工统计。

## 复算

```powershell
$env:RUSTC_WRAPPER=''
$env:PATH='C:\msys64\mingw64\bin;'+$env:PATH
$env:RUSTFLAGS='-C debuginfo=0 -C link-arg=-Wl,--no-keep-memory -C link-arg=-Wl,--exclude-all-symbols'
$env:CARGO_BUILD_JOBS='1'
$env:CARGO_INCREMENTAL='0'
$env:CARGO_TARGET_DIR='F:\cargo-target-wave6g'
& 'C:\Users\lbx13\.cargo\bin\cargo.exe' test --workspace
```
