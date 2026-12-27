# M1-c：38.212 Polar

目标：在 LDPC 之外补上控制信道用的 Polar，先做编码、SC 解码和速率匹配的闭环。

## 可靠性序列与选位

- 序列：38.212 表 5.3.1.2-1 的 1024 长 `Q` 序列，转录自 py3gpp；
  `tools/gen_polar_tables.py` 生成 `crates/wave-fec/src/polar_tables.rs`。
- **方向**：`POLAR_SEQ[i]` 是“第 i 个可靠位置对应的信道索引”，越靠后越可靠；
  不是“信道 i 的排名”。第一版读反了方向，与 py3gpp 对拍时 248/512 位不一致，
  已修正。
- 对给定 `n`，过滤出 `Q` 中 `< n` 的信道；普通码取最后 `k` 个作为信息位，
  PC 码取最后 `k+n_pc` 个作为 `Q_I`，再从 `Q_I` 里扣掉 PC 位置。`PolarCode::new`
  的 `k` 是输入 Polar 编码器的位数（含 CRC，不含 PC）。

## 编码

`PolarCode` 现在有四种构造：

- `new(k,n)`：普通 Polar；
- `new_pc(k,n,n_pc,n_pc_wm)`：带 PC 位；
- `new_iil(k,n)`：带 38.212 5.3.1.1 输入交织，要求 `K<=164`；
- `new_pc_iil(...)`：两者同时开。

`encode`：

1. 若 `iil`，先做 `c'_k = c_{\Pi(k)}`，`\Pi` 用表 5.3.1.1-1 的 164 长模式按
   `K` 截取；
2. 从 `n=0` 到 `N-1`，每步先更新 5 级移位寄存器 `y`（`y_t=y0; y0=y1; ... y4=y_t`）；
3. 冻结位写 0；PC 位写 `y0` 且不更新 `y0`；数据位写 `c'_k` 后
   `y0 ^= u_n`；
4. 做 `log2(n)` 级蝶形：`x[base+j] ^= x[base+j+step]`，即 `x = u * F^{⊗log2(n)}`。

PC 位置按 5.3.1.2：

- `n_pc-n_pc_wm` 个放在 `Q_I` 里最不可靠的位置；
- `n_pc_wm` 个放在 `Q_I` 后 `K` 个（最可靠）位置中行重最小的位置；同权重时取
  可靠性最高的。行重为 `2^{popcount(j)}`。
- UCI 的 `n_pc/n_pc_wm` 由 `PolarCode::uci_pc_params(K,E)` 按 6.3.1.3.1 给出：
  `K=18..25` 时 `n_pc=3`，`E-K+3>192` 时 `n_pc_wm=1`，否则 0。

`n` 支持 32..=1024 的 2 的幂。

## 解码

`decode_sc` 是标准 SC：递归 `f`/`g`、冻结位判决为 0；PC 位不是自由判决，而是
从同一个 `y` 寄存器直接取 `y0`。数据位才做 LLR 判决并更新 `y0`。最后按
`data` 位置取 `k` 位，若 `iil` 再做输入解交织。

## SCL / CA-SCL

- `decode_scl(llr, L)`：每条路径持有逐层 `alpha/beta`、已判决 `u` 和独立的
  PC `y` 状态；数据位分裂成 0/1 两条，按路径度量
  `PM += ln(1+e^{-(1-2b)L})` 排序，截到 `L` 条；PC 位不分裂，按 `y0` 定值。
- **fast-SCL（部分）**：整棵子树全冻结时走 rate-0 短路，直接把 `u/beta` 置 0，
  用零 beta 的 F/G 递推精确累加 `softplus(-alpha)` 路径度量，并把 `y` 旋转
  `size` 次；不逐叶递归。rate-1/REP/SPC 节点尚未做。REP 的两种快路径实现
  （整段 beta 常量、按叶子 alpha 精确度量）在干净码字上能过，但 `polar_list`
  的 SC BER 从 2.2e-2 退化到 0.14–0.34，已回退，不再保留半成品。
- `L=1` 与 `decode_sc` 在干净、带噪输入上**逐位一致**（测试覆盖 0/4/8 噪声幅度）。
- CRC6/CRC11/CRC16/CRC24A 都在 `crate::crc` 独立实现；`append_crc*` 与
  py3gpp 0.6.0 `nrCRCEncode` 的输出逐位一致。
- `encode_crc6/11/16/24` 编码 `k-L` 位 payload；对应的 `decode_scl_crc*`
  按度量从小到大找第一条 CRC 通过的路径，全失败返回 `None`。CRC 检查在
  `data_from_u` 之后做，因此 PC 位和 `iil` 不会混进 CRC 覆盖范围。

## 速率匹配（38.212 5.4.1）

`PolarCode::rate_match(cw, E)`：

1. 32 子块交织（表 5.4.1.1-1 的置换）；
2. `E >= N`：重复；
3. `E < N` 且 `K/E <= 7/16`：打孔，取交织后尾部 `E` 位；
4. 否则：缩短，取头部 `E` 位。

`rate_match_bil` 在以上选择之后再做 5.4.1.3 的三角交织：

- `T` 是满足 `T(T+1)/2 >= E` 的最小整数；
- 按 `i=0..T-1, j=0..T-1-i` 行优先填 `e_k`，空位为 NULL；
- 按 `j=0..T-1, i=0..T-1-j` 列优先输出非 NULL 位。

`rate_recover` 做逆过程：打孔位 LLR=0、缩短位 LLR=+30、重复位累加，再反子块交织；
`rate_recover_bil` 先反三角交织再做 `rate_recover`。

## 验证

- `encode_known_py3gpp_vectors`：`(k,n)=(100,512)/(64,128)/(256,1024)/(32,64)`
  四组编码码字与 py3gpp **逐位一致**。
- `input_interleave_matches_py3gpp_vector`：`K=100,N=512,IIL=1` 与 py3gpp
  逐位一致，且干净 SC 能还原 payload。
- `pc_polar_matches_independent_reference`：`K=20,N=128,n_pc=3,n_pc_wm=1`
  与独立 Python 5.3.1.2 模型逐位一致；干净 SC/SCL 都还原 20 位 payload。
  注意：py3gpp 没有 PC-Polar 编码器，这条不是 py3gpp 原生对拍。
- `triangular_bil_matches_independent_reference` +
  `triangular_roundtrip_all_lengths`：`E=10` 向量逐位一致，`E=0..199` 全长度
  交织/解交织可逆。
- `bil_rate_match_roundtrip`：编码→5.4.1 速率匹配→5.4.1.3 三角交织→LLR
  反交织/恢复→SC，payload 还原。
- `pc_crc_roundtrip_and_uci_params`：PC+CRC6 干净 CA-SCL 还原；
  `K=18..25` 的 `n_pc/n_pc_wm` 边界（`E=209/210`）正确。
- `crc16_roundtrip`：CRC16 → SCL → CRC 选路，payload 还原。
- `rate_match_repetition_matches_py3gpp`：三组 `E>=N` 的速率匹配输出逐位一致。
- `rate_match_punctures_or_shortens`：`K/E=1/3` 走打孔、`K/E=1/2` 走缩短，
  边界与公式一致。
- `clean_repetition_roundtrip`：编码→重复速率匹配→LLR 恢复→SC，payload 还原。
- `sc_decodes_clean_codewords`：四组 `(k,n)` 干净码字 SC 全对。
- `info_positions_are_reliable`：信息位排名全部高于冻结位。
- `crc6_matches_py3gpp_vector` / `crc16_matches_py3gpp_vector`：
  CRC6/CRC16 与 py3gpp 逐位一致。
- `scl_list_one_matches_sc`：L=1 与 SC 在干净/带噪输入上逐位一致。
- `ca_scl_clean_roundtrip` / `ca_scl_crc11_clean_roundtrip`：CRC 编码 → SCL → CRC 选路，payload 还原。

## 读数（release，本机）

| k | n | 码率 | 编码 | SC 解码 |
|---:|---:|---:|---:|---:|
| 100 | 512 | 0.195 | 77.8 Mbps | 16.9 µs/码字，30.3 Mbps |
| 256 | 1024 | 0.250 | 101.2 Mbps | 32.6 µs/码字，31.4 Mbps |

第一版 SC 每层都堆分配 `alpha/beta`，43.6/85.9 µs；改成全局 `beta/u` +
栈上 LLR 数组后 16.9/32.6 µs，约 2.6×。原始读数：
`docs/results-m1-polar.txt`（优化前）、`docs/results-m1-polar-opt.txt`（优化后）。
栈上仍是固定 512 长的数组，零化成本还在；这不是 SIMD/迭代解码的极限。

## BER（200 码字，固定种子，SC）

| Eb/N0 | k=100,n=512 | k=256,n=1024 |
|---:|---:|---:|
| 0.0 dB | 1.84e-1 / FER 0.58 | 3.00e-1 / FER 0.80 |
| 0.5 dB | 1.19e-1 / FER 0.39 | 1.72e-1 / FER 0.52 |
| 1.0 dB | 5.69e-2 / FER 0.20 | 5.95e-2 / FER 0.21 |
| 1.5 dB | 1.88e-2 / FER 0.06 | 1.39e-2 / FER 0.06 |
| 2.0 dB | 7.95e-3 / FER 0.03 | 1.72e-3 / FER 0.01 |
| 2.5 dB | 0 / 0 | 0 / 0 |
| 3.0 dB | 0 / 0 | 0 / 0 |

SC 的瀑布明显晚于同码率 LDPC；这不是 Polar 的极限，是 **SC 不是 SCL/CA-SCL**。
原始读数 `docs/results-m1-polar-ber.txt`。

## SCL / CA-SCL 读数（500 码字，k=100，n=512，L=8）

所有方案对同一码字共用同一串噪声样本，只按各自码长截断；否则 100 码字时各方案
各自抽噪声，读数不可比。

| Eb/N0 | SC BER | SCL L=8 FER | CA-SCL24 FER | CA-SCL11 FER | SC+CRC24 同码 FER |
|---:|---:|---:|---:|---:|---:|
| 1.5 dB | 2.21e-2 | 0.024 | 0.052 | 0.008 | 0.422 |
| 2.0 dB | 1.14e-2 | 0.004 | 0.012 | 0 | 0.236 |
| 2.5 dB | 1.48e-3 | 0.004 | 0.002 | 0 | 0.090 |
| 3.0 dB | 1.64e-3 | 0 | 0 | 0 | 0.024 |

SCL 的 BER 在同码上是 4.12e-3/9.6e-4/2.0e-4/0；CA-SCL 的 BER 被 CRC 拒绝整块
`k` 位算错放大，只看 FER。**k=124 码上 CA-SCL24 把 SC 的 FER 从 42%/24%/9%/2.4%
压到 5.2%/1.2%/0.2%/0**。更关键的是 11 位 CRC：`k=111` 上 1.5 dB FER 0.8%，
低于纯 SCL 的 2.4%，2.0 dB 起为 0。上一轮 100 码字读数里 CA-SCL24 相对 SCL
“没有净增益”，那是小样本 + 各抽噪声 + 24 位开销共同造成的；500 码字配对噪声下，
**短 CRC（11 位）有净增益，24 位在 k=124 上仍然亏**。原始读数
`docs/results-m1-polar-list.txt`。

## 未做 / 边界

- **fast-SCL 只做了 rate-0 短路**：rate-1、REP、SPC 节点和通用早停未做；叶子分裂
  仍整条路径深拷贝。`polar_list` 重跑为 1.07–1.09 ms/码字（k=100,n=512,L=8），
  与优化前基本持平；瓶颈在路径深拷贝，不在冻结子树递归。原始读数
  `docs/results-m1-polar-list-fast.txt`。
- **PC 只是编码侧和 SC/SCL 的确定性生成**：没有做 PC 辅助的路径剪枝；PC 位置由
  `Q_I/Q_PC` 构造，PC 值由 5 级寄存器给出。
- **PC/三角交织没有 py3gpp 原生对拍**：py3gpp 0.6.0 没有 PC-Polar 编码器，也没有
  通用 `I_BIL` API；这两条用独立 Python 模型复算，证据等级低于 iil 的 py3gpp 对拍。
- 打孔/缩短只按规范公式实现并用内部边界测试，**没有第三方逐位向量**
  （py3gpp 的速率匹配只支持 `E>=N` 重复）。
- `n <= 1024`，未做更大码长的分段。
- SC/SCL 都是递归标量实现，未做批量/SIMD。
- 没有把 `iil+PC+CRC6` 组合进 UCI 全链路；API 支持，但当前 UCI 场景没有端到端读数。
