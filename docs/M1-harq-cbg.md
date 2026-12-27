# 跨帧 HARQ：CBG 重传与 i8 软缓冲

## 会话结构

`wave-link::HarqSession` 按 TB 维护软缓冲：

- `HarqSessionConfig { bg, tb_bits, e_per_block, ncb, qm, bits_per_ofdm_symbol }`
  中 `e_per_block` 是每块每轮的 `E`，`ncb=0` 表示不限制；
- `build_tb(payload)` 追加 CRC24A；`push_block(r, llr, rv)` 按 RV 做软解速率匹配
  并累加，返回该块累计轮次；
- `decode_block(s)` / `decode_tb(iters)`：后者逐块 `ok()` 后再拼 TB 过 CRC24A，
  **帧成功必须是 TB CRC24A 通过**，不是“块 CRC24B 都过”；
- `reset()` 在 ACK 后清空全部缓冲；`transmitted_bits/blocks`、`ofdm_symbols`
  给出资源账本。

底层 `CbHarqBuffer` 是单块 f32 软缓冲，`HarqBufferI8` 是 i8 定点版：
按 `scale` 量化后 `saturating_add`，解码时再转 f32。

## CBG vs TB

配置：BG1、`A=9000`、`C=2`、`z=208`、`N=14144`、`Ncb=13728`、每块 `E=6000`、
QPSK、96 bit/OFDM 符号、最多 4 轮、RV=0/1/2/3、100 帧。
**块 1 的 Es/N0 比块 0 低 1.5 dB**，模拟频选信道下某个码块单独变差——这正是
CBG 应该赢的场景。

| Es/N0 | 模式 | 第 1 轮 TB 成功率 | 第 2 轮 | 第 3 轮 | 平均发送 bit | 平均 OFDM 符号 |
|---:|---|---:|---:|---:|---:|---:|
| 1.0 dB | TB | 0.00 | 0.00 | 1.00 | 36000 | 375.0 |
| 1.0 dB | CBG | 0.00 | 0.00 | 1.00 | **30000** | **313.0** |
| 1.5 dB | TB | 0.00 | 0.09 | 0.91 | 34920 | 363.8 |
| 1.5 dB | CBG | 0.00 | 0.12 | 0.88 | **29280** | **305.4** |
| 2.0 dB | TB/CBG | 0.00 | 1.00 | — | 24000 | 250.0 |

结论：在“一个块明显更差”的场景，CBG 把重传量从 36000 bit 降到 30000 bit
（**−16.7%**），OFDM 符号从 375 降到 313；1.5 dB 是 −16.1%。2 dB 起两块一起
成功，CBG 没有额外收益——这符合预期，CBG 只在部分失败时省。

注意 `block0_ok/block1_ok` 列在 CBG 模式下仍会对所有块解码（不重传的块用旧缓冲
再解一次），所以第 2 轮 CBG 的 `block0_ok=1.000` 不代表它被重传了。

## i8 软缓冲

同一组 LLR、同一 RV 序列，f32 与 i8（`scale=8`）逐轮对比，100 帧：

| Es/N0 | 轮次 | f32 全块成功率 | i8 全块成功率 |
|---:|---:|---:|---:|
| 0.0 dB | 2 | 0.030 | 0.020 |
| 0.5 dB | 2 | 0.990 | 1.000 |
| 1.0 dB | 2 | 1.000 | 1.000 |
| 2.0 dB | 2 | 1.000 | 1.000 |

0 dB 第 2 轮的 0.03 vs 0.02（3 帧 vs 2 帧）在 100 帧分辨率下不可区分；
0.5 dB 的 0.99 vs 1.00 同理（1 帧差）。**i8 没有带来可观测的 BLER 损失，
但软缓冲从 4 B/LLR 降到 1 B/LLR**（4×）。

## 边界

- 没有 ACK/NACK 时序、进程号、`N_soft` 分区；`reset` 由调用方在 ACK 后显式调用；
- CBG 依赖每块 CRC24B 的通过/失败，当前 `decode_block` 已给出；
- RV 序列是 0/1/2/3 轮转，没有 38.214 的 `k0` 表；
- `bits_per_ofdm_symbol=96` 是假设的 48 子载波 QPSK，不是实际调度；
- 复算：`cargo test -p wave-link harq`、`cargo test -p wave-fec harq`、
  `wave-bench harq_cbg`、`wave-bench harq_i8`。
