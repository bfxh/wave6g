# N1 嵌入式切片：no_std QC-LDPC 编码 + 定点解码

> 状态：整数路径已完成（2026-12-02）；浮点路径仍待 libm 方案拍板。
> 基线：`wave6g@28fc5a1`，分支 `feat/n1-no-std-ldpc`。
> 关联：硬件端计划书的 N1 节。

## 1. 结论

`wave-fec` 的整数、无浮点部分已经可以整体进 `no_std`：

- `qc_enc`：零分配编码 + 校验；
- `qc_dec`：分层归一化 min-sum 的 i8 消息 / i16 后验版本，调用方提供
  `Scratch`（后验 256 × i16、消息 736 × i8、判决 256 × u8，共 1,504 B），
  热路径零分配；校验行表是编译期常量，不依赖 `OnceLock`；
- `crc`：`crc/check_crc` 本身无分配，新增 `append_crc*_into`；
  原 `append_crc*` 保留为 `std` feature 下的分配包装。

验证读数：

- `cargo check -p wave-fec --no-default-features --target thumbv7em-none-eabihf` 通过；
- `wave-fec` 单测 **79 passed / 0 failed**，其中新增 5 个 `qc_dec` 测试
  （静态行表对拍、干净/带噪解码与 `qc::decode_i8` 逐位一致、scratch 复用、
  单比特翻转校验）；
- `wave6g` 全量 **168 passed / 0 failed**；
- `firmware/qemu-fec` 重新编译通过，ELF `text=17,792 B`、`bss=2,152 B`。

## 2. 改了什么

| 文件 | 改动 |
|---|---|
| `crates/wave-fec/src/qc_dec.rs`（新） | `no_std` 定点解码；`ROWS: [[usize; 6]; 128]` 编译期行表；`Scratch::new()` 可放 `static` |
| `crates/wave-fec/src/crc.rs` | 抽出 `append_*_into`；`append_crc*` 改为 `std` 包装；全部 CRC 计算/校验进 `no_std` |
| `crates/wave-fec/src/lib.rs` | `qc_dec`、`crc` 始终编译；重导出 `QcScratch` / `decode_qc_i8_into` / `syndrome_ok_qc_dec` 与 `*_into` |
| `firmware/qemu-fec/src/main.rs` | 增加干净 LLR 的 20 轮解码、判决对拍；输出 `decode_converged` / `decode_bits_match` / `iters` |

编码仍是块累加结构：`p0 = H_u0·u`，`p1 = H_u1·u + p0`……没有通用高斯消元。
解码仍是逐行分层 min-sum：每行找最小/次小与符号奇偶，再回写后验。

## 3. 读数

```text
$ cargo test -p wave-fec --lib
running 79 tests
...
test result: ok. 79 passed; 0 failed

$ cargo test --workspace --release --locked
passed 168 failed 0

$ cargo check -p wave-fec --no-default-features --target thumbv7em-none-eabihf
    Finished `dev` profile ... target(s)

$ cd firmware/qemu-fec && cargo build --release
    Finished `release` profile ... target(s)
```

ELF 段大小（`readelf -S` 汇总）：

```text
text = .vector_table + .text + .rodata = 17,792 B
bss  = .bss + .uninit                =  2,152 B
```

QEMU 运行时读数本轮未复跑：当前构建环境没有 `qemu-system-arm`。
固件二进制与主机侧同逻辑解码测试均已通过；有 QEMU 的机器可按 §5 直接复跑。

## 4. 还没进 no_std 的部分

| 位置 | 依赖 | 影响 |
|---|---|---|
| `wave-core/src/fft.rs` | `f32::cos/sin` | FFT/OFDM 不能直接 no_std |
| `wave-core/src/pulse.rs` | `powi/sin` | rRC 抽头不能直接 no_std |
| `wave-core/src/channel.rs` | `ln/sqrt` | AWGN 不能直接 no_std |
| `wave-ofdm` | `sqrt` 归一化 | 同上 |
| `wave-fec/src/nr.rs` | `Vec<Vec<f32>>` / `Vec<Vec<i8>>` | NR 解码消息需要堆 |
| `wave-fec/src/polar.rs` | `exp/ln_1p` | 极化码软信息需要 libm |

仓库硬约束是**零外部依赖**，不能直接加 `libm` crate。两条路：

1. 自带 `wave-libm`：把 `sin/cos/sqrt/exp/ln` 的定点或 CORDIC 实现收进仓库，
   只给 `no_std` feature 用；
2. 改 feature 契约：`no_std` 构建允许可选 `libm`，`std` 构建零依赖。

在拍板前，整数路径已经全部落地，浮点路径不动。

`qc.rs` 的 `parity_rows()` 仍返回 `&'static [Vec<usize>]`，为兼容
`wave-simd` / 基准程序的现有接口保留缓存视图；`no_std` 解码器走
`qc_dec::ROWS` 常量表，不再依赖它。若要彻底去掉 `OnceLock`，需要把
`parity_rows` 的公共返回类型改成定长行 + 行长查询，属于单独的 API 变更。

## 5. 复算

```bash
cd wave6g
cargo check -p wave-fec --no-default-features --target thumbv7em-none-eabihf
cargo test -p wave-fec --lib
cargo test --workspace --release --locked

cd firmware/qemu-fec
cargo build --release
qemu-system-arm -M netduinoplus2 -semihosting \
  -kernel target/thumbv7em-none-eabihf/release/qemu-fec -nographic
```

QEMU 期望输出前缀：

```text
qemu-fec: k=128 n=256 syndrome=true single_bit_detected=true decode_converged=true decode_bits_match=true iters=...
qemu-fec: PASS
```

## 6. 下一步

- 有 QEMU 的机器补跑 §5，记录实际 `iters` 与 PASS；
- 拍板 libm 方案后，FFT/rRC/OFDM/AWGN 逐个进 no_std；
- QEMU 上跑完整 LDPC 编解码 BER 点（当前只做了干净码字单点）。
