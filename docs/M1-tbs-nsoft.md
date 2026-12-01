# M1：38.214 TBS 量化与 LBRM `N_ref`

## 做了什么

`wave-fec/src/tbs.rs`：

- `n_re_per_prb(symbols, dmrs, overhead)`：`12·symbols − dmrs − overhead`；
- `n_re_total(n_re_prime, n_prb)`：`min(156, N'_RE)·n_prb`；
- `tbs(n_re, r_x1024, qm, layers)`：完整的 38.214 5.1.3.2 量化；
- `tbs_lbrm(max_prb, n_prb, qm, layers)`：PRB 截到 `max_prb`，
  `N_RE=156·n_prb`，码率固定 948/1024；
- `n_ref(tbs_lbrm, c)`：`floor(TBS_LBRM/(C·R_LBRM))`，`R_LBRM=2/3`；
- `n_cb(n, n_ref)`：`min(N, N_ref)`。

`N_info <= 3824` 用 38.214 表 5.1.3.2-1 的 93 个候选值向上取整；
`N_info > 3824` 按 `n = floor(log2(N_info−24))−5` 量化，再按
`R<=1/4` / `N_info'<=8424` / 其余三种分支算 `8C·ceil((N_info'+24)/(8C))−24`。

5 个测试：小 TBS 落在表内、TBS 随码率单调、大 TBS 满足 `(TBS+24)%8==0`、
38.212 的 LBRM 带宽→最大 PRB 分档、LBRM 截 PRB 后变小且 `N_ref` 为正。

## 读数（`wave-bench nr_tbs`）

273 PRB、每 PRB 144 RE（13 符号、12 个 DMRS RE）、总 `N_RE=39312`：

| R×1024 | Qm | v | TBS | TBS_LBRM(100 PRB) | N_ref(C=4) |
|---:|---:|---:|---:|---:|---:|
| 120 | 2 | 1 | 9216 | 28680 | 10755 |
| 120 | 2 | 4 | 36936 | 114776 | 43041 |
| 449 | 2 | 4 | 139376 | 114776 | 43041 |
| 948 | 8 | 4 | 1179864 | 458896 | 172086 |

`TBS_LBRM` 随配置的最大 Qm 和层数变（上表 Qm 取该行值、v 取该行层数）；
`N_ref` 只随 `C` 变，`R_LBRM=2/3`。

## 边界（别把它当完整 UE 模型）

- **没有 MCS 表选择**：调用方直接给 `R×1024/Qm`；38.214 表 5.1.3.1-1/2/3
  的 RNTI/`mcs-Table` 分支不在本仓库。
- **没有 UE 的 `N_soft` 能力参数**。这里实现的是 38.212 5.4.2.1 的 LBRM
  `N_ref=floor(TBS_LBRM/(C·R_LBRM))`，不是 UE 的 `N_soft` 分区；
  后者还要 `N_soft`、`K_MIMO`、`M_DL_HARQ`、`M_limit` 和 UE 类别/能力信令。
  把本模块的 `N_ref` 当“UE 软缓存已建模”是错的。
- 38.214 表 5.1.3.2-1 的 93 个值按公开表转录；测试验证结构与边界，
  尚未逐项对 3GPP 原表做机器比对。
- `lbrm_max_prb(bw_prb)` 只按 38.212 表 5.4.2.1-1 分档；它不校验
  `bw_prb` 是否来自合法带宽配置，也不处理多 BWP 取最大 PRB 的配置过程。
