//! 5G NR（3GPP TS 38.212）QC-LDPC：BG1 / BG2 基图与结构化编码。
//!
//! 这里只做**编码 + 校验**，码字是完整的 `nb * Z` 比特（尚未做速率匹配与
//! 前 2Z 系统位打孔）。基图移位系数由 `nr_tables` 提供，生成脚本见
//! `tools/gen_nr_tables.py`。
//!
//! 编码用的是 38.212 的 RU 结构：前 4 个校验块由 4×4 校验核解出，其余
//! 校验块按行回代。没有做 4Z×4Z 通用矩阵求逆。

use crate::nr_tables::{BG1_ENTRIES, BG2_ENTRIES, NrEntry};
use crate::qc::DecodeResult;

/// lifting 集（38.212 表 5.3.2-1）。
pub const LIFTING_SETS: [&[u16]; 8] = [
    &[2, 4, 8, 16, 32, 64, 128, 256],
    &[3, 6, 12, 24, 48, 96, 192, 384],
    &[5, 10, 20, 40, 80, 160, 320],
    &[7, 14, 28, 56, 112, 224],
    &[9, 18, 36, 72, 144, 288],
    &[11, 22, 44, 88, 176, 352],
    &[13, 26, 52, 104, 208],
    &[15, 30, 60, 120, 240],
];

/// 基图。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BaseGraph {
    /// BG1：46×68，Kb=22。
    Bg1,
    /// BG2：42×52，Kb=10（本切片只做最大 Kb）。
    Bg2,
}

impl BaseGraph {
    /// 基图行数。
    #[must_use]
    pub fn rows(self) -> usize {
        match self {
            Self::Bg1 => 46,
            Self::Bg2 => 42,
        }
    }

    /// 基图列数。
    #[must_use]
    pub fn cols(self) -> usize {
        match self {
            Self::Bg1 => 68,
            Self::Bg2 => 52,
        }
    }

    /// 系统块列数 `Kb`（BG1=22，BG2 的最大值=10）。
    #[must_use]
    pub fn kb(self) -> usize {
        match self {
            Self::Bg1 => 22,
            Self::Bg2 => 10,
        }
    }

    /// 38.212 的 BG2 小块 `Kb` 选择；BG1 始终 22。
    ///
    /// `k` 是待编码的信息位数（含块 CRC）。
    #[must_use]
    pub fn kb_for(self, k: usize) -> usize {
        match self {
            Self::Bg1 => 22,
            Self::Bg2 => {
                if k > 640 {
                    10
                } else if k > 560 {
                    9
                } else if k > 192 {
                    8
                } else {
                    6
                }
            }
        }
    }

    fn entries(self) -> &'static [NrEntry] {
        match self {
            Self::Bg1 => BG1_ENTRIES,
            Self::Bg2 => BG2_ENTRIES,
        }
    }
}

/// 38.212 5.4.2.1 的 LBRM 循环缓冲换算结果。
///
/// `tbs_lbrm` 是 38.214 按 LBRM 假定（最大 PRB、最大 Qm/层数、948/1024）
/// 算出的传输块大小；本结构只负责 38.212 的 `N_ref`/`Ncb` 换算。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LbrmNcb {
    /// 38.212 的 `N`：打孔后的码字长度（BG1 `66Z`、BG2 `50Z`）。
    pub n: usize,
    /// `N_ref = floor(TBS_LBRM / (C * R_LBRM))`，`R_LBRM=2/3`。
    pub n_ref: usize,
    /// 规范定义的循环缓冲长度 `Ncb = N` 或 `min(N, N_ref)`。
    ///
    /// 这就是 [`NrCode::rate_match_limited`] 的 `ncb` 参数，不是
    /// `NrCode::n()` 的完整码字长度。
    pub n_cb: usize,
}

/// 一个给定基图和 lifting 的 NR LDPC 码。
pub struct NrCode {
    bg: BaseGraph,
    z: usize,
    i_ls: usize,
    kb: usize,
    k: usize,
    n: usize,
    rows: Vec<Vec<(usize, u16)>>,
}

impl NrCode {
    /// 按基图和 lifting `z` 构造；`z` 必须属于 38.212 的 51 个 lifting 值。
    ///
    /// # Panics
    ///
    /// `z` 不在 lifting 表里时 panic。
    #[must_use]
    pub fn new(bg: BaseGraph, z: usize) -> Self {
        Self::new_with_kb(bg, z, bg.kb())
    }

    /// 按指定 `Kb` 构造；BG2 支持 6/8/9/10，BG1 只支持 22。
    ///
    /// `Kb` 小于最大值时删掉系统列 `Kb..max-1`，后面的校验列整体左移。
    ///
    /// # Panics
    ///
    /// `z` 不合法或 `Kb` 不属于该基图时 panic。
    #[must_use]
    pub fn new_with_kb(bg: BaseGraph, z: usize, kb: usize) -> Self {
        let (i_ls, _) = find_lifting(z).unwrap_or_else(|| {
            panic!("lifting z={z} 不在 38.212 表 5.3.2-1 中");
        });
        let max_kb = bg.kb();
        assert!(kb > 0 && kb <= max_kb, "Kb={kb} 超出基图");
        if bg == BaseGraph::Bg1 {
            assert_eq!(kb, 22, "BG1 只支持 Kb=22");
        }
        let drop = max_kb - kb;
        let mut rows: Vec<Vec<(usize, u16)>> = vec![Vec::new(); bg.rows()];
        for e in bg.entries() {
            let s = e.shifts[i_ls];
            if s < 0 {
                continue;
            }
            let c = usize::from(e.col);
            if c < kb {
                rows[usize::from(e.row)].push((c, s as u16));
            } else if c >= max_kb {
                rows[usize::from(e.row)].push((c - drop, s as u16));
            }
        }
        Self {
            bg,
            z,
            i_ls,
            kb,
            k: kb * z,
            n: (bg.cols() - drop) * z,
            rows,
        }
    }

    /// 本码实际使用的 `Kb`。
    #[must_use]
    pub fn kb(&self) -> usize {
        self.kb
    }

    /// lifting 大小 `Z`。
    #[must_use]
    pub fn z(&self) -> usize {
        self.z
    }

    /// 基图行表：每行是 `(列块, 循环移位)`。
    #[must_use]
    pub fn parity_rows(&self) -> &[Vec<(usize, u16)>] {
        &self.rows
    }

    /// 基图。
    #[must_use]
    pub fn base_graph(&self) -> BaseGraph {
        self.bg
    }

    /// lifting 集下标。
    #[must_use]
    pub fn i_ls(&self) -> usize {
        self.i_ls
    }

    /// 信息位长度。
    #[must_use]
    pub fn k(&self) -> usize {
        self.k
    }

    /// 码字长度（未速率匹配）。
    #[must_use]
    pub fn n(&self) -> usize {
        self.n
    }

    /// 码率 `K / N`。
    #[must_use]
    pub fn rate(&self) -> f32 {
        self.k as f32 / self.n as f32
    }

    /// 编码：`info` 长度 `K`，返回长度 `N` 的系统码字。
    ///
    /// # Panics
    ///
    /// `info.len() != K` 时 panic。
    #[must_use]
    pub fn encode(&self, info: &[u8]) -> Vec<u8> {
        assert_eq!(info.len(), self.k, "信息位长度必须是 K");
        let z = self.z;
        let kb = self.kb;
        let mut cw = vec![0u8; self.n];
        cw[..self.k].copy_from_slice(info);

        // 前 4 个校验块：先按信息列累积，再解 4×4 校验核。
        let mut a = [vec![0u8; z], vec![0u8; z], vec![0u8; z], vec![0u8; z]];
        for (r, acc) in a.iter_mut().enumerate() {
            for &(c, s) in &self.rows[r] {
                if c < kb {
                    xor_shift(acc, &cw[c * z..(c + 1) * z], s);
                }
            }
        }
        let core = self.solve_core(&a);
        for (i, block) in core.iter().enumerate() {
            let start = (kb + i) * z;
            cw[start..start + z].copy_from_slice(block);
        }

        // 其余校验块：每行一个单位校验列，按行回代。
        for r in 4..self.bg.rows() {
            let mut p = vec![0u8; z];
            let mut identity = false;
            for &(c, s) in &self.rows[r] {
                if c == kb + r {
                    identity = true;
                    continue;
                }
                assert!(
                    c < kb + r,
                    "BG 行 {r} 引用了尚未计算的校验块 {c}，违反下三角结构"
                );
                xor_shift(&mut p, &cw[c * z..(c + 1) * z], s);
            }
            assert!(identity, "BG 行 {r} 缺少单位校验列");
            let start = (kb + r) * z;
            cw[start..start + z].copy_from_slice(&p);
        }
        cw
    }

    fn solve_core(&self, a: &[Vec<u8>; 4]) -> [Vec<u8>; 4] {
        let z = self.z;
        let sum = {
            let mut s = a[0].clone();
            for block in &a[1..] {
                for (dst, src) in s.iter_mut().zip(block) {
                    *dst ^= *src;
                }
            }
            s
        };
        let bg1_special = self.bg == BaseGraph::Bg1 && self.i_ls == 6;
        let bg2_special = self.bg == BaseGraph::Bg2 && (self.i_ls == 3 || self.i_ls == 7);
        let p0 = match self.bg {
            BaseGraph::Bg1 => {
                if bg1_special {
                    // BG1 的 lifting 集 6：行 1 有 105 的额外移位。
                    shift(&sum, neg_shift(105, z))
                } else {
                    sum
                }
            }
            BaseGraph::Bg2 => {
                if bg2_special {
                    sum
                } else {
                    shift(&sum, u16::try_from(z - 1).expect("z 在 384 以内"))
                }
            }
        };
        let mut p1 = a[0].clone();
        let p1_shift = if bg1_special {
            0
        } else if bg2_special {
            1
        } else {
            u32::from(self.bg == BaseGraph::Bg1)
        };
        if p1_shift == 0 {
            xor_into(&mut p1, &p0);
        } else {
            xor_shift(&mut p1, &p0, 1);
        }
        let mut p2 = a[1].clone();
        xor_into(&mut p2, &p1);
        if self.bg == BaseGraph::Bg1 {
            if bg1_special {
                xor_shift(&mut p2, &p0, 105);
            } else {
                xor_into(&mut p2, &p0);
            }
        }
        let p3 = if self.bg == BaseGraph::Bg1 {
            let mut p3 = a[2].clone();
            xor_into(&mut p3, &p2);
            p3
        } else {
            let mut p3 = a[3].clone();
            if bg2_special {
                xor_shift(&mut p3, &p0, 1);
            } else {
                xor_into(&mut p3, &p0);
            }
            p3
        };
        [p0, p1, p2, p3]
    }

    /// 校验：对完整码字逐行验证 `H · c = 0`。
    ///
    /// # Panics
    ///
    /// `cw.len() != N` 时 panic。
    #[must_use]
    pub fn syndrome_ok(&self, cw: &[u8]) -> bool {
        assert_eq!(cw.len(), self.n);
        let mut acc = vec![0u8; self.z];
        self.syndrome_ok_with(cw, &mut acc)
    }

    fn syndrome_ok_with(&self, cw: &[u8], acc: &mut [u8]) -> bool {
        let z = self.z;
        for row in &self.rows {
            acc.fill(0);
            for &(c, s) in row {
                xor_shift(acc, &cw[c * z..(c + 1) * z], s);
            }
            if acc.iter().any(|&b| b != 0) {
                return false;
            }
        }
        true
    }

    /// 浮点分层归一化 min-sum 解码，闭集到 `N` 比特。
    ///
    /// # Panics
    ///
    /// `llr.len() != N` 时 panic。
    #[must_use]
    pub fn decode_f32(&self, llr: &[f32], iters: usize) -> DecodeResult {
        const ALPHA: f32 = 0.8;
        assert_eq!(llr.len(), self.n);
        let z = self.z;
        let mut post = llr.to_vec();
        let mut msgs: Vec<Vec<f32>> = self
            .rows
            .iter()
            .map(|row| vec![0.0f32; row.len() * z])
            .collect();
        let mut bits = vec![0u8; self.n];
        let mut used = iters;
        let mut converged = false;

        // 工作区提到循环外：每行每轮不再分配。
        let mut min1 = vec![f32::INFINITY; z];
        let mut min2 = vec![f32::INFINITY; z];
        let mut idx1 = vec![0usize; z];
        let mut negatives = vec![0usize; z];
        let mut sign_all = vec![1.0f32; z];
        let mut acc = vec![0u8; z];

        for it in 0..iters {
            for r in 0..self.rows.len() {
                let row = &self.rows[r];
                min1.fill(f32::INFINITY);
                min2.fill(f32::INFINITY);
                idx1.fill(0);
                negatives.fill(0);

                {
                    let mrow = &msgs[r];
                    for (e, &(c, s)) in row.iter().enumerate() {
                        let base = c * z;
                        let s = usize::from(s) % z;
                        let mut v = base + s;
                        // 该块的循环移位：消息边连到变量 (base + (k + s) % z)。
                        for k in 0..z {
                            let ext = post[v] - mrow[e * z + k];
                            if ext < 0.0 {
                                negatives[k] += 1;
                            }
                            let mag = ext.abs();
                            if mag < min1[k] {
                                min2[k] = min1[k];
                                min1[k] = mag;
                                idx1[k] = e;
                            } else if mag < min2[k] {
                                min2[k] = mag;
                            }
                            v += 1;
                            if v == base + z {
                                v = base;
                            }
                        }
                    }
                }

                for k in 0..z {
                    sign_all[k] = if negatives[k] % 2 == 1 { -1.0 } else { 1.0 };
                }

                let mrow = &mut msgs[r];
                for (e, &(c, s)) in row.iter().enumerate() {
                    let base = c * z;
                    let s = usize::from(s) % z;
                    let mut v = base + s;
                    for k in 0..z {
                        let slot = e * z + k;
                        let old = mrow[slot];
                        let ext = post[v] - old;
                        let sign_ext = if ext < 0.0 { -1.0 } else { 1.0 };
                        let mag = if idx1[k] == e { min2[k] } else { min1[k] };
                        let new = ALPHA * sign_all[k] * sign_ext * mag;
                        post[v] += new - old;
                        mrow[slot] = new;
                        v += 1;
                        if v == base + z {
                            v = base;
                        }
                    }
                }
            }

            for v in 0..self.n {
                bits[v] = u8::from(post[v] < 0.0);
            }
            if self.syndrome_ok_with(&bits, &mut acc) {
                used = it + 1;
                converged = true;
                break;
            }
        }

        DecodeResult {
            bits,
            iterations: used,
            converged,
        }
    }

    /// 定点分层 min-sum 解码：i16 后验、i8 消息、无归一化因子。
    ///
    /// 这是 AVX2 16 路 i8 内核的逐位参考实现；后验夹在 ±2048、消息夹在 ±127。
    ///
    /// # Panics
    ///
    /// `llr.len() != N` 时 panic。
    #[must_use]
    pub fn decode_i8(&self, llr: &[i8], iters: usize) -> DecodeResult {
        assert_eq!(llr.len(), self.n);
        let z = self.z;
        let mut post: Vec<i16> = llr.iter().map(|&v| i16::from(v)).collect();
        let mut msgs: Vec<Vec<i8>> = self
            .rows
            .iter()
            .map(|row| vec![0i8; row.len() * z])
            .collect();
        let mut bits = vec![0u8; self.n];
        let mut used = iters;
        let mut converged = false;

        let mut min1 = vec![i16::MAX; z];
        let mut min2 = vec![i16::MAX; z];
        let mut idx1 = vec![0usize; z];
        let mut negatives = vec![0usize; z];
        let mut acc = vec![0u8; z];

        for it in 0..iters {
            for r in 0..self.rows.len() {
                let row = &self.rows[r];
                min1.fill(i16::MAX);
                min2.fill(i16::MAX);
                idx1.fill(0);
                negatives.fill(0);

                {
                    let mrow = &msgs[r];
                    for (e, &(c, s)) in row.iter().enumerate() {
                        let base = c * z;
                        let s = usize::from(s) % z;
                        let mut v = base + s;
                        for k in 0..z {
                            let ext = post[v] - i16::from(mrow[e * z + k]);
                            if ext < 0 {
                                negatives[k] += 1;
                            }
                            let mag = ext.abs();
                            if mag < min1[k] {
                                min2[k] = min1[k];
                                min1[k] = mag;
                                idx1[k] = e;
                            } else if mag < min2[k] {
                                min2[k] = mag;
                            }
                            v += 1;
                            if v == base + z {
                                v = base;
                            }
                        }
                    }
                }

                let mrow = &mut msgs[r];
                for (e, &(c, s)) in row.iter().enumerate() {
                    let base = c * z;
                    let s = usize::from(s) % z;
                    let mut v = base + s;
                    for k in 0..z {
                        let slot = e * z + k;
                        let old = i16::from(mrow[slot]);
                        let ext = post[v] - old;
                        let sign_ext: i16 = if ext < 0 { -1 } else { 1 };
                        let sign_all: i16 = if negatives[k] % 2 == 1 { -1 } else { 1 };
                        let mag = if idx1[k] == e { min2[k] } else { min1[k] };
                        // 0.8 归一化，与 AVX2 的 pmulhrsw 常数一致。
                        let scaled = (i32::from(mag) * 26_214 + 16_384) >> 15;
                        let new = (sign_all * sign_ext * i16::try_from(scaled).expect("scaled"))
                            .clamp(-127, 127);
                        #[allow(clippy::cast_possible_truncation)]
                        {
                            mrow[slot] = new as i8;
                        }
                        post[v] = (post[v] - old + new).clamp(-2048, 2048);
                        v += 1;
                        if v == base + z {
                            v = base;
                        }
                    }
                }
            }

            for v in 0..self.n {
                bits[v] = u8::from(post[v] < 0);
            }
            if self.syndrome_ok_with(&bits, &mut acc) {
                used = it + 1;
                converged = true;
                break;
            }
        }

        DecodeResult {
            bits,
            iterations: used,
            converged,
        }
    }

    /// 38.212 5.4.2.1 的 LBRM 换算。
    ///
    /// `i_lbrm=false` 时用完整缓冲 `N`；否则
    /// `N_ref = floor(TBS_LBRM / (C * 2/3))`，`Ncb = min(N, N_ref)`。
    /// `TBS_LBRM` 由 38.214 的高层假定给出，不由本函数从 PRB/MCS 反推。
    ///
    /// # Panics
    ///
    /// `c == 0` 或 `i_lbrm=true` 且 `tbs_lbrm == 0` 时 panic。
    #[must_use]
    pub fn lbrm_ncb(&self, c: usize, tbs_lbrm: usize, i_lbrm: bool) -> LbrmNcb {
        assert!(c > 0, "C 必须为正");
        assert!(!i_lbrm || tbs_lbrm > 0, "开启 LBRM 时 TBS_LBRM 必须为正");
        let n = self.n - 2 * self.z;
        let n_ref = if tbs_lbrm == 0 {
            0
        } else {
            tbs_lbrm.saturating_mul(3) / (2 * c)
        };
        let n_cb = if i_lbrm { n.min(n_ref) } else { n };
        LbrmNcb { n, n_ref, n_cb }
    }

    /// 38.212 5.4.2 速率匹配的简化入口：`filler=0`、`Ncb=N-2Z`。
    ///
    /// 没有 filler 跳过与 limited buffer 时用这个；需要时用
    /// [`Self::rate_match_limited`]。
    ///
    /// # Panics
    ///
    /// `cw.len() != N`、`rv > 3`、`Qm` 不在 {1,2,4,6,8} 或
    /// `out_len % Qm != 0` 时 panic。
    #[must_use]
    pub fn rate_match(&self, cw: &[u8], out_len: usize, rv: usize, qm: usize) -> Vec<u8> {
        self.rate_match_limited(cw, 0, out_len, rv, qm, self.n - 2 * self.z)
    }

    /// 带 filler 跳过与 limited buffer 的速率匹配。
    ///
    /// `filler` 是码块**末尾**已知为 0 的 filler 位数（来自码块分段）；
    /// `ncb` 是循环缓冲可用长度，调用方按 38.212 的 `Ncb` 传入，上限
    /// `N-2Z`。选取时跳过 filler 和超出 `ncb` 的位置。
    ///
    /// # Panics
    ///
    /// 参数非法、`ncb` 超出 `N-2Z`、或缓冲里没有可传比特时 panic。
    #[must_use]
    pub fn rate_match_limited(
        &self,
        cw: &[u8],
        filler: usize,
        out_len: usize,
        rv: usize,
        qm: usize,
        ncb: usize,
    ) -> Vec<u8> {
        assert_eq!(cw.len(), self.n);
        assert!(filler <= self.k, "filler 不能超过 K");
        assert!(ncb > 0 && ncb <= self.n - 2 * self.z, "Ncb 超出可用缓冲");
        assert!(rv <= 3, "rv 只有 0..3");
        assert!(matches!(qm, 1 | 2 | 4 | 6 | 8), "Qm 不支持 {qm}");
        assert_eq!(out_len % qm, 0, "E 必须是 Qm 的整数倍");

        let indices = self.selection_indices(filler, out_len, rv, ncb);
        let selected: Vec<u8> = indices.iter().map(|&i| cw[i]).collect();
        let cols = out_len / qm;
        let mut out = vec![0u8; out_len];
        for i in 0..qm {
            for j in 0..cols {
                out[i + qm * j] = selected[i * cols + j];
            }
        }
        out
    }

    /// 与 [`Self::rate_match_limited`] 对应的软解速率匹配。
    ///
    /// filler 位置直接置为 `+1e6`（已知 0），打孔位置保持 0（擦除），
    /// 重复位置 LLR 相加。
    ///
    /// # Panics
    ///
    /// 参数非法或 `llr.len() != out_len` 时 panic。
    #[must_use]
    pub fn rate_dematch_limited(
        &self,
        llr: &[f32],
        out_len: usize,
        rv: usize,
        qm: usize,
        ncb: usize,
        filler: usize,
    ) -> Vec<f32> {
        assert_eq!(llr.len(), out_len, "LLR 长度必须等于 E");
        assert!(filler <= self.k, "filler 不能超过 K");
        assert!(ncb > 0 && ncb <= self.n - 2 * self.z, "Ncb 超出可用缓冲");
        assert!(rv <= 3, "rv 只有 0..3");
        assert!(matches!(qm, 1 | 2 | 4 | 6 | 8), "Qm 不支持 {qm}");
        assert_eq!(out_len % qm, 0, "E 必须是 Qm 的整数倍");

        let cols = out_len / qm;
        let mut selected = vec![0.0f32; out_len];
        for i in 0..qm {
            for j in 0..cols {
                selected[i * cols + j] = llr[i + qm * j];
            }
        }
        let indices = self.selection_indices(filler, out_len, rv, ncb);
        let mut full = vec![0.0f32; self.n];
        for (&index, &value) in indices.iter().zip(&selected) {
            full[index] += value;
        }
        let filler_start = self.k - filler;
        for value in full.iter_mut().take(self.k).skip(filler_start) {
            *value = 1.0e6;
        }
        full
    }

    /// 循环缓冲里实际被选取的码字下标，已跳过 filler 和 `Ncb` 之外的位置。
    fn selection_indices(
        &self,
        filler: usize,
        out_len: usize,
        rv: usize,
        ncb: usize,
    ) -> Vec<usize> {
        let start = 2 * self.z;
        let filler_start = self.k - filler;
        let n = self.n - start;
        let offset = match self.bg {
            BaseGraph::Bg1 => [0, 17, 33, 56][rv],
            BaseGraph::Bg2 => [0, 13, 25, 43][rv],
        };
        // 38.212 表 5.4.2.1-2：k0 = floor(offset * Ncb / N) * Z。
        // N 是打孔后的码字长度（BG1 66Z、BG2 50Z），不是完整码字 N。
        let k0 = (offset * ncb / n) * self.z;
        // 系统位区间 [0,K)：filler 在末尾；校验位区间 [K,N) 都可传。
        let eligible = (start..start + ncb)
            .filter(|&i| i < filler_start || i >= self.k)
            .count();
        assert!(eligible > 0, "缓冲里没有可传比特（filler 占满 Ncb）");
        let mut out = Vec::with_capacity(out_len);
        let mut step = 0usize;
        while out.len() < out_len {
            let index = (k0 + step) % ncb + start;
            if index < filler_start || index >= self.k {
                out.push(index);
            }
            step += 1;
        }
        out
    }

    /// 38.212 5.4.2 的软解速率匹配逆操作。
    ///
    /// 输入是 `E` 个 bit LLR（正数判 0），输出长度 `N`：前 `2Z` 打孔位置填 0（
    /// 擦除），重复到同一循环缓冲位置时 LLR 相加。
    ///
    /// # Panics
    ///
    /// `llr.len() != out_len`、`rv > 3`、`Qm` 非法或 `out_len % Qm != 0` 时 panic。
    #[must_use]
    pub fn rate_dematch(&self, llr: &[f32], out_len: usize, rv: usize, qm: usize) -> Vec<f32> {
        self.rate_dematch_limited(llr, out_len, rv, qm, self.n - 2 * self.z, 0)
    }
}

/// 在 lifting 表里找 `z`，返回 `(i_ls, 表内下标)`。
#[must_use]
pub fn find_lifting(z: usize) -> Option<(usize, usize)> {
    LIFTING_SETS.iter().enumerate().find_map(|(i_ls, set)| {
        set.iter()
            .position(|&v| usize::from(v) == z)
            .map(|idx| (i_ls, idx))
    })
}

/// 按 38.212 选 lifting：返回满足 `Kb * Z >= k` 的最小 Z。
///
/// # Panics
///
/// `k` 超过该基图最大信息位时 panic。
#[must_use]
pub fn select_lifting(bg: BaseGraph, k: usize) -> (usize, usize) {
    select_lifting_kb(bg, k, bg.kb())
}

/// 指定 `Kb` 时选 lifting：返回满足 `Kb * Z >= k` 的最小 Z。
///
/// # Panics
///
/// `Kb` 非法或 `k` 超过 `Kb * 384` 时 panic。
#[must_use]
pub fn select_lifting_kb(bg: BaseGraph, k: usize, kb: usize) -> (usize, usize) {
    assert!(kb > 0 && kb <= bg.kb(), "Kb={kb} 非法");
    let max = kb * 384;
    assert!(k <= max, "k={k} 超过 Kb={kb} 的最大 K={max}");
    let mut best = (usize::MAX, 0usize);
    for (i_ls, set) in LIFTING_SETS.iter().enumerate() {
        for &z in *set {
            let z = usize::from(z);
            if kb * z >= k && z < best.0 {
                best = (z, i_ls);
            }
        }
    }
    best
}

fn shift(src: &[u8], s: u16) -> Vec<u8> {
    let z = src.len();
    let s = usize::from(s) % z;
    let mut j = s;
    (0..z)
        .map(|_| {
            let b = src[j];
            j += 1;
            if j == z {
                j = 0;
            }
            b
        })
        .collect()
}

/// 反向循环移位量：`S_{-s}`。
fn neg_shift(s: u16, z: usize) -> u16 {
    let s = usize::from(s) % z;
    u16::try_from((z - s) % z).expect("z 在 384 以内")
}

fn xor_into(dst: &mut [u8], src: &[u8]) {
    for (d, s) in dst.iter_mut().zip(src) {
        *d ^= *s;
    }
}

fn xor_shift(dst: &mut [u8], src: &[u8], s: u16) {
    let z = src.len();
    let s = usize::from(s) % z;
    let mut j = s;
    for d in dst.iter_mut() {
        *d ^= src[j];
        j += 1;
        if j == z {
            j = 0;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn info(k: usize) -> Vec<u8> {
        (0..k).map(|i| u8::from((i * 7 + 3) % 5 < 2)).collect()
    }

    #[test]
    fn lifting_table_has_51_values() {
        let count: usize = LIFTING_SETS.iter().map(|s| s.len()).sum();
        assert_eq!(count, 51);
        for z in [2usize, 3, 5, 7, 9, 11, 13, 15, 208, 240, 320, 384] {
            assert!(find_lifting(z).is_some(), "缺少 lifting {z}");
        }
    }

    #[test]
    fn encode_syndrome_all_lifting_sets() {
        for bg in [BaseGraph::Bg1, BaseGraph::Bg2] {
            for (i_ls, set) in LIFTING_SETS.iter().enumerate() {
                let z = usize::from(*set.last().unwrap());
                let code = NrCode::new(bg, z);
                let cw = code.encode(&info(code.k()));
                assert!(
                    code.syndrome_ok(&cw),
                    "{bg:?} i_ls={i_ls} z={z} 编码后校验失败"
                );
                assert_eq!(&cw[..code.k()], &info(code.k())[..]);
            }
        }
    }

    #[test]
    fn special_cores_syndrome() {
        for (bg, z) in [
            (BaseGraph::Bg1, 208usize),
            (BaseGraph::Bg2, 56),
            (BaseGraph::Bg2, 120),
        ] {
            let code = NrCode::new(bg, z);
            let cw = code.encode(&info(code.k()));
            assert!(code.syndrome_ok(&cw), "{bg:?} z={z} 特殊核校验失败");
        }
    }

    #[test]
    fn encode_decode_clean_all_special_cores() {
        for (bg, z) in [
            (BaseGraph::Bg1, 384usize),
            (BaseGraph::Bg1, 208),
            (BaseGraph::Bg2, 384),
            (BaseGraph::Bg2, 56),
            (BaseGraph::Bg2, 120),
        ] {
            let code = NrCode::new(bg, z);
            let info_bits = info(code.k());
            let cw = code.encode(&info_bits);
            let llr: Vec<f32> = cw
                .iter()
                .map(|&b| if b == 0 { 6.0 } else { -6.0 })
                .collect();
            let out = code.decode_f32(&llr, 20);
            assert!(out.converged, "{bg:?} z={z} 干净码字未收敛");
            assert_eq!(&out.bits[..code.k()], &info_bits[..], "{bg:?} z={z} 信息位错");
        }
    }

    #[test]
    fn reference_vectors_bit_exact() {
        // 由 tools/gen_ref_vectors.py 用 py3gpp 生成；py3gpp 内部 Sionna 与
        // Thangaraj 两条实现必须先互相一致，才写出向量。
        let vectors = [
            include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/../../data/nr/vectors/bg1_z384.txt"
            )),
            include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/../../data/nr/vectors/bg1_z208.txt"
            )),
            include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/../../data/nr/vectors/bg2_z384.txt"
            )),
            include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/../../data/nr/vectors/bg2_z120.txt"
            )),
        ];
        for text in vectors {
            let mut bg = None;
            let mut z = 0usize;
            let mut info = Vec::new();
            let mut cw = Vec::new();
            for line in text.lines() {
                let Some((key, value)) = line.split_once('=') else {
                    continue;
                };
                match key {
                    "bg" => bg = Some(if value == "1" { BaseGraph::Bg1 } else { BaseGraph::Bg2 }),
                    "z" => z = value.parse().unwrap(),
                    "info" => info = value.bytes().map(|b| u8::from(b == b'1')).collect(),
                    "cw" => cw = value.bytes().map(|b| u8::from(b == b'1')).collect(),
                    _ => {}
                }
            }
            let bg = bg.expect("向量缺 bg");
            let code = NrCode::new(bg, z);
            assert_eq!(info.len(), code.k(), "向量 K 不匹配");
            assert_eq!(cw.len(), code.n(), "向量 N 不匹配");
            let ours = code.encode(&info);
            let diffs: Vec<usize> = (0..cw.len()).filter(|&i| ours[i] != cw[i]).collect();
            assert!(
                diffs.is_empty(),
                "{bg:?} z={z}: {} 位不一致，前几个 {:?}（期望 {:?}，实际 {:?}）",
                diffs.len(),
                &diffs[..diffs.len().min(8)],
                diffs.iter().take(8).map(|&i| cw[i]).collect::<Vec<_>>(),
                diffs.iter().take(8).map(|&i| ours[i]).collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn reference_bg2_small_kb_bit_exact() {
        // py3gpp 0.6.0 的 nrLDPCEncode 对 Kb<10 直接维度报错（Zc 固定按 K/10
        // 算）；这里用 Sionna bg2.csv 建 H 后做通用 GF(2) 消元，属于独立编码
        // 路径，不是 py3gpp 编码器输出。生成脚本见 tools/gen_p1_vectors.py。
        let text = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../data/nr/vectors/bg2_kb_small.txt"
        ));
        let mut lines = text.lines();
        let mut cases = 0usize;
        while let Some(header) = lines.next() {
            let Some(rest) = header.strip_prefix("case ") else {
                continue;
            };
            let mut z = 0usize;
            let mut kb = 0usize;
            let mut expected_k = 0usize;
            let mut expected_n = 0usize;
            for kv in rest.split(' ') {
                let Some((k, v)) = kv.split_once('=') else {
                    continue;
                };
                let v: usize = v.parse().unwrap();
                match k {
                    "z" => z = v,
                    "kb" => kb = v,
                    "K" => expected_k = v,
                    "N" => expected_n = v,
                    _ => {}
                }
            }
            let info: Vec<u8> = lines
                .next()
                .expect("缺 info 行")
                .strip_prefix("info=")
                .expect("info 行格式")
                .bytes()
                .map(|b| u8::from(b == b'1'))
                .collect();
            let cw: Vec<u8> = lines
                .next()
                .expect("缺 cw 行")
                .strip_prefix("cw=")
                .expect("cw 行格式")
                .bytes()
                .map(|b| u8::from(b == b'1'))
                .collect();
            let code = NrCode::new_with_kb(BaseGraph::Bg2, z, kb);
            assert_eq!(code.k(), expected_k, "Kb={kb} z={z} K 不匹配");
            assert_eq!(code.n(), expected_n, "Kb={kb} z={z} N 不匹配");
            assert_eq!(info.len(), code.k());
            let ours = code.encode(&info);
            let diffs: Vec<usize> = (0..cw.len()).filter(|&i| ours[i] != cw[i]).collect();
            assert!(
                diffs.is_empty(),
                "BG2 Kb={kb} z={z}: {} 位不一致，前几个 {:?}",
                diffs.len(),
                &diffs[..diffs.len().min(8)]
            );
            cases += 1;
        }
        assert_eq!(cases, 3, "小 Kb 向量条数不对");
    }

    #[test]
    fn reference_rate_match_bit_exact() {
        // 由 tools/gen_ref_vectors.py 用 py3gpp.nrRateMatchLDPC 生成。
        let text = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../data/nr/vectors/rate_match.txt"
        ));
        let mut lines = text.lines();
        let mut cases = 0usize;
        while let Some(header) = lines.next() {
            let Some(rest) = header.strip_prefix("case ") else {
                continue;
            };
            let mut bg = None;
            let mut z = 0usize;
            let mut rv = 0usize;
            let mut qm = 0usize;
            let mut e_len = 0usize;
            for kv in rest.split(' ') {
                let Some((k, v)) = kv.split_once('=') else {
                    continue;
                };
                let v: usize = v.parse().unwrap();
                match k {
                    "bg" => bg = Some(if v == 1 { BaseGraph::Bg1 } else { BaseGraph::Bg2 }),
                    "z" => z = v,
                    "rv" => rv = v,
                    "qm" => qm = v,
                    "E" => e_len = v,
                    _ => {}
                }
            }
            let e_line = lines.next().expect("缺 e 行");
            let expected: Vec<u8> = e_line
                .strip_prefix("e=")
                .expect("e 行格式")
                .bytes()
                .map(|b| u8::from(b == b'1'))
                .collect();
            let code = NrCode::new(bg.expect("缺 bg"), z);
            let cw = code.encode(&info(code.k()));
            let ours = code.rate_match(&cw, e_len, rv, qm);
            let diffs: Vec<usize> = (0..e_len).filter(|&i| ours[i] != expected[i]).collect();
            assert!(
                diffs.is_empty(),
                "rate_match bg={bg:?} z={z} rv={rv} qm={qm} E={e_len}: \
                 {} 位不一致，前几个 {:?}",
                diffs.len(),
                &diffs[..diffs.len().min(8)]
            );
            cases += 1;
        }
        assert_eq!(cases, 8, "速率匹配向量条数不对");
    }

    #[test]
    fn rate_dematch_roundtrip_decodes() {
        let code = NrCode::new(BaseGraph::Bg1, 64);
        let info = info(code.k());
        let cw = code.encode(&info);
        let e_len = 1500usize;
        let matched = code.rate_match(&cw, e_len, 0, 2);
        let llr: Vec<f32> = matched
            .iter()
            .map(|&b| if b == 0 { 8.0 } else { -8.0 })
            .collect();
        let full = code.rate_dematch(&llr, e_len, 0, 2);
        assert_eq!(full.len(), code.n());
        assert_eq!(full[..2 * code.z()], vec![0.0; 2 * code.z()]);
        let out = code.decode_f32(&full, 30);
        assert!(out.converged);
        assert_eq!(&out.bits[..code.k()], &info[..]);
    }

    #[test]
    fn lbrm_ncb_hand_values_and_boundaries() {
        let code = NrCode::new(BaseGraph::Bg1, 384);
        assert_eq!(code.n() - 2 * code.z(), 66 * 384);

        // C=2, TBS_LBRM=30000：N_ref=floor(90000/4)=22500，未超过 N。
        let a = code.lbrm_ncb(2, 30_000, true);
        assert_eq!(a.n, 66 * 384);
        assert_eq!(a.n_ref, 22_500);
        assert_eq!(a.n_cb, 22_500);

        // 关闭 LBRM 时 TBS_LBRM 不参与，仍用 N。
        let b = code.lbrm_ncb(2, 30_000, false);
        assert_eq!(b.n_ref, 22_500);
        assert_eq!(b.n_cb, 66 * 384);

        // 大 TBS 让 min 取 N，且 floor 不能被四舍五入。
        let c = code.lbrm_ncb(2, 100_003, true);
        assert_eq!(c.n_ref, 75_002);
        assert_eq!(c.n_cb, 66 * 384);

        let d = code.lbrm_ncb(2, 100, true);
        assert_eq!(d.n_ref, 75);
        assert_eq!(d.n_cb, 75);
    }

    #[test]
    fn select_lifting_picks_minimum() {
        let (z, _) = select_lifting(BaseGraph::Bg1, 128);
        assert_eq!(z, 6); // 22 * 6 = 132 >= 128
        let (z, _) = select_lifting(BaseGraph::Bg2, 128);
        assert_eq!(z, 13); // 10 * 13 = 130
    }
}
