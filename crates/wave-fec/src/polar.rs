//! 38.212 Polar 码：可靠性序列选位、编码、SC 解码。
//!
//! 当前只做 `n <= 1024` 的母码，不含 5.4.1 的速率匹配与 5.4.1.1 的子块交织；
//! 编码输出是完整 `n` 比特码字。

use crate::crc::{
    append_crc6, append_crc11, append_crc16, append_crc24a, check_crc6, check_crc11, check_crc16,
    check_crc24a,
};
use crate::polar_tables::POLAR_SEQ;

/// 一个 `(n, k)` Polar 码；`k` 是输入 Polar 编码器的位数（含 CRC，不含 PC）。
pub struct PolarCode {
    n: usize,
    k: usize,
    n_pc: usize,
    n_pc_wm: usize,
    iil: bool,
    /// 所有非冻结位置（数据 + PC），按比特索引升序。
    info: Vec<usize>,
    /// 数据位置，按比特索引升序。
    data: Vec<usize>,
    /// PC 位置，按比特索引升序。
    pc: Vec<usize>,
    frozen: Vec<bool>,
    is_pc: Vec<bool>,
}

/// 38.212 5.3.1.2 的 5 级 PC 移位寄存器更新。
fn shift_pc(y: &mut [u8; 5]) {
    let t = y[0];
    y[0] = y[1];
    y[1] = y[2];
    y[2] = y[3];
    y[3] = y[4];
    y[4] = t;
}

/// 一条 SCL 路径。
#[derive(Clone)]
struct Path {
    metric: f32,
    /// 已判决的 `u`，长度 `n`，只填到当前叶子。
    u: Vec<u8>,
    /// PC 编码的 5 级移位寄存器状态。
    y: [u8; 5],
    /// 每层的 alpha LLR。
    alpha: Vec<Vec<f32>>,
    /// 每层的部分和 beta。
    beta: Vec<Vec<u8>>,
    /// 右子树递归前保存的左子树 beta。
    left: Vec<Vec<u8>>,
}

impl Path {
    fn new(llr: &[f32], n: usize) -> Self {
        let levels = n.trailing_zeros() as usize + 1;
        let mut alpha = Vec::with_capacity(levels);
        let mut beta = Vec::with_capacity(levels);
        let mut left = Vec::with_capacity(levels);
        for depth in 0..levels {
            let len = n >> depth;
            alpha.push(vec![0.0f32; len]);
            beta.push(vec![0u8; len]);
            left.push(vec![0u8; len]);
        }
        alpha[0].copy_from_slice(llr);
        Self {
            metric: 0.0,
            u: vec![0u8; n],
            y: [0u8; 5],
            alpha,
            beta,
            left,
        }
    }
}

fn softplus(x: f32) -> f32 {
    if x > 0.0 {
        x + (-x).exp().ln_1p()
    } else {
        x.exp().ln_1p()
    }
}

impl PolarCode {
    /// 按 38.212 可靠性序列构造，无 PC、无输入交织。
    ///
    /// # Panics
    ///
    /// `n` 不是 32..=1024 的 2 的幂，或 `k > n` 时 panic。
    #[must_use]
    pub fn new(k: usize, n: usize) -> Self {
        Self::with_config(k, n, 0, 0, false)
    }

    /// 构造带 `n_pc` 个 PC 位的 Polar 码；`n_pc_wm` 是按最小行重选出的 PC 位数。
    ///
    /// `k` 是输入 Polar 编码器的位数（例如 UCI 的 `A+CRC11`），不含 PC。
    #[must_use]
    pub fn new_pc(k: usize, n: usize, n_pc: usize, n_pc_wm: usize) -> Self {
        Self::with_config(k, n, n_pc, n_pc_wm, false)
    }

    /// 构造带 5.3.1.1 输入交织的 Polar 码，`K <= 164`。
    #[must_use]
    pub fn new_iil(k: usize, n: usize) -> Self {
        Self::with_config(k, n, 0, 0, true)
    }

    /// 构造同时带 PC 和输入交织的 Polar 码。
    #[must_use]
    pub fn new_pc_iil(k: usize, n: usize, n_pc: usize, n_pc_wm: usize) -> Self {
        Self::with_config(k, n, n_pc, n_pc_wm, true)
    }

    fn with_config(k: usize, n: usize, n_pc: usize, n_pc_wm: usize, iil: bool) -> Self {
        assert!(n.is_power_of_two() && (32..=1024).contains(&n), "n={n} 非法");
        assert!(k <= n, "k={k} > n={n}");
        assert!(n_pc <= n - k, "n_pc={n_pc} 放不进 n={n}, k={k}");
        assert!(n_pc_wm <= n_pc, "n_pc_wm={n_pc_wm} > n_pc={n_pc}");
        assert!(!iil || k <= 164, "iil 只支持 K <= 164");
        let order: Vec<usize> = POLAR_SEQ
            .iter()
            .map(|&v| usize::from(v))
            .filter(|&v| v < n)
            .collect();
        assert_eq!(order.len(), n, "可靠性序列过滤后长度不对");

        let total = k + n_pc;
        let qi_reliable = &order[n - total..];
        let mut pc_reliable: Vec<usize> = Vec::with_capacity(n_pc);
        let n_least = n_pc - n_pc_wm;
        pc_reliable.extend_from_slice(&qi_reliable[..n_least]);

        if n_pc_wm > 0 {
            let q_tilde = &qi_reliable[n_pc..];
            let min_weight = q_tilde
                .iter()
                .map(|&j| 1usize << j.count_ones())
                .min()
                .expect("q_tilde 非空");
            // 从最可靠端反向找，保证同权重时选可靠性最高的。
            let mut picked = 0usize;
            for &j in q_tilde.iter().rev() {
                if (1usize << j.count_ones()) == min_weight {
                    pc_reliable.push(j);
                    picked += 1;
                    if picked == n_pc_wm {
                        break;
                    }
                }
            }
            assert_eq!(picked, n_pc_wm, "最小行重位置不足 n_pc_wm");
        }

        pc_reliable.sort_unstable();
        let mut is_pc = vec![false; n];
        for &j in &pc_reliable {
            is_pc[j] = true;
        }
        let mut data: Vec<usize> = qi_reliable
            .iter()
            .copied()
            .filter(|&j| !is_pc[j])
            .collect();
        data.sort_unstable();
        assert_eq!(data.len(), k, "数据位置数不是 K");
        assert_eq!(pc_reliable.len(), n_pc, "PC 位置数不是 n_pc");

        let mut info: Vec<usize> = qi_reliable.to_vec();
        info.sort_unstable();
        let mut frozen = vec![true; n];
        for &i in &info {
            frozen[i] = false;
        }
        Self {
            n,
            k,
            n_pc,
            n_pc_wm,
            iil,
            info,
            data,
            pc: pc_reliable,
            frozen,
            is_pc,
        }
    }

    /// 38.212 6.3.1.3.1 的 UCI PC 参数：`K=18..25` 时 `n_pc=3`，
    /// `E-K+3 > 192` 时 `n_pc_wm=1`，否则 0。
    #[must_use]
    pub fn uci_pc_params(k: usize, e: usize) -> (usize, usize) {
        if (18..=25).contains(&k) {
            (3, usize::from(e.saturating_sub(k) + 3 > 192))
        } else {
            (0, 0)
        }
    }

    /// 码长。
    #[must_use]
    pub fn n(&self) -> usize {
        self.n
    }

    /// 输入 Polar 编码器的信息位数（含 CRC，不含 PC）。
    #[must_use]
    pub fn k(&self) -> usize {
        self.k
    }

    /// PC 位数。
    #[must_use]
    pub fn n_pc(&self) -> usize {
        self.n_pc
    }

    /// 按最小行重选出的 PC 位数。
    #[must_use]
    pub fn n_pc_wm(&self) -> usize {
        self.n_pc_wm
    }

    /// 是否启用 5.3.1.1 输入交织。
    #[must_use]
    pub fn iil(&self) -> bool {
        self.iil
    }

    /// 所有非冻结位置（数据 + PC），升序。
    #[must_use]
    pub fn info_positions(&self) -> &[usize] {
        &self.info
    }

    /// 数据位置，升序，数量等于 `k`。
    #[must_use]
    pub fn data_positions(&self) -> &[usize] {
        &self.data
    }

    /// PC 位置，升序。
    #[must_use]
    pub fn pc_positions(&self) -> &[usize] {
        &self.pc
    }

    fn data_from_u(&self, u: &[u8]) -> Vec<u8> {
        let mut c: Vec<u8> = self.data.iter().map(|&i| u[i] & 1).collect();
        if self.iil {
            c = precode_deinterleave(&c);
        }
        c
    }

    /// 编码：`x = u * G_n`，`G_n = F^{⊗ log2(n)}`。
    ///
    /// 若启用 `iil`，先把 `c` 按 5.3.1.1 交织；若 `n_pc > 0`，按 5.3.1.2
    /// 插入 PC 位。
    ///
    /// # Panics
    ///
    /// `payload.len() != k` 时 panic。
    #[must_use]
    pub fn encode(&self, payload: &[u8]) -> Vec<u8> {
        assert_eq!(payload.len(), self.k);
        let payload = if self.iil {
            precode_interleave(payload)
        } else {
            payload.to_vec()
        };
        let mut x = vec![0u8; self.n];
        let mut y = [0u8; 5];
        let mut k = 0usize;
        for n in 0..self.n {
            shift_pc(&mut y);
            if self.frozen[n] {
                continue;
            }
            if self.is_pc[n] {
                x[n] = y[0];
            } else {
                x[n] = payload[k] & 1;
                k += 1;
                y[0] ^= x[n];
            }
        }
        assert_eq!(k, self.k, "编码消费的数据位数不对");
        let mut step = 1usize;
        while step < self.n {
            for base in (0..self.n).step_by(2 * step) {
                for j in 0..step {
                    x[base + j] ^= x[base + j + step];
                }
            }
            step *= 2;
        }
        x
    }

    /// SC 解码，返回 `k` 个信息位。
    ///
    /// # Panics
    ///
    /// `llr.len() != n` 时 panic。
    #[must_use]
    pub fn decode_sc(&self, llr: &[f32]) -> Vec<u8> {
        assert_eq!(llr.len(), self.n);
        let mut u = vec![0u8; self.n];
        let mut beta = vec![0u8; self.n];
        let mut y = [0u8; 5];
        self.sc_node(0, self.n, llr, &mut u, &mut beta, &mut y);
        self.data_from_u(&u)
    }

    /// 38.212 5.4.1 速率匹配：32 子块交织 + 循环缓冲选择。
    ///
    /// `E >= N` 时重复；`E < N` 时按 `K/E <= 7/16` 选打孔（取尾部），
    /// 否则选缩短（取头部）。不含 5.4.1.3 的码字级三角交织（仅上行使用）。
    ///
    /// # Panics
    ///
    /// `cw.len() != n` 时 panic。
    #[must_use]
    pub fn rate_match(&self, cw: &[u8], e_len: usize) -> Vec<u8> {
        assert_eq!(cw.len(), self.n);
        let y = subblock_interleave(cw);
        let mut out = vec![0u8; e_len];
        if e_len >= self.n {
            for (k, b) in out.iter_mut().enumerate() {
                *b = y[k % self.n];
            }
        } else if self.k * 16 <= 7 * e_len {
            // 打孔：丢掉最前面的 N-E 位。
            out.copy_from_slice(&y[self.n - e_len..]);
        } else {
            // 缩短：丢掉最后面的 N-E 位。
            out.copy_from_slice(&y[..e_len]);
        }
        out
    }

    /// 速率匹配的逆：把 `E` 个 LLR 还原到 `N` 个母码 LLR。
    ///
    /// 打孔位置填 0（未知），缩短位置填 `+30`（确定为 0），重复位置累加。
    ///
    /// # Panics
    ///
    /// `llr.len() != e_len` 时 panic。
    #[must_use]
    pub fn rate_recover(&self, llr: &[f32], e_len: usize) -> Vec<f32> {
        assert_eq!(llr.len(), e_len);
        let n = self.n;
        let mut y = vec![0.0f32; n];
        if e_len >= n {
            for (k, &v) in llr.iter().enumerate() {
                y[k % n] += v;
            }
        } else if self.k * 16 <= 7 * e_len {
            y[n - e_len..].copy_from_slice(llr);
        } else {
            y[..e_len].copy_from_slice(llr);
            for v in &mut y[e_len..] {
                *v = 30.0;
            }
        }

        let block = n / 32;
        let mut d = vec![0.0f32; n];
        for (i, &v) in y.iter().enumerate() {
            let sub = 32 * i / n;
            d[SUBBLOCK_PERM[sub] * block + i % block] = v;
        }
        d
    }

    /// 38.212 5.4.1.3 的上行码字级三角交织，叠加在 [`Self::rate_match`] 之后。
    #[must_use]
    pub fn rate_match_bil(&self, cw: &[u8], e_len: usize) -> Vec<u8> {
        triangular_interleave_bits(&self.rate_match(cw, e_len))
    }

    /// 三角交织 + 速率匹配逆操作。
    #[must_use]
    pub fn rate_recover_bil(&self, llr: &[f32], e_len: usize) -> Vec<f32> {
        assert_eq!(llr.len(), e_len);
        let e = triangular_deinterleave_f32(llr);
        self.rate_recover(&e, e_len)
    }

    
fn scl_node(
        &self,
        offset: usize,
        size: usize,
        depth: usize,
        paths: &mut Vec<Path>,
        list_size: usize,
    ) {
        // Fast-SCL 的 rate-0 节点：整个子树全是冻结位，直接置 0。
        // 路径度量仍需累加每个叶子的软判决代价，这里用零 beta 的
        // F/G 递推精确求和，避免逐叶递归。
        if size > 1 && self.frozen[offset..offset + size].iter().all(|&f| f) {
            for path in paths.iter_mut() {
                path.metric += frozen_subtree_metric(&path.alpha[depth][..size]);
                path.u[offset..offset + size].fill(0);
                path.beta[depth][..size].fill(0);
                for _ in 0..size {
                    shift_pc(&mut path.y);
                }
            }
            return;
        }
        if size == 1 {
            let mut candidates = Vec::with_capacity(paths.len() * 2);
            for mut path in paths.drain(..) {
                let a = path.alpha[depth][0];
                shift_pc(&mut path.y);
                if self.frozen[offset] {
                    let mut p = path;
                    p.metric += softplus(-a);
                    p.u[offset] = 0;
                    p.beta[depth][0] = 0;
                    candidates.push(p);
                } else if self.is_pc[offset] {
                    let mut p = path;
                    let bit = p.y[0];
                    p.metric += if bit == 1 { softplus(a) } else { softplus(-a) };
                    p.u[offset] = bit;
                    p.beta[depth][0] = bit;
                    candidates.push(p);
                } else {
                    let mut p0 = path.clone();
                    p0.metric += softplus(-a);
                    p0.u[offset] = 0;
                    p0.beta[depth][0] = 0;
                    candidates.push(p0);

                    let mut p1 = path;
                    p1.metric += softplus(a);
                    p1.u[offset] = 1;
                    p1.beta[depth][0] = 1;
                    p1.y[0] ^= 1;
                    candidates.push(p1);
                }
            }
            candidates.sort_by(|a, b| a.metric.total_cmp(&b.metric));
            candidates.truncate(list_size);
            *paths = candidates;
            return;
        }

        let half = size / 2;
        for path in paths.iter_mut() {
            for i in 0..half {
                path.alpha[depth + 1][i] =
                    f_op(path.alpha[depth][i], path.alpha[depth][i + half]);
            }
        }
        self.scl_node(offset, half, depth + 1, paths, list_size);

        for path in paths.iter_mut() {
            path.left[depth + 1][..half]
                .copy_from_slice(&path.beta[depth + 1][..half]);
            for i in 0..half {
                let a = path.alpha[depth][i];
                let b = path.alpha[depth][i + half];
                let left_bit = path.left[depth + 1][i];
                path.alpha[depth + 1][i] = b + (1.0 - 2.0 * f32::from(left_bit)) * a;
            }
        }
        self.scl_node(offset + half, half, depth + 1, paths, list_size);

        for path in paths.iter_mut() {
            for i in 0..half {
                path.beta[depth][i] = path.left[depth + 1][i] ^ path.beta[depth + 1][i];
                // SC 合并后右半保持右子树 beta，父节点的 g 运算会读整段。
                path.beta[depth][half + i] = path.beta[depth + 1][i];
            }
        }
    }

    fn scl_paths(&self, llr: &[f32], list_size: usize) -> Vec<Path> {
        assert_eq!(llr.len(), self.n);
        assert!(list_size >= 1, "SCL 列表长度必须 >= 1");
        let mut paths = vec![Path::new(llr, self.n)];
        self.scl_node(0, self.n, 0, &mut paths, list_size);
        paths.sort_by(|a, b| a.metric.total_cmp(&b.metric));
        paths
    }

    /// SCL 解码，返回列表里路径度量最好的 `k` 个信息位。
    ///
    /// `list_size = 1` 时与 [`Self::decode_sc`] 逐位一致。
    ///
    /// # Panics
    ///
    /// `llr.len() != n` 或 `list_size == 0` 时 panic。
    #[must_use]
    pub fn decode_scl(&self, llr: &[f32], list_size: usize) -> Vec<u8> {
        let paths = self.scl_paths(llr, list_size);
        let best = paths.first().expect("至少一条路径");
        self.data_from_u(&best.u)
    }

    /// 编码 `k-24` 个信息位：先追加 CRC24A，再做 Polar 编码。
    ///
    /// # Panics
    ///
    /// `payload.len() != k - 24` 或 `k < 24` 时 panic。
    #[must_use]
    pub fn encode_crc24(&self, payload: &[u8]) -> Vec<u8> {
        assert!(self.k >= 24, "k={} 不足 24 位 CRC", self.k);
        assert_eq!(payload.len(), self.k - 24, "payload 长度必须是 k-24");
        self.encode(&append_crc24a(payload))
    }

    /// CA-SCL：按路径度量从小到大找第一条 CRC24A 通过的路径。
    ///
    /// 返回 `k-24` 个信息位；没有路径通过 CRC 时返回 `None`。
    ///
    /// # Panics
    ///
    /// `k < 24`、`llr.len() != n` 或 `list_size == 0` 时 panic。
    #[must_use]
    pub fn decode_scl_crc24(&self, llr: &[f32], list_size: usize) -> Option<Vec<u8>> {
        assert!(self.k >= 24, "k={} 不足 24 位 CRC", self.k);
        let paths = self.scl_paths(llr, list_size);
        for path in paths {
            let framed = self.data_from_u(&path.u);
            if check_crc24a(&framed) {
                return Some(framed[..self.k - 24].to_vec());
            }
        }
        None
    }

    /// 编码 `k-11` 个信息位：先追加 CRC11，再做 Polar 编码。
    ///
    /// # Panics
    ///
    /// `payload.len() != k - 11` 或 `k < 11` 时 panic。
    #[must_use]
    pub fn encode_crc11(&self, payload: &[u8]) -> Vec<u8> {
        assert!(self.k >= 11, "k={} 不足 11 位 CRC", self.k);
        assert_eq!(payload.len(), self.k - 11, "payload 长度必须是 k-11");
        self.encode(&append_crc11(payload))
    }

    /// CA-SCL，CRC11 版本。
    ///
    /// # Panics
    ///
    /// `k < 11`、`llr.len() != n` 或 `list_size == 0` 时 panic。
    #[must_use]
    pub fn decode_scl_crc11(&self, llr: &[f32], list_size: usize) -> Option<Vec<u8>> {
        assert!(self.k >= 11, "k={} 不足 11 位 CRC", self.k);
        let paths = self.scl_paths(llr, list_size);
        for path in paths {
            let framed = self.data_from_u(&path.u);
            if check_crc11(&framed) {
                return Some(framed[..self.k - 11].to_vec());
            }
        }
        None
    }

    /// 编码 `k-6` 个信息位：先追加 CRC6，再做 Polar 编码（38.212 5.1）。
    ///
    /// # Panics
    ///
    /// `payload.len() != k - 6` 或 `k < 6` 时 panic。
    #[must_use]
    pub fn encode_crc6(&self, payload: &[u8]) -> Vec<u8> {
        assert!(self.k >= 6, "k={} 不足 6 位 CRC", self.k);
        assert_eq!(payload.len(), self.k - 6, "payload 长度必须是 k-6");
        self.encode(&append_crc6(payload))
    }

    /// CA-SCL，CRC6 版本。
    ///
    /// # Panics
    ///
    /// `k < 6`、`llr.len() != n` 或 `list_size == 0` 时 panic。
    #[must_use]
    pub fn decode_scl_crc6(&self, llr: &[f32], list_size: usize) -> Option<Vec<u8>> {
        assert!(self.k >= 6, "k={} 不足 6 位 CRC", self.k);
        let paths = self.scl_paths(llr, list_size);
        for path in paths {
            let framed = self.data_from_u(&path.u);
            if check_crc6(&framed) {
                return Some(framed[..self.k - 6].to_vec());
            }
        }
        None
    }

    /// 编码 `k-16` 个信息位：先追加 CRC16，再做 Polar 编码。
    ///
    /// # Panics
    ///
    /// `payload.len() != k - 16` 或 `k < 16` 时 panic。
    #[must_use]
    pub fn encode_crc16(&self, payload: &[u8]) -> Vec<u8> {
        assert!(self.k >= 16, "k={} 不足 16 位 CRC", self.k);
        assert_eq!(payload.len(), self.k - 16, "payload 长度必须是 k-16");
        self.encode(&append_crc16(payload))
    }

    /// CA-SCL，CRC16 版本。
    ///
    /// # Panics
    ///
    /// `k < 16`、`llr.len() != n` 或 `list_size == 0` 时 panic。
    #[must_use]
    pub fn decode_scl_crc16(&self, llr: &[f32], list_size: usize) -> Option<Vec<u8>> {
        assert!(self.k >= 16, "k={} 不足 16 位 CRC", self.k);
        let paths = self.scl_paths(llr, list_size);
        for path in paths {
            let framed = self.data_from_u(&path.u);
            if check_crc16(&framed) {
                return Some(framed[..self.k - 16].to_vec());
            }
        }
        None
    }

    fn sc_node(
        &self,
        offset: usize,
        size: usize,
        llr: &[f32],
        u: &mut [u8],
        beta: &mut [u8],
        y: &mut [u8; 5],
    ) {
        if self.frozen[offset..offset + size].iter().all(|&f| f) {
            u[offset..offset + size].fill(0);
            beta[offset..offset + size].fill(0);
            for _ in 0..size {
                shift_pc(y);
            }
            return;
        }
        if size == 1 {
            shift_pc(y);
            let bit = if self.frozen[offset] {
                0
            } else if self.is_pc[offset] {
                y[0]
            } else {
                let bit = u8::from(llr[0] < 0.0);
                y[0] ^= bit;
                bit
            };
            u[offset] = bit;
            beta[offset] = bit;
            return;
        }
        // n <= 1024，半长最大 512；栈上数组避免每个节点堆分配。
        let mut a = [0.0f32; 512];
        let mut b = [0.0f32; 512];
        let half = size / 2;
        for i in 0..half {
            a[i] = f_op(llr[i], llr[i + half]);
        }
        self.sc_node(offset, half, &a[..half], u, beta, y);
        for i in 0..half {
            b[i] = llr[i + half] + (1.0 - 2.0 * f32::from(beta[offset + i])) * llr[i];
        }
        self.sc_node(offset + half, half, &b[..half], u, beta, y);
        // 左子树 beta 在 [offset, offset+half)，右子树在 [offset+half, offset+size)；
        // 就地合并成父节点部分和。
        for i in 0..half {
            beta[offset + i] ^= beta[offset + half + i];
        }
    }
}

/// 38.212 表 5.3.1.1-1 的 `\Pi_IL^max`，长度 164。
const IL_MAX: [usize; 164] = [
    0, 2, 4, 7, 9, 14, 19, 20, 24, 25, 26, 28, 31, 34, 42, 45, 49, 50, 51, 53, 54, 56, 58, 59,
    61, 62, 65, 66, 67, 69, 70, 71, 72, 76, 77, 81, 82, 83, 87, 88, 89, 91, 93, 95, 98, 101,
    104, 106, 108, 110, 111, 113, 115, 118, 119, 120, 122, 123, 126, 127, 129, 132, 134, 138,
    139, 140, 1, 3, 5, 8, 10, 15, 21, 27, 29, 32, 35, 43, 46, 52, 55, 57, 60, 63, 68, 73, 78,
    84, 90, 92, 94, 96, 99, 102, 105, 107, 109, 112, 114, 116, 121, 124, 128, 130, 133, 135,
    141, 6, 11, 16, 22, 30, 33, 36, 44, 47, 64, 74, 79, 85, 97, 100, 103, 117, 125, 131, 136,
    142, 12, 17, 23, 37, 48, 75, 80, 86, 137, 143, 13, 18, 38, 144, 39, 145, 40, 146, 41, 147,
    148, 149, 150, 151, 152, 153, 154, 155, 156, 157, 158, 159, 160, 161, 162, 163,
];

/// 38.212 5.3.1.1 输入交织：`c'_k = c_{\Pi(k)}`。
fn precode_interleave(bits: &[u8]) -> Vec<u8> {
    let k = bits.len();
    assert!(k <= 164, "K={k} 超过 164");
    let shift = 164 - k;
    IL_MAX
        .iter()
        .filter(|&&p| p >= shift)
        .map(|&p| bits[p - shift])
        .collect()
}

/// 输入交织的逆。
fn precode_deinterleave(bits: &[u8]) -> Vec<u8> {
    let k = bits.len();
    assert!(k <= 164, "K={k} 超过 164");
    let shift = 164 - k;
    let mut out = vec![0u8; k];
    let mut idx = 0usize;
    for &p in &IL_MAX {
        if p >= shift {
            out[p - shift] = bits[idx] & 1;
            idx += 1;
        }
    }
    assert_eq!(idx, k);
    out
}

/// 38.212 5.4.1.3 的三角交织。`T` 是最小整数使 `T(T+1)/2 >= E`。
fn triangular_interleave<T: Copy>(e: &[T]) -> Vec<T> {
    let e_len = e.len();
    let mut t = 0usize;
    while t * (t + 1) / 2 < e_len {
        t += 1;
    }
    let mut grid = vec![None; t * t];
    let mut k = 0usize;
    for i in 0..t {
        for j in 0..t - i {
            if k < e_len {
                grid[i * t + j] = Some(e[k]);
            }
            k += 1;
        }
    }
    let mut f = Vec::with_capacity(e_len);
    for j in 0..t {
        for i in 0..t - j {
            if let Some(v) = grid[i * t + j] {
                f.push(v);
            }
        }
    }
    assert_eq!(f.len(), e_len);
    f
}

/// 三角交织的逆。
fn triangular_deinterleave<T: Copy>(f: &[T]) -> Vec<T> {
    let e_len = f.len();
    let mut t = 0usize;
    while t * (t + 1) / 2 < e_len {
        t += 1;
    }
    let mut e = vec![None; e_len];
    let mut cursor = 0usize;
    for j in 0..t {
        for i in 0..t - j {
            // 该格在行优先填充中的序号。
            let idx = i * t - i * (i.saturating_sub(1)) / 2 + j;
            if idx < e_len {
                e[idx] = Some(f[cursor]);
                cursor += 1;
            }
        }
    }
    assert_eq!(cursor, e_len);
    e.into_iter().map(|v| v.expect("非空格")).collect()
}

fn triangular_interleave_bits(e: &[u8]) -> Vec<u8> {
    triangular_interleave(e)
}

#[cfg(test)]
fn triangular_deinterleave_bits(f: &[u8]) -> Vec<u8> {
    triangular_deinterleave(f)
}

fn triangular_deinterleave_f32(f: &[f32]) -> Vec<f32> {
    triangular_deinterleave(f)
}


const SUBBLOCK_PERM: [usize; 32] = [
    0, 1, 2, 4, 3, 5, 6, 7, 8, 16, 9, 17, 10, 18, 11, 19, 12, 20, 13, 21, 14, 22, 15, 23, 24, 25,
    26, 28, 27, 29, 30, 31,
];

/// 38.212 5.4.1.1 子块交织：`y[n] = d[perm[32n/N]*N/32 + n%(N/32)]`。
fn subblock_interleave(d: &[u8]) -> Vec<u8> {
    let n = d.len();
    assert!(n.is_multiple_of(32), "N={n} 不是 32 的倍数");
    let block = n / 32;
    (0..n)
        .map(|i| {
            let sub = 32 * i / n;
            d[SUBBLOCK_PERM[sub] * block + i % block]
        })
        .collect()
}

/// 全冻结子树在零 beta 下的路径度量：对叶子 LLR 求 `softplus(-alpha)`。
fn frozen_subtree_metric(a: &[f32]) -> f32 {
    if a.len() == 1 {
        return softplus(-a[0]);
    }
    let half = a.len() / 2;
    let mut left = vec![0.0f32; half];
    let mut right = vec![0.0f32; half];
    for i in 0..half {
        left[i] = f_op(a[i], a[i + half]);
        right[i] = a[i + half] + a[i];
    }
    frozen_subtree_metric(&left) + frozen_subtree_metric(&right)
}

/// 38.212 的 `f` 运算：`sign(a)sign(b)min(|a|,|b|)`。
fn f_op(a: f32, b: f32) -> f32 {
    let sign = if (a < 0.0) ^ (b < 0.0) { -1.0 } else { 1.0 };
    sign * a.abs().min(b.abs())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn payload(k: usize) -> Vec<u8> {
        (0..k).map(|i| u8::from((i * 5 + 1) % 7 < 3)).collect()
    }

    #[test]
    fn info_positions_are_reliable() {
        let code = PolarCode::new(100, 512);
        assert_eq!(code.info_positions().len(), 100);
        // 由序列反推每个信道的可靠排名。
        let mut rank = vec![0usize; 512];
        for (pos, ch) in POLAR_SEQ
            .iter()
            .map(|&v| usize::from(v))
            .filter(|&v| v < 512)
            .enumerate()
        {
            rank[ch] = pos;
        }
        let min_info = code.info_positions().iter().map(|&i| rank[i]).min().unwrap();
        for i in 0..512 {
            if code.frozen[i] {
                assert!(rank[i] < min_info, "冻结信道 {i} 比信息信道更可靠");
            }
        }
    }

    #[test]
    fn encode_known_py3gpp_vectors() {
        let text = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../data/nr/vectors/polar.txt"
        ));
        let mut lines = text.lines();
        let mut cases = 0usize;
        while let Some(header) = lines.next() {
            let Some(rest) = header.strip_prefix("case ") else {
                continue;
            };
            let mut k = 0usize;
            let mut n = 0usize;
            for kv in rest.split(' ') {
                let Some((key, value)) = kv.split_once('=') else {
                    continue;
                };
                let value: usize = value.parse().unwrap();
                match key {
                    "k" => k = value,
                    "n" => n = value,
                    _ => {}
                }
            }
            let payload_line = lines.next().expect("缺 payload");
            let cw_line = lines.next().expect("缺 cw");
            let info: Vec<u8> = payload_line
                .strip_prefix("payload=")
                .unwrap()
                .bytes()
                .map(|b| u8::from(b == b'1'))
                .collect();
            let expected: Vec<u8> = cw_line
                .strip_prefix("cw=")
                .unwrap()
                .bytes()
                .map(|b| u8::from(b == b'1'))
                .collect();
            let code = PolarCode::new(k, n);
            let ours = code.encode(&info);
            let diffs: Vec<usize> = (0..n).filter(|&i| ours[i] != expected[i]).collect();
            assert!(
                diffs.is_empty(),
                "Polar k={k} n={n}: {} 位不一致，前几个 {:?}",
                diffs.len(),
                &diffs[..diffs.len().min(8)]
            );
            cases += 1;
        }
        assert!(cases >= 3, "Polar 向量不足");
    }

    #[test]
    fn rate_match_repetition_matches_py3gpp() {
        let text = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../data/nr/vectors/polar_rate_match.txt"
        ));
        let mut lines = text.lines();
        let mut cases = 0usize;
        while let Some(header) = lines.next() {
            let Some(rest) = header.strip_prefix("case ") else {
                continue;
            };
            let mut k = 0usize;
            let mut n = 0usize;
            let mut e_len = 0usize;
            for kv in rest.split(' ') {
                let Some((key, value)) = kv.split_once('=') else {
                    continue;
                };
                let value: usize = value.parse().unwrap();
                match key {
                    "k" => k = value,
                    "n" => n = value,
                    "E" => e_len = value,
                    _ => {}
                }
            }
            let payload_line = lines.next().expect("缺 payload");
            let e_line = lines.next().expect("缺 e");
            let info: Vec<u8> = payload_line
                .strip_prefix("payload=")
                .unwrap()
                .bytes()
                .map(|b| u8::from(b == b'1'))
                .collect();
            let expected: Vec<u8> = e_line
                .strip_prefix("e=")
                .unwrap()
                .bytes()
                .map(|b| u8::from(b == b'1'))
                .collect();
            let code = PolarCode::new(k, n);
            let cw = code.encode(&info);
            let ours = code.rate_match(&cw, e_len);
            assert_eq!(ours, expected, "Polar 速率匹配 k={k} n={n} E={e_len}");
            cases += 1;
        }
        assert!(cases >= 3, "Polar 速率匹配向量不足");
    }

    #[test]
    fn rate_match_punctures_or_shortens() {
        let code = PolarCode::new(100, 512);
        let cw = code.encode(&payload(100));
        let y = subblock_interleave(&cw);
        // K/E = 100/300 = 0.333 <= 7/16：打孔，取尾部。
        let punctured = code.rate_match(&cw, 300);
        assert_eq!(punctured, y[212..]);
        // K/E = 100/200 = 0.5 > 7/16：缩短，取头部。
        let shortened = code.rate_match(&cw, 200);
        assert_eq!(shortened, y[..200]);
    }

    #[test]
    fn scl_list_one_matches_sc() {
        let code = PolarCode::new(100, 512);
        let info = payload(100);
        let cw = code.encode(&info);
        for noise in [0.0f32, 4.0, 8.0] {
            let llr: Vec<f32> = cw
                .iter()
                .enumerate()
                .map(|(i, &b)| {
                    let base = if b == 0 { 8.0 } else { -8.0 };
                    base + if (i * 7 + 3) % 5 == 0 {
                        noise
                    } else {
                        -noise
                    }
                })
                .collect();
            let sc = code.decode_sc(&llr);
            let scl = code.decode_scl(&llr, 1);
            assert_eq!(sc, scl, "noise={noise} 时 SCL L=1 与 SC 不一致");
        }
    }

    #[test]
    fn ca_scl_clean_roundtrip() {
        let code = PolarCode::new(124, 512);
        let info = payload(100);
        let cw = code.encode_crc24(&info);
        let llr: Vec<f32> = cw
            .iter()
            .map(|&b| if b == 0 { 8.0 } else { -8.0 })
            .collect();
        let out = code
            .decode_scl_crc24(&llr, 8)
            .expect("干净码字 CRC 应通过");
        assert_eq!(out, info);
    }

    #[test]
    fn ca_scl_crc11_clean_roundtrip() {
        let code = PolarCode::new(111, 512);
        let info = payload(100);
        let cw = code.encode_crc11(&info);
        let llr: Vec<f32> = cw
            .iter()
            .map(|&b| if b == 0 { 8.0 } else { -8.0 })
            .collect();
        let out = code
            .decode_scl_crc11(&llr, 8)
            .expect("干净码字 CRC11 应通过");
        assert_eq!(out, info);
    }

    #[test]
    fn clean_repetition_roundtrip() {
        let code = PolarCode::new(100, 512);
        let info = payload(100);
        let cw = code.encode(&info);
        let e = code.rate_match(&cw, 800);
        let llr: Vec<f32> = e
            .iter()
            .map(|&b| if b == 0 { 4.0 } else { -4.0 })
            .collect();
        let recovered = code.rate_recover(&llr, 800);
        assert_eq!(code.decode_sc(&recovered), info);
    }

    #[test]
    fn sc_decodes_clean_codewords() {
        for (k, n) in [(100usize, 512usize), (64, 128), (32, 64), (256, 1024)] {
            let code = PolarCode::new(k, n);
            let info = payload(k);
            let cw = code.encode(&info);
            let llr: Vec<f32> = cw
                .iter()
                .map(|&b| if b == 0 { 8.0 } else { -8.0 })
                .collect();
            assert_eq!(code.decode_sc(&llr), info, "k={k} n={n} 干净码字 SC 解码错");
        }
    }

    #[test]
    fn input_interleave_matches_py3gpp_vector() {
        let text = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../data/nr/vectors/polar_iil.txt"
        ));
        let mut lines = text.lines();
        let header = lines.next().unwrap();
        assert!(header.contains("iil=1"));
        let payload_line = lines.next().unwrap();
        let cw_line = lines.next().unwrap();
        let info: Vec<u8> = payload_line
            .strip_prefix("payload=")
            .unwrap()
            .bytes()
            .map(|b| u8::from(b == b'1'))
            .collect();
        let expected: Vec<u8> = cw_line
            .strip_prefix("cw=")
            .unwrap()
            .bytes()
            .map(|b| u8::from(b == b'1'))
            .collect();
        let code = PolarCode::new_iil(100, 512);
        assert_eq!(code.encode(&info), expected, "iil 码字不一致");
        let llr: Vec<f32> = expected
            .iter()
            .map(|&b| if b == 0 { 8.0 } else { -8.0 })
            .collect();
        assert_eq!(code.decode_sc(&llr), info, "iil 干净译码不一致");
    }

    #[test]
    fn pc_polar_matches_independent_reference() {
        let text = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../data/nr/vectors/polar_pc.txt"
        ));
        let mut lines = text.lines();
        let header = lines.next().unwrap();
        assert!(header.contains("n_pc=3"));
        let payload_line = lines.next().unwrap();
        let cw_line = lines.next().unwrap();
        let info: Vec<u8> = payload_line
            .strip_prefix("payload=")
            .unwrap()
            .bytes()
            .map(|b| u8::from(b == b'1'))
            .collect();
        let expected: Vec<u8> = cw_line
            .strip_prefix("cw=")
            .unwrap()
            .bytes()
            .map(|b| u8::from(b == b'1'))
            .collect();
        let code = PolarCode::new_pc(20, 128, 3, 1);
        assert_eq!(code.data_positions().len(), 20);
        assert_eq!(code.pc_positions().len(), 3);
        assert_eq!(code.info_positions().len(), 23);
        assert_eq!(code.encode(&info), expected, "PC-Polar 码字不一致");
        let llr: Vec<f32> = expected
            .iter()
            .map(|&b| if b == 0 { 8.0 } else { -8.0 })
            .collect();
        assert_eq!(code.decode_sc(&llr), info, "PC-Polar 干净 SC 译码不一致");
        assert_eq!(code.decode_scl(&llr, 4), info, "PC-Polar 干净 SCL 译码不一致");
    }

    #[test]
    fn triangular_bil_matches_independent_reference() {
        let text = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../data/nr/vectors/polar_bil.txt"
        ));
        let mut lines = text.lines();
        assert!(lines.next().unwrap().contains("e=10"));
        let e_line = lines.next().unwrap();
        let f_line = lines.next().unwrap();
        let e: Vec<u8> = e_line
            .strip_prefix("e=")
            .unwrap()
            .bytes()
            .map(|b| u8::from(b == b'1'))
            .collect();
        let expected: Vec<u8> = f_line
            .strip_prefix("f=")
            .unwrap()
            .bytes()
            .map(|b| u8::from(b == b'1'))
            .collect();
        let f = triangular_interleave_bits(&e);
        assert_eq!(f, expected, "三角交织不一致");
        assert_eq!(triangular_deinterleave_bits(&f), e, "三角解交织不一致");
    }

    #[test]
    fn pc_crc_roundtrip_and_uci_params() {
        assert_eq!(PolarCode::uci_pc_params(20, 209), (3, 0));
        assert_eq!(PolarCode::uci_pc_params(20, 210), (3, 1));
        assert_eq!(PolarCode::uci_pc_params(30, 100), (0, 0));

        let code = PolarCode::new_pc(20, 128, 3, 1);
        let info: Vec<u8> = (0..14).map(|i| u8::from(i % 3 == 0)).collect();
        let cw = code.encode_crc6(&info);
        let llr: Vec<f32> = cw
            .iter()
            .map(|&b| if b == 0 { 8.0 } else { -8.0 })
            .collect();
        assert_eq!(
            code.decode_scl_crc6(&llr, 4).expect("PC+CRC6 应通过"),
            info
        );
    }

    #[test]
    fn pc_positions_follow_q_i_q_pc_rule() {
        let code = PolarCode::new_pc(20, 128, 3, 1);
        let order: Vec<usize> = POLAR_SEQ
            .iter()
            .map(|&v| usize::from(v))
            .filter(|&v| v < 128)
            .collect();
        let qi = &order[128 - 23..];
        assert!(code.pc_positions().contains(&qi[0]));
        assert!(code.pc_positions().contains(&qi[1]));

        let q_tilde = &qi[3..];
        let min_w = q_tilde
            .iter()
            .map(|&j| 1usize << j.count_ones())
            .min()
            .unwrap();
        let expected = q_tilde
            .iter()
            .rev()
            .copied()
            .find(|&j| (1usize << j.count_ones()) == min_w)
            .unwrap();
        assert!(code.pc_positions().contains(&expected));
        assert_eq!(code.pc_positions().len(), 3);
    }

    #[test]
    fn iil_crc11_clean_roundtrip() {
        let code = PolarCode::new_iil(111, 512);
        let info = payload(100);
        let cw = code.encode_crc11(&info);
        let llr: Vec<f32> = cw
            .iter()
            .map(|&b| if b == 0 { 8.0 } else { -8.0 })
            .collect();
        assert_eq!(
            code.decode_scl_crc11(&llr, 8).expect("iil+CRC11 应通过"),
            info
        );
    }

    #[test]
    fn bil_rate_match_roundtrip() {
        let code = PolarCode::new(100, 512);
        let info = payload(100);
        let cw = code.encode(&info);
        let e = code.rate_match_bil(&cw, 800);
        let llr: Vec<f32> = e
            .iter()
            .map(|&b| if b == 0 { 4.0 } else { -4.0 })
            .collect();
        let recovered = code.rate_recover_bil(&llr, 800);
        assert_eq!(code.decode_sc(&recovered), info, "BIL 重复链路译码错");
    }

    #[test]
    fn triangular_roundtrip_all_lengths() {
        for e_len in 0..200usize {
            let e: Vec<u8> = payload(e_len);
            let f = triangular_interleave_bits(&e);
            assert_eq!(triangular_deinterleave_bits(&f), e, "E={e_len}");
        }
    }

    #[test]
    fn iil_all_k_roundtrip() {
        for k in 1..=164usize {
            let code = PolarCode::new_iil(k, 256);
            let info = payload(k);
            let cw = code.encode(&info);
            let llr: Vec<f32> = cw
                .iter()
                .map(|&b| if b == 0 { 8.0 } else { -8.0 })
                .collect();
            assert_eq!(code.decode_sc(&llr), info, "iil K={k}");
            let interleaved = precode_interleave(&info);
            assert_eq!(precode_deinterleave(&interleaved), info, "iil 逆 K={k}");
        }
    }

    #[test]
    fn pc_variant_matrix() {
        for k in [18usize, 19, 20, 23, 25] {
            for n in [128usize, 256] {
                for n_pc in [0usize, 3] {
                    // 38.212 的 n_pc_wm 只有 0/1；构造器也要求最小行重位置足够。
                    for n_pc_wm in [0usize, 1] {
                        if n_pc_wm > n_pc {
                            continue;
                        }
                        let code = PolarCode::new_pc(k, n, n_pc, n_pc_wm);
                        assert_eq!(code.data_positions().len(), k);
                        assert_eq!(code.pc_positions().len(), n_pc);
                        assert_eq!(code.info_positions().len(), k + n_pc);
                        let info = payload(k);
                        let cw = code.encode(&info);
                        let llr: Vec<f32> = cw
                            .iter()
                            .map(|&b| if b == 0 { 8.0 } else { -8.0 })
                            .collect();
                        assert_eq!(
                            code.decode_sc(&llr),
                            info,
                            "k={k} n={n} n_pc={n_pc} wm={n_pc_wm}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn pc_crc_clean_matrix() {
        for k in 18..=25usize {
            for n_pc_wm in [0usize, 1] {
                let code = PolarCode::new_pc(k, 128, 3, n_pc_wm);
                let info = payload(k - 6);
                let cw = code.encode_crc6(&info);
                let llr: Vec<f32> = cw
                    .iter()
                    .map(|&b| if b == 0 { 8.0 } else { -8.0 })
                    .collect();
                assert_eq!(
                    code.decode_scl_crc6(&llr, 4).expect("PC+CRC6"),
                    info,
                    "k={k} wm={n_pc_wm}"
                );
            }
        }
    }

    #[test]
    fn pc_iil_crc_clean_matrix() {
        for k in [20usize, 25, 50, 100, 164] {
            for n_pc_wm in [0usize, 1] {
                let code = PolarCode::new_pc_iil(k, 256, 3, n_pc_wm);
                let info = payload(k - 11);
                let cw = code.encode_crc11(&info);
                let llr: Vec<f32> = cw
                    .iter()
                    .map(|&b| if b == 0 { 8.0 } else { -8.0 })
                    .collect();
                assert_eq!(
                    code.decode_scl_crc11(&llr, 4).expect("PC+iil+CRC11"),
                    info,
                    "K={k} wm={n_pc_wm}"
                );
            }
        }
    }

    #[test]
    fn crc_single_bit_detection_matrix() {
        for len in [1usize, 2, 3, 7, 8, 15, 16, 17, 31, 100] {
            let bits = payload(len);
            for (crc_len, appended, check) in [
                (6usize, append_crc6(&bits), check_crc6 as fn(&[u8]) -> bool),
                (11, append_crc11(&bits), check_crc11),
                (16, append_crc16(&bits), check_crc16),
                (24, append_crc24a(&bits), check_crc24a),
            ] {
                assert!(check(&appended), "len={len} CRC{crc_len} 基线");
                assert_eq!(appended.len(), len + crc_len);
                for i in 0..appended.len() {
                    let mut bad = appended.clone();
                    bad[i] ^= 1;
                    assert!(!check(&bad), "len={len} CRC{crc_len} 位{i}");
                }
            }
        }
    }

    #[test]
    fn scl_l1_matches_sc_variants() {
        let mut rng = wave_core::Rng::new(0x5151_2026);
        let cases = [
            PolarCode::new(100, 512),
            PolarCode::new_iil(100, 512),
            PolarCode::new_pc(20, 128, 3, 1),
            PolarCode::new_pc_iil(100, 256, 3, 0),
        ];
        for code in cases {
            let info = payload(code.k());
            let cw = code.encode(&info);
            for _ in 0..8 {
                let llr: Vec<f32> = cw
                    .iter()
                    .map(|&b| {
                        let base = if b == 0 { 4.0 } else { -4.0 };
                        base + rng.gaussian_f32() * 2.0
                    })
                    .collect();
                assert_eq!(
                    code.decode_sc(&llr),
                    code.decode_scl(&llr, 1),
                    "k={} n={} pc={} iil={}",
                    code.k(),
                    code.n(),
                    code.n_pc(),
                    code.iil()
                );
            }
        }
    }

    #[test]
    fn rate_recover_bil_lengths() {
        let code = PolarCode::new(100, 512);
        let cw = code.encode(&payload(100));
        for e_len in 0..=1024usize {
            let e = code.rate_match_bil(&cw, e_len);
            assert_eq!(e.len(), e_len);
            let llr: Vec<f32> = e
                .iter()
                .map(|&b| if b == 0 { 2.0 } else { -2.0 })
                .collect();
            assert_eq!(code.rate_recover_bil(&llr, e_len).len(), 512, "E={e_len}");
        }
        // E<N 时速率匹配会穿孔，零 LLR 的 SC 解码不保证复原；
        // 这里只要求 E>=N 的完整/重复场景逐位复原。
        for e_len in [512usize, 600, 800, 1024] {
            let e = code.rate_match_bil(&cw, e_len);
            let llr: Vec<f32> = e
                .iter()
                .map(|&b| if b == 0 { 4.0 } else { -4.0 })
                .collect();
            let recovered = code.rate_recover_bil(&llr, e_len);
            assert_eq!(code.decode_sc(&recovered), payload(100), "E={e_len}");
        }
    }

    #[test]
    fn triangular_random_roundtrip_1024() {
        for e_len in 0..=1024usize {
            let e = payload(e_len);
            let f = triangular_interleave_bits(&e);
            assert_eq!(triangular_deinterleave_bits(&f), e, "E={e_len}");
        }
    }

    #[test]
    fn crc16_roundtrip() {
        let code = PolarCode::new(128, 256);
        let info = payload(112);
        let cw = code.encode_crc16(&info);
        let llr: Vec<f32> = cw
            .iter()
            .map(|&b| if b == 0 { 8.0 } else { -8.0 })
            .collect();
        assert_eq!(
            code.decode_scl_crc16(&llr, 8).expect("CRC16 应通过"),
            info
        );
    }
}
