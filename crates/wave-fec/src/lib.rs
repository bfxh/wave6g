//! 信道编码切片：QC-LDPC（`Z=32`、`4×8` 块、码率 1/2）。
//!
//! 这不是 5G NR 的 BG1/BG2，而是同构的最小 QC-LDPC：编码器用块循环移位 +
//! 累加器结构（`H = [H_u | H_p]`，`H_p` 下双对角），解码器用分层归一化
//! min-sum。先证明"编码满足校验、解码能收敛、BER 随 SNR 单调"，再把基矩阵
//! 换成 38.212 的表。

#![forbid(unsafe_code)]
#![allow(clippy::needless_range_loop)]
#![allow(clippy::too_many_arguments)]

pub mod qc;
mod crc;
mod nr;
mod nr_tables;
pub mod nr_segment;
pub mod tbs;
mod polar;
mod polar_tables;

pub use nr::{
    BaseGraph, LIFTING_SETS, LbrmNcb, NrCode, find_lifting, select_lifting, select_lifting_kb,
};
pub use polar::PolarCode;

pub use crc::{
    append_crc6, append_crc11, append_crc16, append_crc24a, append_crc24b, check_crc6,
    check_crc11, check_crc16, check_crc24a, check_crc24b, crc6, crc11, crc16, crc24a, crc24b,
};
pub use nr_segment::{BlockDecode, CbHarqBuffer, HarqBuffer, HarqBufferI8, TbSegmenter};
pub use tbs::{lbrm_max_prb, n_cb, n_re_per_prb, n_re_total, n_ref, tbs, tbs_lbrm};

pub use qc::{
    BatchOutcome, BatchScratch, K, N, decode_batch_f32, decode_batch_i8, decode_f32, decode_i8,
    encode, parity_rows, rate, syndrome_ok,
};
