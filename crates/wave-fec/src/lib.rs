//! 信道编码切片：QC-LDPC（`Z=32`、`4×8` 块、码率 1/2）。
//!
//! 这不是 5G NR 的 BG1/BG2，而是同构的最小 QC-LDPC：编码器用块循环移位 +
//! 累加器结构（`H = [H_u | H_p]`，`H_p` 下双对角），解码器用分层归一化
//! min-sum。先证明"编码满足校验、解码能收敛、BER 随 SNR 单调"，再把基矩阵
//! 换成 38.212 的表。

#![forbid(unsafe_code)]
#![cfg_attr(not(feature = "std"), no_std)]
#![allow(clippy::needless_range_loop)]
#![allow(clippy::too_many_arguments)]

pub mod qc_dec;
pub mod qc_enc;

mod crc;
#[cfg(feature = "std")]
mod nr;
#[cfg(feature = "std")]
pub mod nr_segment;
pub mod tbs;
#[cfg(feature = "std")]
mod nr_tables;
#[cfg(feature = "std")]
mod polar;
#[cfg(feature = "std")]
mod polar_tables;
#[cfg(feature = "std")]
pub mod qc;

pub use qc_dec::{
    Scratch as QcScratch, decode_i8_into as decode_qc_i8_into, syndrome_ok as syndrome_ok_qc_dec,
};
pub use qc_enc::{encode_into as encode_qc_into, syndrome_ok as syndrome_ok_qc};

#[cfg(feature = "std")]
pub use nr::{
    BaseGraph, LIFTING_SETS, LbrmNcb, NrCode, find_lifting, select_lifting, select_lifting_kb,
};
#[cfg(feature = "std")]
pub use polar::PolarCode;

#[cfg(feature = "std")]
pub use crc::{append_crc6, append_crc11, append_crc16, append_crc24a, append_crc24b};
pub use crc::{
    append_crc6_into, append_crc11_into, append_crc16_into, append_crc24a_into, append_crc24b_into,
    check_crc6, check_crc11, check_crc16, check_crc24a, check_crc24b, crc6, crc11, crc16, crc24a,
    crc24b,
};
#[cfg(feature = "std")]
pub use nr_segment::{BlockDecode, CbHarqBuffer, HarqBuffer, HarqBufferI8, TbSegmenter};
pub use tbs::{lbrm_max_prb, n_cb, n_re_per_prb, n_re_total, n_ref, tbs, tbs_lbrm};

#[cfg(feature = "std")]
pub use qc::{
    BatchOutcome, BatchScratch, K, N, decode_batch_f32, decode_batch_i8, decode_f32, decode_i8,
    encode, parity_rows, rate, syndrome_ok,
};
