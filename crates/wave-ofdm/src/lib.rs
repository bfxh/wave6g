//! CP-OFDM、方形 QAM 映射/软解映射，以及 comb 导频 + LS/MMSE 接收。
//!
//! 边界：只做理想同步、时不变信道；没有时变追踪、CFO/定时同步、导频 boosting，
//! 也没有窗口化和 PAPR 处理。

#![allow(clippy::needless_range_loop)]
#![forbid(unsafe_code)]

pub mod ofdm;
pub mod pilot;
pub mod qam;
pub mod sync;
pub mod tdl;

pub use ofdm::{Ofdm, Tap};
pub use pilot::{ChannelEstimate, CombPilots};
pub use qam::{Modulation, demap_llr, map_bits};
pub use sync::{apply_cfo, coarse_timing, cp_metric, estimate_cfo};
pub use tdl::{TDL_A, TDL_C, TdlProfile, TdlTap};
