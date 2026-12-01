//! 6G 波形底层：复数、根升余弦脉冲、AWGN、基 2 FFT。
//!
//! 这一层只做"不需要理解上层协议"的东西：所有函数都是纯计算、无全局状态，
//! 便于后面把同一份内核搬到 SIMD / FPGA。

#![forbid(unsafe_code)]

pub mod channel;
pub mod complex;
pub mod fft;
pub mod pulse;
pub mod stats;

pub use channel::{Rng, add_awgn};
pub use complex::Complex32;
pub use fft::fft;
pub use pulse::{rrc, rrc_taps};
pub use stats::{AdaptiveRun, ErrorRate, upper_bound};
