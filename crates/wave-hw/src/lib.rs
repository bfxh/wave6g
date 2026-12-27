//! 硬件加速边界：C ABI + 块流式接口。
//!
//! 这里不假装已经有 FPGA 比特流。它提供的是**能接 HLS/RTL 协同仿真的形状**：
//!
//! * 定长、无分配、无异常穿过边界；
//! * 单路裸块接口之外，还有 `wave_batch_*` 不透明句柄：创建时分配一次，
//!   之后按 `b * N + v` 的扁平 LLR 解码，热路径不再分配；
//! * 输入输出都是裸块（`*const u8` / `*mut u8` / `*const i8`），没有 `Vec`；
//! * 定点 LLR 路径（i8）与浮点路径并列，硬件侧可以先对定点那条。
//!
//! 真正的吞吐读数在 `wave-bench` 里，CPU 侧；FPGA 侧只承诺接口一致性，
//! 不承诺板卡读数。

#![allow(unsafe_code)]

use std::panic::{AssertUnwindSafe, catch_unwind};

use wave_fec::{BatchScratch, K, N, decode_f32, decode_i8, encode};
use wave_simd::{Avx2Scratch, BATCH as AVX2_BATCH};
#[cfg(target_arch = "x86_64")]
use wave_simd::{NR_BATCH, NR_I8_BATCH, NrAvx2Scratch, NrI8Scratch};

/// 协议版本。
pub const VERSION: u32 = 4;
/// 后端标识：0 = 标量。
pub const BACKEND_SCALAR: u32 = 0;
/// 后端标识：1 = AVX2（仅 16 路批句柄）。
pub const BACKEND_AVX2: u32 = 1;

/// 版本号，给宿主做兼容检查。
#[unsafe(no_mangle)]
pub const extern "C" fn wave_version() -> u32 {
    VERSION
}

/// 本进程可用的最快后端：AVX2 可用返回 1，否则 0。
///
/// 单路解码始终走标量；批句柄在批大小为 16 且本函数返回 1 时用 AVX2。
#[unsafe(no_mangle)]
pub extern "C" fn wave_backend() -> u32 {
    wave_simd::backend()
}

/// 信息位长度。
#[unsafe(no_mangle)]
pub const extern "C" fn wave_ldpc_k() -> usize {
    K
}

/// 码长。
#[unsafe(no_mangle)]
pub const extern "C" fn wave_ldpc_n() -> usize {
    N
}

/// 编码：`input` 指向 `K` 字节，`out` 指向 `N` 字节。
///
/// 返回 0 成功，负数为错误（-1 panic、-2 空指针）。
///
/// # Safety
///
/// 调用方必须保证两个指针有效且长度足够，且在调用期间不被并发释放。
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_ldpc_encode(input: *const u8, out: *mut u8) -> i32 {
    if input.is_null() || out.is_null() {
        return -2;
    }
    catch_unwind(AssertUnwindSafe(|| {
        // SAFETY: 调用方按契约保证指针与长度有效。
        let bits = unsafe { std::slice::from_raw_parts(input, K) };
        let codeword = encode(bits);
        // SAFETY: 同上，`out` 至少 N 字节。
        unsafe { std::ptr::copy_nonoverlapping(codeword.as_ptr(), out, N) };
        0
    }))
    .unwrap_or(-1)
}

/// 浮点 LLR 解码：`llr` 指向 `N` 个 `f32`，`out` 指向 `N` 字节硬判决。
///
/// 返回 1 收敛、0 未收敛、负数为错误。
///
/// # Safety
///
/// 指针必须有效，`llr` 至少 `N` 个元素，`out` 至少 `N` 字节。
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_ldpc_decode_f32(
    llr: *const f32,
    out: *mut u8,
    iters: u32,
) -> i32 {
    if llr.is_null() || out.is_null() {
        return -2;
    }
    catch_unwind(AssertUnwindSafe(|| {
        // SAFETY: 调用方按契约保证指针与长度有效。
        let values = unsafe { std::slice::from_raw_parts(llr, N) };
        let result = decode_f32(values, iters as usize);
        // SAFETY: 同上。
        unsafe { std::ptr::copy_nonoverlapping(result.bits.as_ptr(), out, N) };
        i32::from(result.converged)
    }))
    .unwrap_or(-1)
}

/// 定点 LLR 解码：`llr` 指向 `N` 个 `i8`，其余同浮点路径。
///
/// # Safety
///
/// 指针必须有效，`llr` 至少 `N` 个元素，`out` 至少 `N` 字节。
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_ldpc_decode_i8(llr: *const i8, out: *mut u8, iters: u32) -> i32 {
    if llr.is_null() || out.is_null() {
        return -2;
    }
    catch_unwind(AssertUnwindSafe(|| {
        // SAFETY: 调用方按契约保证指针与长度有效。
        let values = unsafe { std::slice::from_raw_parts(llr, N) };
        let result = decode_i8(values, iters as usize);
        // SAFETY: 同上。
        unsafe { std::ptr::copy_nonoverlapping(result.bits.as_ptr(), out, N) };
        i32::from(result.converged)
    }))
    .unwrap_or(-1)
}

/// 不透明批解码句柄：按批大小与运行时能力选标量或 AVX2 内核。
///
/// 句柄创建时分配一次；`wave_batch_decode_i8` 热路径不再分配。
pub struct WaveBatch {
    batch: usize,
    kernel: BatchKernel,
}

enum BatchKernel {
    Scalar(BatchScratch),
    Avx2(Avx2Scratch),
}

impl BatchKernel {
    fn backend(&self) -> u32 {
        match self {
            Self::Scalar(_) => BACKEND_SCALAR,
            Self::Avx2(_) => BACKEND_AVX2,
        }
    }
}

/// 创建 `batch` 路批解码句柄；失败返回空指针。
///
/// 句柄用完必须交给 `wave_batch_free`。
#[unsafe(no_mangle)]
pub extern "C" fn wave_batch_new(batch: u32) -> *mut WaveBatch {
    if batch == 0 {
        return std::ptr::null_mut();
    }
    catch_unwind(AssertUnwindSafe(|| {
        #[allow(clippy::cast_possible_truncation)]
        let batch = batch as usize;
        let kernel = if batch == AVX2_BATCH && wave_simd::backend() == BACKEND_AVX2 {
            BatchKernel::Avx2(Avx2Scratch::new())
        } else {
            BatchKernel::Scalar(BatchScratch::new(batch))
        };
        Box::into_raw(Box::new(WaveBatch { batch, kernel }))
    }))
    .unwrap_or(std::ptr::null_mut())
}

/// 释放批解码句柄；空指针安全。
///
/// # Safety
///
/// `handle` 必须是 `wave_batch_new` 返回且尚未释放的指针。
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_batch_free(handle: *mut WaveBatch) {
    if !handle.is_null() {
        // SAFETY: 调用方保证指针来自 wave_batch_new 且只释放一次。
        drop(unsafe { Box::from_raw(handle) });
    }
}

/// 句柄的批大小；空指针返回 0。
///
/// # Safety
///
/// `handle` 必须有效或为空。
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_batch_size(handle: *const WaveBatch) -> u32 {
    if handle.is_null() {
        return 0;
    }
    // SAFETY: 调用方保证指针有效。
    #[allow(clippy::cast_possible_truncation)]
    unsafe {
        (*handle).batch as u32
    }
}

/// 句柄实际使用的后端：0 = 标量，1 = AVX2；空指针返回 0。
///
/// # Safety
///
/// `handle` 必须有效或为空。
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_batch_backend(handle: *const WaveBatch) -> u32 {
    if handle.is_null() {
        return BACKEND_SCALAR;
    }
    // SAFETY: 调用方保证指针有效。
    unsafe { (*handle).kernel.backend() }
}

/// 批解码：`llr` 指向 `batch * N` 个 i8（按 `b * N + v` 排），
/// `out` 指向 `batch * N` 字节硬判决，`converged` 可为空或指向 `batch` 字节。
///
/// 返回 0 成功；-1 panic；-2 空指针。
///
/// # Safety
///
/// `handle` 必须来自 `wave_batch_new`；`llr`、`out` 长度至少 `batch * N`，
/// `converged` 要么为空，要么至少 `batch` 字节；调用期间不得并发释放句柄。
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_batch_decode_i8(
    handle: *mut WaveBatch,
    llr: *const i8,
    out: *mut u8,
    iters: u32,
    converged: *mut u8,
) -> i32 {
    if handle.is_null() || llr.is_null() || out.is_null() {
        return -2;
    }
    catch_unwind(AssertUnwindSafe(|| {
        // SAFETY: 调用方按契约保证句柄与缓冲区有效。
        let (batch, kernel) = unsafe { ((*handle).batch, &mut (*handle).kernel) };
        let total = batch * N;
        // SAFETY: 同上，`llr` 至少 total 个 i8。
        let values = unsafe { std::slice::from_raw_parts(llr, total) };
        match kernel {
            BatchKernel::Scalar(scratch) => {
                let outcome = scratch.decode_i8_flat(values, iters as usize);
                // SAFETY: `out` 至少 total 字节。
                unsafe { std::ptr::copy_nonoverlapping(outcome.bits.as_ptr(), out, total) };
                if !converged.is_null() {
                    for (b, &c) in outcome.converged.iter().enumerate().take(batch) {
                        // SAFETY: 调用方保证 converged 至少 batch 字节。
                        unsafe {
                            *converged.add(b) = u8::from(c);
                        }
                    }
                }
            }
            BatchKernel::Avx2(scratch) => {
                let outcome = scratch.decode_i8_flat(values, iters as usize);
                // SAFETY: `out` 至少 total 字节。
                unsafe { std::ptr::copy_nonoverlapping(outcome.bits.as_ptr(), out, total) };
                if !converged.is_null() {
                    for (b, &c) in outcome.converged.iter().enumerate().take(batch) {
                        // SAFETY: 调用方保证 converged 至少 batch 字节。
                        unsafe {
                            *converged.add(b) = u8::from(c);
                        }
                    }
                }
            }
        }
        0
    }))
    .unwrap_or(-1)
}

#[cfg(target_arch = "x86_64")]
pub struct WaveNrBatch {
    scratch: NrAvx2Scratch,
    i8_scratch: NrI8Scratch,
    n: usize,
    k: usize,
}

/// 创建 38.212 NR 8 路 AVX2 批解码句柄；`bg` 为 1/2，`z` 必须是合法 lifting。
///
/// 失败返回空指针。句柄用完必须交给 `wave_nr_batch_free`。
#[cfg(target_arch = "x86_64")]
#[unsafe(no_mangle)]
pub extern "C" fn wave_nr_batch_new(bg: u32, z: u32) -> *mut WaveNrBatch {
    let bg = match bg {
        1 => wave_fec::BaseGraph::Bg1,
        2 => wave_fec::BaseGraph::Bg2,
        _ => return std::ptr::null_mut(),
    };
    catch_unwind(AssertUnwindSafe(|| {
        #[allow(clippy::cast_possible_truncation)]
        let z = z as usize;
        let scratch = NrAvx2Scratch::new(bg, z);
        let i8_scratch = NrI8Scratch::new(bg, z);
        let (n, k) = (scratch.n(), scratch.k());
        Box::into_raw(Box::new(WaveNrBatch {
            scratch,
            i8_scratch,
            n,
            k,
        }))
    }))
    .unwrap_or(std::ptr::null_mut())
}

/// 释放 NR 批句柄；空指针安全。
///
/// # Safety
///
/// `handle` 必须来自 `wave_nr_batch_new` 且尚未释放。
#[cfg(target_arch = "x86_64")]
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_nr_batch_free(handle: *mut WaveNrBatch) {
    if !handle.is_null() {
        // SAFETY: 调用方保证指针来自 wave_nr_batch_new 且只释放一次。
        drop(unsafe { Box::from_raw(handle) });
    }
}

/// NR 句柄的码长 `N`；空指针返回 0。
///
/// # Safety
///
/// `handle` 必须有效或为空。
#[cfg(target_arch = "x86_64")]
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_nr_batch_n(handle: *const WaveNrBatch) -> usize {
    if handle.is_null() {
        return 0;
    }
    // SAFETY: 调用方保证指针有效。
    unsafe { (*handle).n }
}

/// NR 句柄的信息位长度 `K`；空指针返回 0。
///
/// # Safety
///
/// `handle` 必须有效或为空。
#[cfg(target_arch = "x86_64")]
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_nr_batch_k(handle: *const WaveNrBatch) -> usize {
    if handle.is_null() {
        return 0;
    }
    // SAFETY: 调用方保证指针有效。
    unsafe { (*handle).k }
}

/// NR 批解码：`llr` 为 `8 * N` 个 f32（按 `b * N + v`），`out` 为 `8 * N` 字节。
///
/// `converged` 可为空或指向 8 字节。返回 1 整批收敛、0 有码字未收敛、-1 panic、-2 空指针。
///
/// # Safety
///
/// `handle` 必须来自 `wave_nr_batch_new`；`llr` 至少 `8 * N` 个 f32，
/// `out` 至少 `8 * N` 字节；调用期间不得并发释放句柄。
#[cfg(target_arch = "x86_64")]
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_nr_batch_decode_f32(
    handle: *mut WaveNrBatch,
    llr: *const f32,
    out: *mut u8,
    iters: u32,
    converged: *mut u8,
) -> i32 {
    if handle.is_null() || llr.is_null() || out.is_null() {
        return -2;
    }
    catch_unwind(AssertUnwindSafe(|| {
        // SAFETY: 调用方按契约保证句柄与缓冲区有效。
        let (n, scratch) = unsafe { ((*handle).n, &mut (*handle).scratch) };
        let total = NR_BATCH * n;
        // SAFETY: `llr` 至少 total 个 f32。
        let values = unsafe { std::slice::from_raw_parts(llr, total) };
        let outcome = scratch.decode_f32_flat(values, iters as usize);
        for b in 0..NR_BATCH {
            for v in 0..n {
                // SAFETY: `out` 至少 total 字节。
                unsafe {
                    *out.add(b * n + v) = outcome.bits[v * NR_BATCH + b];
                }
            }
        }
        let mut all = 1i32;
        if !converged.is_null() {
            for (b, &c) in outcome.converged.iter().enumerate().take(NR_BATCH) {
                // SAFETY: 调用方保证 converged 至少 8 字节。
                unsafe {
                    *converged.add(b) = u8::from(c);
                }
            }
        }
        if !outcome.converged.iter().all(|&c| c) {
            all = 0;
        }
        all
    }))
    .unwrap_or(-1)
}

/// # Safety
///
/// `handle` 必须是 `wave_nr_batch_new` 返回且尚未释放的指针；`llr` 至少
/// `N * BATCH` 字节，`out` 至少 `N * BATCH` 字节，`converged` 至少 `BATCH` 字节。
#[cfg(target_arch = "x86_64")]
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_nr_batch_decode_i8(
    handle: *mut WaveNrBatch,
    llr: *const i8,
    out: *mut u8,
    iters: u32,
    converged: *mut u8,
) -> i32 {
    if handle.is_null() || llr.is_null() || out.is_null() {
        return -2;
    }
    catch_unwind(AssertUnwindSafe(|| {
        // SAFETY: 调用方按契约保证句柄与缓冲区有效。
        let (n, scratch) = unsafe { ((*handle).n, &mut (*handle).i8_scratch) };
        let total = NR_I8_BATCH * n;
        // SAFETY: `llr` 至少 total 个 i8。
        let values = unsafe { std::slice::from_raw_parts(llr, total) };
        let outcome = scratch.decode_i8_flat(values, iters as usize);
        for b in 0..NR_I8_BATCH {
            for v in 0..n {
                // SAFETY: `out` 至少 total 字节。
                unsafe {
                    *out.add(b * n + v) = outcome.bits[v * NR_I8_BATCH + b];
                }
            }
        }
        let mut all = 1i32;
        if !converged.is_null() {
            for (b, &c) in outcome.converged.iter().enumerate().take(NR_I8_BATCH) {
                // SAFETY: 调用方保证 converged 至少 16 字节。
                unsafe {
                    *converged.add(b) = u8::from(c);
                }
            }
        }
        if !outcome.converged.iter().all(|&c| c) {
            all = 0;
        }
        all
    }))
    .unwrap_or(-1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn batch16_uses_avx2_when_available() {
        let batch = AVX2_BATCH;
        let mut infos = Vec::with_capacity(batch);
        let mut flat = vec![0i8; batch * N];
        for b in 0..batch {
            let info: Vec<u8> = (0..K).map(|i| u8::from((i * 3 + b) % 7 < 3)).collect();
            let cw = encode(&info);
            for v in 0..N {
                flat[b * N + v] = if cw[v] == 0 { 16 } else { -16 };
            }
            infos.push(info);
        }

        // SAFETY: 参数长度按契约给足；句柄由 wave_batch_new 创建。
        unsafe {
            let handle = wave_batch_new(batch as u32);
            assert!(!handle.is_null());
            assert_eq!(wave_batch_size(handle), batch as u32);
            let backend = wave_batch_backend(handle);
            if wave_backend() == BACKEND_AVX2 {
                assert_eq!(backend, BACKEND_AVX2);
            } else {
                assert_eq!(backend, BACKEND_SCALAR);
            }

            let mut out = vec![0u8; batch * N];
            let mut converged = vec![0u8; batch];
            let rc = wave_batch_decode_i8(
                handle,
                flat.as_ptr(),
                out.as_mut_ptr(),
                20,
                converged.as_mut_ptr(),
            );
            assert_eq!(rc, 0);
            for b in 0..batch {
                assert_eq!(converged[b], 1);
                assert_eq!(&out[b * N..b * N + K], &infos[b][..]);
            }
            wave_batch_free(handle);
        }
    }

    #[test]
    fn batch_ffi_roundtrip() {
        let batch = 4usize;
        let mut infos = Vec::with_capacity(batch);
        let mut flat = vec![0i8; batch * N];
        for b in 0..batch {
            let info: Vec<u8> = (0..K).map(|i| u8::from((i + b) % 3 == 0)).collect();
            let cw = encode(&info);
            for v in 0..N {
                flat[b * N + v] = if cw[v] == 0 { 14 } else { -14 };
            }
            infos.push(info);
        }

        // SAFETY: 参数长度按契约给足；句柄由 wave_batch_new 创建。
        unsafe {
            let handle = wave_batch_new(batch as u32);
            assert!(!handle.is_null());
            assert_eq!(wave_batch_size(handle), batch as u32);

            let mut out = vec![0u8; batch * N];
            let mut converged = vec![0u8; batch];
            let rc = wave_batch_decode_i8(
                handle,
                flat.as_ptr(),
                out.as_mut_ptr(),
                20,
                converged.as_mut_ptr(),
            );
            assert_eq!(rc, 0);
            for b in 0..batch {
                assert_eq!(converged[b], 1, "第 {b} 条未收敛");
                assert_eq!(&out[b * N..b * N + K], &infos[b][..]);
            }
            wave_batch_free(handle);
        }
    }

    #[test]
    fn nr_batch_ffi_roundtrip() {
        use wave_fec::{BaseGraph, NrCode};

        if wave_backend() != BACKEND_AVX2 {
            return;
        }
        let code = NrCode::new(BaseGraph::Bg1, 64);
        let n = code.n();
        let k = code.k();
        let mut flat = vec![0.0f32; NR_BATCH * n];
        let mut infos = Vec::new();
        for b in 0..NR_BATCH {
            let info: Vec<u8> = (0..k).map(|i| u8::from((i * 7 + b * 3) % 5 < 2)).collect();
            let cw = code.encode(&info);
            for v in 0..n {
                flat[b * n + v] = if cw[v] == 0 { 8.0 } else { -8.0 };
            }
            infos.push(info);
        }

        // SAFETY: 参数长度按契约给足；句柄由 wave_nr_batch_new 创建。
        unsafe {
            let handle = wave_nr_batch_new(1, 64);
            assert!(!handle.is_null());
            assert_eq!(wave_nr_batch_n(handle), n);
            assert_eq!(wave_nr_batch_k(handle), k);
            let mut out = vec![0u8; NR_BATCH * n];
            let mut converged = vec![0u8; NR_BATCH];
            let rc = wave_nr_batch_decode_f32(
                handle,
                flat.as_ptr(),
                out.as_mut_ptr(),
                20,
                converged.as_mut_ptr(),
            );
            assert_eq!(rc, 1);
            for b in 0..NR_BATCH {
                assert_eq!(converged[b], 1, "第 {b} 条未收敛");
                assert_eq!(&out[b * n..b * n + k], &infos[b][..]);
            }

            let mut flat8 = vec![0i8; NR_I8_BATCH * n];
            for b in 0..NR_I8_BATCH {
                let info: Vec<u8> =
                    (0..k).map(|i| u8::from((i * 7 + b * 3) % 5 < 2)).collect();
                let cw = code.encode(&info);
                for v in 0..n {
                    flat8[b * n + v] = if cw[v] == 0 { 12 } else { -12 };
                }
            }
            let mut out8 = vec![0u8; NR_I8_BATCH * n];
            let mut conv8 = vec![0u8; NR_I8_BATCH];
            let rc8 = wave_nr_batch_decode_i8(
                handle,
                flat8.as_ptr(),
                out8.as_mut_ptr(),
                20,
                conv8.as_mut_ptr(),
            );
            assert_eq!(rc8, 1);
            for b in 0..NR_I8_BATCH {
                assert_eq!(conv8[b], 1, "i8 第 {b} 条未收敛");
                let expect: Vec<u8> =
                    (0..k).map(|i| u8::from((i * 7 + b * 3) % 5 < 2)).collect();
                assert_eq!(&out8[b * n..b * n + k], &expect[..]);
            }
            wave_nr_batch_free(handle);
        }
    }

    #[test]
    fn ffi_roundtrip() {
        let mut info = [0u8; K];
        for (i, bit) in info.iter_mut().enumerate() {
            *bit = u8::from(i % 3 == 0);
        }
        let mut codeword = [0u8; N];
        // SAFETY: 数组长度满足契约。
        let rc = unsafe { wave_ldpc_encode(info.as_ptr(), codeword.as_mut_ptr()) };
        assert_eq!(rc, 0);

        let llr: Vec<f32> = codeword
            .iter()
            .map(|&bit| if bit == 0 { 8.0 } else { -8.0 })
            .collect();
        let mut decoded = [0u8; N];
        // SAFETY: 数组长度满足契约。
        let rc = unsafe {
            wave_ldpc_decode_f32(llr.as_ptr(), decoded.as_mut_ptr(), 20)
        };
        assert_eq!(rc, 1);
        assert_eq!(&decoded[..K], &info[..]);
    }

    #[test]
    fn null_is_rejected() {
        // SAFETY: 传空指针就是这条路径要拒绝的输入。
        let rc = unsafe { wave_ldpc_encode(std::ptr::null(), std::ptr::null_mut()) };
        assert_eq!(rc, -2);
    }

    #[test]
    fn null_handles_and_buffers_are_rejected() {
        // SAFETY: 空指针是这些 FFI 入口定义好的错误输入。
        unsafe {
            assert_eq!(
                wave_ldpc_decode_f32(std::ptr::null(), std::ptr::null_mut(), 10),
                -2
            );
            assert_eq!(
                wave_ldpc_decode_i8(std::ptr::null(), std::ptr::null_mut(), 10),
                -2
            );
            assert_eq!(
                wave_batch_decode_i8(
                    std::ptr::null_mut(),
                    std::ptr::null(),
                    std::ptr::null_mut(),
                    10,
                    std::ptr::null_mut()
                ),
                -2
            );
            assert_eq!(wave_batch_size(std::ptr::null()), 0);
            assert_eq!(wave_batch_backend(std::ptr::null()), BACKEND_SCALAR);
            assert!(wave_batch_new(0).is_null());
            wave_batch_free(std::ptr::null_mut());
            #[cfg(target_arch = "x86_64")]
            {
                assert!(wave_nr_batch_new(3, 64).is_null());
                assert!(wave_nr_batch_new(1, 0).is_null());
                assert_eq!(wave_nr_batch_n(std::ptr::null()), 0);
                assert_eq!(wave_nr_batch_k(std::ptr::null()), 0);
            }
        }
    }

    #[test]
    fn scalar_batch_sizes_roundtrip() {
        for batch in [1usize, 2, 3, 7, 15, 17] {
            let mut infos = Vec::new();
            let mut flat = vec![0i8; batch * N];
            for b in 0..batch {
                let info: Vec<u8> =
                    (0..K).map(|i| u8::from((i * 11 + b * 5) % 9 < 4)).collect();
                let cw = encode(&info);
                for v in 0..N {
                    flat[b * N + v] = if cw[v] == 0 { 16 } else { -16 };
                }
                infos.push(info);
            }
            // SAFETY: 长度按契约给足；句柄由 wave_batch_new 创建。
            unsafe {
                let handle = wave_batch_new(batch as u32);
                assert!(!handle.is_null(), "batch={batch}");
                assert_eq!(wave_batch_size(handle), batch as u32);
                if batch != AVX2_BATCH {
                    assert_eq!(wave_batch_backend(handle), BACKEND_SCALAR);
                }
                let mut out = vec![0u8; batch * N];
                let mut converged = vec![0u8; batch];
                let rc = wave_batch_decode_i8(
                    handle,
                    flat.as_ptr(),
                    out.as_mut_ptr(),
                    20,
                    converged.as_mut_ptr(),
                );
                assert_eq!(rc, 0, "batch={batch}");
                for b in 0..batch {
                    assert_eq!(converged[b], 1, "batch={batch} lane={b}");
                    assert_eq!(&out[b * N..b * N + K], &infos[b][..]);
                }
                wave_batch_free(handle);
            }
        }
    }

    #[test]
    fn ffi_i8_saturated_llrs_decode() {
        let mut info = [0u8; K];
        for (i, bit) in info.iter_mut().enumerate() {
            *bit = u8::from(i % 4 == 0);
        }
        let codeword = encode(&info);
        let llr: Vec<i8> = codeword
            .iter()
            .map(|&bit| if bit == 0 { 127 } else { -127 })
            .collect();
        let mut decoded = [0u8; N];
        // SAFETY: 数组长度满足契约。
        let rc = unsafe { wave_ldpc_decode_i8(llr.as_ptr(), decoded.as_mut_ptr(), 20) };
        assert_eq!(rc, 1);
        assert_eq!(&decoded[..K], &info[..]);
    }

    #[test]
    fn batch_handle_reuse_is_stateless() {
        let batch = 3usize;
        let mut flat_a = vec![0i8; batch * N];
        let mut flat_b = vec![0i8; batch * N];
        for b in 0..batch {
            let info_a: Vec<u8> =
                (0..K).map(|i| u8::from((i + b) % 3 == 0)).collect();
            let info_b: Vec<u8> =
                (0..K).map(|i| u8::from((i * 5 + b) % 7 == 0)).collect();
            let cw_a = encode(&info_a);
            let cw_b = encode(&info_b);
            for v in 0..N {
                flat_a[b * N + v] = if cw_a[v] == 0 { 10 } else { -10 };
                flat_b[b * N + v] = if cw_b[v] == 0 { 10 } else { -10 };
            }
        }
        // SAFETY: 长度按契约给足；句柄由 wave_batch_new 创建并复用。
        unsafe {
            let handle = wave_batch_new(batch as u32);
            assert!(!handle.is_null());
            let mut out_a = vec![0u8; batch * N];
            let mut out_b = vec![0u8; batch * N];
            let mut conv_a = vec![0u8; batch];
            let mut conv_b = vec![0u8; batch];
            assert_eq!(
                wave_batch_decode_i8(
                    handle,
                    flat_a.as_ptr(),
                    out_a.as_mut_ptr(),
                    20,
                    conv_a.as_mut_ptr()
                ),
                0
            );
            assert_eq!(
                wave_batch_decode_i8(
                    handle,
                    flat_b.as_ptr(),
                    out_b.as_mut_ptr(),
                    20,
                    conv_b.as_mut_ptr()
                ),
                0
            );
            for b in 0..batch {
                assert_eq!(conv_a[b], 1);
                assert_eq!(conv_b[b], 1);
            }
            wave_batch_free(handle);
        }
    }
}
