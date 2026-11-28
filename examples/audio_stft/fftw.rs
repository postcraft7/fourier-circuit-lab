//! Windows FFTW real FFT. Application bins are unscaled one-sided complex values.
use super::super::fft::Complex;
use fft_research::kernels::KernelFloat;
use std::{
    ffi::c_void,
    marker::PhantomData,
    ptr::NonNull,
    slice,
    sync::{Mutex, PoisonError},
};

const ESTIMATE: u32 = 1 << 6;
// FFTW's planner and plan destruction share state. Transform execution is thread-safe.
static PLANNER: Mutex<()> = Mutex::new(());

pub(super) trait Sample: KernelFloat {
    const BITS: usize;
    unsafe fn alloc(bytes: usize) -> *mut c_void;
    unsafe fn free(buffer: *mut c_void);
    unsafe fn plan_forward(n: i32, time: *mut Self, freq: *mut [Self; 2]) -> *mut c_void;
    unsafe fn plan_inverse(n: i32, freq: *mut [Self; 2], time: *mut Self) -> *mut c_void;
    unsafe fn execute(plan: *mut c_void);
    unsafe fn destroy(plan: *mut c_void);
}

macro_rules! precision {
    ($scalar:ty, $bits:expr, $lib:literal, $alloc:ident, $free:ident,
     $forward:ident, $inverse:ident, $execute:ident, $destroy:ident) => {
        #[link(name = $lib, kind = "dylib")]
        unsafe extern "C" {
            fn $alloc(bytes: usize) -> *mut c_void;
            fn $free(buffer: *mut c_void);
            fn $forward(
                n: i32,
                time: *mut $scalar,
                freq: *mut [$scalar; 2],
                flags: u32,
            ) -> *mut c_void;
            fn $inverse(
                n: i32,
                freq: *mut [$scalar; 2],
                time: *mut $scalar,
                flags: u32,
            ) -> *mut c_void;
            fn $execute(plan: *mut c_void);
            fn $destroy(plan: *mut c_void);
        }
        impl Sample for $scalar {
            const BITS: usize = $bits;
            unsafe fn alloc(bytes: usize) -> *mut c_void {
                unsafe { $alloc(bytes) }
            }
            unsafe fn free(buffer: *mut c_void) {
                unsafe { $free(buffer) }
            }
            unsafe fn plan_forward(n: i32, time: *mut Self, freq: *mut [Self; 2]) -> *mut c_void {
                unsafe { $forward(n, time, freq, ESTIMATE) }
            }
            unsafe fn plan_inverse(n: i32, freq: *mut [Self; 2], time: *mut Self) -> *mut c_void {
                unsafe { $inverse(n, freq, time, ESTIMATE) }
            }
            unsafe fn execute(plan: *mut c_void) {
                unsafe { $execute(plan) }
            }
            unsafe fn destroy(plan: *mut c_void) {
                unsafe { $destroy(plan) }
            }
        }
    };
}
precision!(
    f32,
    32,
    "fftw3f",
    fftwf_malloc,
    fftwf_free,
    fftwf_plan_dft_r2c_1d,
    fftwf_plan_dft_c2r_1d,
    fftwf_execute,
    fftwf_destroy_plan
);
precision!(
    f64,
    64,
    "fftw3",
    fftw_malloc,
    fftw_free,
    fftw_plan_dft_r2c_1d,
    fftw_plan_dft_c2r_1d,
    fftw_execute,
    fftw_destroy_plan
);

struct Buffer<T: Sample> {
    ptr: NonNull<T>,
    len: usize,
}
impl<T: Sample> Buffer<T> {
    fn new(len: usize) -> Self {
        // Only the sealed f32 and f64 implementations are used. Zero is valid in both.
        let ptr = unsafe { T::alloc(len * size_of::<T>()) }.cast::<T>();
        let ptr = NonNull::new(ptr).expect("FFTW buffer allocation failed");
        unsafe { ptr.as_ptr().write_bytes(0, len) };
        Self { ptr, len }
    }
    fn as_mut_slice(&mut self) -> &mut [T] {
        unsafe { slice::from_raw_parts_mut(self.ptr.as_ptr(), self.len) }
    }
}
impl<T: Sample> Drop for Buffer<T> {
    fn drop(&mut self) {
        unsafe { T::free(self.ptr.as_ptr().cast()) }
    }
}

struct Plan<T: Sample>(NonNull<c_void>, PhantomData<T>);
impl<T: Sample> Plan<T> {
    fn new(create: impl FnOnce() -> *mut c_void) -> Self {
        let _guard = PLANNER.lock().unwrap_or_else(PoisonError::into_inner);
        Self(
            NonNull::new(create()).expect("FFTW planning failed"),
            PhantomData,
        )
    }
}
impl<T: Sample> Drop for Plan<T> {
    fn drop(&mut self) {
        let _guard = PLANNER.lock().unwrap_or_else(PoisonError::into_inner);
        unsafe { T::destroy(self.0.as_ptr()) }
    }
}

pub(super) struct Fftw<T: Sample> {
    // Drop both plans before the buffers whose addresses they retain.
    forward: Plan<T>,
    inverse: Plan<T>,
    time: Buffer<T>,
    freq: Buffer<T>,
}
impl<T: Sample> Fftw<T> {
    pub(super) fn new(n: usize) -> Self {
        assert!(n.is_power_of_two() && n >= 8);
        let length = i32::try_from(n).expect("FFT length exceeds FFTW's int range");
        let time = Buffer::<T>::new(n);
        let freq = Buffer::<T>::new(n + 2);
        // FFTW complex is two adjacent scalars. Both buffers stay aligned and fixed
        // at these addresses until the plans are destroyed.
        let forward = Plan::new(|| unsafe {
            T::plan_forward(length, time.ptr.as_ptr(), freq.ptr.as_ptr().cast())
        });
        let inverse = Plan::new(|| unsafe {
            T::plan_inverse(length, freq.ptr.as_ptr().cast(), time.ptr.as_ptr())
        });
        Self {
            forward,
            inverse,
            time,
            freq,
        }
    }
    pub(super) fn forward(&mut self, x: &[T], bins: &mut [Complex<T>]) {
        assert_eq!(bins.len() * 2, self.freq.len);
        self.time.as_mut_slice().copy_from_slice(x);
        unsafe { T::execute(self.forward.0.as_ptr()) };
        for (bin, &[re, im]) in bins
            .iter_mut()
            .zip(self.freq.as_mut_slice().as_chunks::<2>().0)
        {
            *bin = Complex { re, im };
        }
    }
    pub(super) fn inverse(&mut self, bins: &[Complex<T>], x: &mut [T]) {
        assert_eq!(x.len(), self.time.len);
        assert_eq!(bins.len() * 2, self.freq.len);
        for (pair, bin) in self
            .freq
            .as_mut_slice()
            .as_chunks_mut::<2>()
            .0
            .iter_mut()
            .zip(bins)
        {
            *pair = [bin.re, bin.im];
        }
        unsafe { T::execute(self.inverse.0.as_ptr()) };
        let scale = T::from_f64(1.0 / x.len() as f64);
        for (dst, &src) in x.iter_mut().zip(self.time.as_mut_slice().iter()) {
            *dst = src * scale;
        }
    }
}
