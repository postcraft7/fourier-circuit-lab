//! Apple vDSP real FFT. Application bins are unscaled, one-sided complex values.
use super::super::fft::Complex;
use fft_research::kernels::KernelFloat;
use std::ffi::c_void;
use std::ptr::NonNull;

#[repr(C)]
struct Split<T> {
    realp: *mut T,
    imagp: *mut T,
}

#[link(name = "Accelerate", kind = "framework")]
unsafe extern "C" {
    fn vDSP_create_fftsetup(log2_n: usize, radix: i32) -> *mut c_void;
    fn vDSP_destroy_fftsetup(plan: *mut c_void);
    fn vDSP_fft_zrip(
        plan: *mut c_void,
        data: *const Split<f32>,
        stride: isize,
        log2_n: usize,
        direction: i32,
    );
    fn vDSP_create_fftsetupD(log2_n: usize, radix: i32) -> *mut c_void;
    fn vDSP_destroy_fftsetupD(plan: *mut c_void);
    fn vDSP_fft_zripD(
        plan: *mut c_void,
        data: *const Split<f64>,
        stride: isize,
        log2_n: usize,
        direction: i32,
    );
}

pub(super) trait Sample: KernelFloat {
    const BITS: usize;
    fn create(log2_n: usize) -> *mut c_void;
    unsafe fn destroy(plan: *mut c_void);
    unsafe fn transform(
        plan: *mut c_void,
        re: *mut Self,
        im: *mut Self,
        log2_n: usize,
        direction: i32,
    );
}
macro_rules! precision {
    ($sample:ty, $bits:expr, $create:ident, $destroy:ident, $fft:ident) => {
        impl Sample for $sample {
            const BITS: usize = $bits;
            fn create(log2_n: usize) -> *mut c_void {
                // Radix 2. vDSP reports setup allocation failure with a null pointer.
                unsafe { $create(log2_n, 0) }
            }
            unsafe fn destroy(plan: *mut c_void) {
                unsafe { $destroy(plan) }
            }
            unsafe fn transform(
                plan: *mut c_void,
                re: *mut Self,
                im: *mut Self,
                log2_n: usize,
                direction: i32,
            ) {
                unsafe {
                    $fft(
                        plan,
                        &Split {
                            realp: re,
                            imagp: im,
                        },
                        1,
                        log2_n,
                        direction,
                    )
                }
            }
        }
    };
}
precision!(
    f32,
    32,
    vDSP_create_fftsetup,
    vDSP_destroy_fftsetup,
    vDSP_fft_zrip
);
precision!(
    f64,
    64,
    vDSP_create_fftsetupD,
    vDSP_destroy_fftsetupD,
    vDSP_fft_zripD
);

pub(super) struct Vdsp<T: Sample> {
    plan: NonNull<c_void>,
    re: Vec<T>,
    im: Vec<T>,
    log2_n: usize,
}
impl<T: Sample> Drop for Vdsp<T> {
    fn drop(&mut self) {
        // This owner releases the setup created for exactly T once.
        unsafe {
            T::destroy(self.plan.as_ptr());
        }
    }
}
impl<T: Sample> Vdsp<T> {
    pub(super) fn new(n: usize) -> Self {
        assert!(n.is_power_of_two() && n >= 8);
        let log2_n = n.ilog2() as usize;
        let plan = NonNull::new(T::create(log2_n)).expect("vDSP FFT setup allocation failed");
        Self {
            plan,
            re: vec![T::default(); n / 2],
            im: vec![T::default(); n / 2],
            log2_n,
        }
    }
    fn transform(&mut self, direction: i32) {
        // Two disjoint, initialized arrays of N/2 elements, stride one. The setup
        // supports this exponent and the matching precision for their entire lifetime.
        unsafe {
            T::transform(
                self.plan.as_ptr(),
                self.re.as_mut_ptr(),
                self.im.as_mut_ptr(),
                self.log2_n,
                direction,
            );
        }
    }
    pub(super) fn forward(&mut self, x: &[T], bins: &mut [Complex<T>]) {
        let half = self.re.len();
        assert_eq!(x.len(), 2 * half);
        assert_eq!(bins.len(), half + 1);
        for ((re, im), pair) in self
            .re
            .iter_mut()
            .zip(&mut self.im)
            .zip(x.as_chunks::<2>().0)
        {
            *re = pair[0];
            *im = pair[1];
        }
        self.transform(1);
        let scale = T::from_f64(0.5);
        for (i, b) in bins[..half].iter_mut().enumerate() {
            *b = Complex {
                re: self.re[i] * scale,
                im: self.im[i] * scale,
            };
        }
        bins[half] = Complex {
            re: bins[0].im,
            im: T::default(),
        };
        bins[0].im = T::default();
    }
    pub(super) fn inverse(&mut self, bins: &[Complex<T>], x: &mut [T]) {
        let half = self.re.len();
        assert_eq!(x.len(), 2 * half);
        assert_eq!(bins.len(), half + 1);
        for (i, b) in bins[..half].iter().enumerate() {
            self.re[i] = b.re;
            self.im[i] = b.im;
        }
        self.im[0] = bins[half].re;
        self.transform(-1);
        let scale = T::from_f64(1.0 / x.len() as f64);
        for (i, pair) in x.as_chunks_mut::<2>().0.iter_mut().enumerate() {
            pair[0] = self.re[i] * scale;
            pair[1] = self.im[i] * scale;
        }
    }
}
