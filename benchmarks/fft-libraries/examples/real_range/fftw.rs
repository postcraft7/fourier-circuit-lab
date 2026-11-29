//! Single-thread standalone control on the same aligned slices as the Rust plans.
//! FFTW may overwrite both arrays while measuring plans. The harness restores
//! the fixture after planning. PRESERVE_INPUT also applies to c2r execution.
use super::{Case, Complex, KernelFloat, Real};
use std::{ffi::c_void, ptr::NonNull};

const PRESERVE_INPUT: u32 = 1 << 4;
const ESTIMATE: u32 = 1 << 6;

pub(super) trait Sample: KernelFloat + 'static {
    unsafe fn plan_forward(n: i32, x: *mut Self, y: *mut Complex<Self>, flags: u32) -> *mut c_void;
    unsafe fn plan_inverse(n: i32, y: *mut Complex<Self>, x: *mut Self, flags: u32) -> *mut c_void;
    unsafe fn forward(plan: *mut c_void, x: *const Self, y: *mut Complex<Self>);
    unsafe fn inverse(plan: *mut c_void, y: *const Complex<Self>, x: *mut Self);
    unsafe fn destroy(plan: *mut c_void);
}

macro_rules! precision {
    ($t:ty,$lib:literal,$pf:ident,$pi:ident,$f:ident,$i:ident,$drop:ident) => {
        #[link(name=$lib)]
        unsafe extern "C" {
            fn $pf(n: i32, x: *mut $t, y: *mut Complex<$t>, flags: u32) -> *mut c_void;
            fn $pi(n: i32, y: *mut Complex<$t>, x: *mut $t, flags: u32) -> *mut c_void;
            fn $f(plan: *mut c_void, x: *const $t, y: *mut Complex<$t>);
            fn $i(plan: *mut c_void, y: *const Complex<$t>, x: *mut $t);
            fn $drop(plan: *mut c_void);
        }
        impl Sample for $t {
            unsafe fn plan_forward(
                n: i32,
                x: *mut $t,
                y: *mut Complex<$t>,
                flags: u32,
            ) -> *mut c_void {
                unsafe { $pf(n, x, y, flags) }
            }
            unsafe fn plan_inverse(
                n: i32,
                y: *mut Complex<$t>,
                x: *mut $t,
                flags: u32,
            ) -> *mut c_void {
                unsafe { $pi(n, y, x, flags) }
            }
            unsafe fn forward(plan: *mut c_void, x: *const $t, y: *mut Complex<$t>) {
                unsafe { $f(plan, x, y) }
            }
            unsafe fn inverse(plan: *mut c_void, y: *const Complex<$t>, x: *mut $t) {
                unsafe { $i(plan, y, x) }
            }
            unsafe fn destroy(plan: *mut c_void) {
                unsafe { $drop(plan) }
            }
        }
    };
}
precision!(
    f32,
    "fftw3f",
    fftwf_plan_dft_r2c_1d,
    fftwf_plan_dft_c2r_1d,
    fftwf_execute_dft_r2c,
    fftwf_execute_dft_c2r,
    fftwf_destroy_plan
);
precision!(
    f64,
    "fftw3",
    fftw_plan_dft_r2c_1d,
    fftw_plan_dft_c2r_1d,
    fftw_execute_dft_r2c,
    fftw_execute_dft_c2r,
    fftw_destroy_plan
);

struct Plan<T: Sample>(NonNull<c_void>, std::marker::PhantomData<T>);
impl<T: Sample> Plan<T> {
    fn new(raw: *mut c_void) -> Self {
        Self(
            NonNull::new(raw).expect("FFTW planning failed"),
            std::marker::PhantomData,
        )
    }
    fn ptr(&self) -> *mut c_void {
        self.0.as_ptr()
    }
}
impl<T: Sample> Drop for Plan<T> {
    fn drop(&mut self) {
        unsafe { T::destroy(self.ptr()) }
    }
}
fn check_buffers<T>(n: usize, x: &[T], y: &[Complex<T>]) {
    assert_eq!((x.len(), y.len()), (n, n / 2 + 1));
    assert_eq!((x.as_ptr() as usize | y.as_ptr() as usize) & 63, 0);
}
fn flags(method: &str) -> u32 {
    PRESERVE_INPUT
        | if method == "fftw-estimate" {
            ESTIMATE
        } else {
            0
        }
}

pub(super) fn forward<T: Sample>(
    method: &'static str,
    x: &mut [T],
    y: &mut [Complex<T>],
) -> Case<T, Complex<T>> {
    let n = x.len();
    check_buffers(n, x, y);
    let plan = Plan::<T>::new(unsafe {
        T::plan_forward(
            n.try_into().unwrap(),
            x.as_mut_ptr(),
            y.as_mut_ptr(),
            flags(method),
        )
    });
    (
        method,
        Box::new(move |x, y| {
            // Private harness supplies the original disjoint, 64-byte-aligned slices.
            check_buffers(n, x, y);
            unsafe { T::forward(plan.ptr(), x.as_ptr(), y.as_mut_ptr()) }
        }),
    )
}
pub(super) fn inverse<T: Sample>(
    method: &'static str,
    y: &mut [Complex<T>],
    x: &mut [T],
) -> Case<Complex<T>, T> {
    let n = x.len();
    check_buffers(n, x, y);
    let plan = Plan::<T>::new(unsafe {
        T::plan_inverse(
            n.try_into().unwrap(),
            y.as_mut_ptr(),
            x.as_mut_ptr(),
            flags(method),
        )
    });
    let scale = <T as Real>::from_f64(1. / n as f64);
    (
        method,
        Box::new(move |y, x| {
            check_buffers(n, x, y);
            unsafe { T::inverse(plan.ptr(), y.as_ptr(), x.as_mut_ptr()) }
            for v in x {
                *v = *v * scale;
            }
        }),
    )
}
