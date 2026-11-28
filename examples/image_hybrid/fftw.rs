//! Single-threaded FFTW binary32 transforms in the shared overlap-save schedule.
use super::{Backend, Grid};
use std::{ffi::c_void, ptr::NonNull, slice};

#[link(name = "fftw3f", kind = "dylib")]
unsafe extern "C" {
    fn fftwf_alloc_real(count: usize) -> *mut f32;
    fn fftwf_free(ptr: *mut c_void);
    fn fftwf_plan_dft_r2c_2d(
        ny: i32,
        nx: i32,
        time: *mut f32,
        freq: *mut [f32; 2],
        flags: u32,
    ) -> *mut c_void;
    fn fftwf_plan_dft_c2r_2d(
        ny: i32,
        nx: i32,
        freq: *mut [f32; 2],
        time: *mut f32,
        flags: u32,
    ) -> *mut c_void;
    fn fftwf_execute_dft_r2c(plan: *mut c_void, time: *mut f32, freq: *mut [f32; 2]);
    fn fftwf_execute_dft_c2r(plan: *mut c_void, freq: *mut [f32; 2], time: *mut f32);
    fn fftwf_destroy_plan(plan: *mut c_void);
}

pub(super) struct Plane {
    ptr: NonNull<f32>,
    side: usize,
}
impl Plane {
    fn len(&self) -> usize {
        self.side * (self.side + 2)
    }
    fn as_slice(&self) -> &[f32] {
        unsafe { slice::from_raw_parts(self.ptr.as_ptr(), self.len()) }
    }
    fn as_mut_slice(&mut self) -> &mut [f32] {
        unsafe { slice::from_raw_parts_mut(self.ptr.as_ptr(), self.len()) }
    }
}
impl Drop for Plane {
    fn drop(&mut self) {
        unsafe { fftwf_free(self.ptr.as_ptr().cast()) }
    }
}
impl Grid for Plane {
    fn zeroed(side: usize) -> Self {
        // An even real row has L logical values and L+2 physical scalars.
        assert!(side.is_power_of_two() && side >= 8);
        let count = side * (side + 2);
        let ptr = NonNull::new(unsafe { fftwf_alloc_real(count) }).expect("FFTW plane allocation");
        unsafe { ptr.as_ptr().write_bytes(0, count) };
        Self { ptr, side }
    }
    fn clear(&mut self) {
        self.as_mut_slice().fill(0.);
    }
    fn write_row(&mut self, y: usize, x: usize, src: &[f32]) {
        let start = y * (self.side + 2) + x;
        self.as_mut_slice()[start..start + src.len()].copy_from_slice(src);
    }
    fn read_row(&self, y: usize, x: usize, out: &mut [f32]) {
        let start = y * (self.side + 2) + x;
        out.copy_from_slice(&self.as_slice()[start..start + out.len()]);
    }
    fn multiply(&mut self, rhs: &Self) {
        assert_eq!(self.side, rhs.side);
        let left = self.as_mut_slice().as_chunks_mut::<2>().0;
        let right = rhs.as_slice().as_chunks::<2>().0;
        for ([ar, ai], &[br, bi]) in left.iter_mut().zip(right) {
            let (a, b) = (*ar, *ai);
            *ar = a * br - b * bi;
            *ai = a * bi + b * br;
        }
    }
    fn bytes(&self) -> usize {
        self.len() * size_of::<f32>()
    }
}

struct Plan(NonNull<c_void>);
impl Plan {
    fn new(ptr: *mut c_void) -> Self {
        Self(NonNull::new(ptr).expect("FFTW 2D plan creation"))
    }
}
impl Drop for Plan {
    fn drop(&mut self) {
        unsafe { fftwf_destroy_plan(self.0.as_ptr()) }
    }
}

#[derive(Default)]
pub(super) struct Fftw2d {
    plans: Option<(usize, Plan, Plan)>,
}
impl Backend for Fftw2d {
    type Plane = Plane;
    fn forward(&mut self, p: &mut Plane) {
        let (side, forward, _) = self.plans.as_ref().expect("prepared FFTW kernel");
        assert_eq!(*side, p.side);
        let ptr = p.ptr.as_ptr();
        // Both planes use FFTW allocation, the same stride and in-place layout.
        unsafe { fftwf_execute_dft_r2c(forward.0.as_ptr(), ptr, ptr.cast()) };
    }
    fn inverse(&mut self, p: &mut Plane) {
        let (side, _, inverse) = self.plans.as_ref().expect("prepared FFTW kernel");
        assert_eq!(*side, p.side);
        let ptr = p.ptr.as_ptr();
        unsafe { fftwf_execute_dft_c2r(inverse.0.as_ptr(), ptr.cast(), ptr) };
    }
    fn prepare_kernel(&mut self, p: &mut Plane) {
        const ESTIMATE: u32 = 1 << 6;
        let n = i32::try_from(p.side).expect("FFTW side fits int");
        let ptr = p.ptr.as_ptr();
        // FFTW_ESTIMATE preserves the initialized kernel while building both plans.
        let forward = Plan::new(unsafe { fftwf_plan_dft_r2c_2d(n, n, ptr, ptr.cast(), ESTIMATE) });
        let inverse = Plan::new(unsafe { fftwf_plan_dft_c2r_2d(n, n, ptr.cast(), ptr, ESTIMATE) });
        self.plans = Some((p.side, forward, inverse));
        self.forward(p);
        let scale = 1. / (p.side * p.side) as f32;
        for v in p.as_mut_slice() {
            *v *= scale;
        }
    }
    fn fixed_bytes(&self) -> usize {
        0 // FFTW plan internals are opaque.
    }
    fn transient_bytes(&self) -> usize {
        0
    }
}
