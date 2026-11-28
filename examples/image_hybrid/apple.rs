//! Native binary32 real 2D FFT, including both vertically packed endpoint columns.
use super::{Backend, Grid};
use std::{ffi::c_void, ptr::NonNull};

#[repr(C)]
struct Split {
    re: *mut f32,
    im: *mut f32,
}
#[link(name = "Accelerate", kind = "framework")]
unsafe extern "C" {
    fn vDSP_create_fftsetup(log2_n: usize, radix: i32) -> *mut c_void;
    fn vDSP_destroy_fftsetup(plan: *mut c_void);
    fn vDSP_fft2d_zrip(
        plan: *mut c_void,
        data: *const Split,
        x_stride: isize,
        y_stride: isize,
        log_x: usize,
        log_y: usize,
        direction: i32,
    );
}
pub(super) struct PackedPlane {
    stride: usize,
    re: Vec<f32>,
    im: Vec<f32>,
}
impl Grid for PackedPlane {
    fn zeroed(side: usize) -> Self {
        let stride = side / 2;
        Self {
            stride,
            re: vec![0.; side * stride],
            im: vec![0.; side * stride],
        }
    }
    fn clear(&mut self) {
        self.re.fill(0.);
        self.im.fill(0.);
    }
    fn write_row(&mut self, y: usize, x: usize, src: &[f32]) {
        let base = y * self.stride;
        for (col, &v) in (x..).zip(src) {
            let i = base + col / 2;
            if col % 2 == 0 {
                self.re[i] = v;
            } else {
                self.im[i] = v;
            }
        }
    }
    fn read_row(&self, y: usize, x: usize, out: &mut [f32]) {
        let base = y * self.stride;
        for (col, v) in (x..).zip(out) {
            let i = base + col / 2;
            *v = if col % 2 == 0 { self.re[i] } else { self.im[i] };
        }
    }
    fn multiply(&mut self, h: &Self) {
        let stride = self.stride;
        // The kx=0 and kx=L/2 columns are each packed real transforms along y.
        for (v, w) in [(&mut self.re, &h.re), (&mut self.im, &h.im)] {
            v[0] *= w[0];
            v[stride] *= w[stride];
            for k in 1..stride {
                let i = 2 * k * stride;
                let (a, b, c, d) = (v[i], v[i + stride], w[i], w[i + stride]);
                v[i] = a * c - b * d;
                v[i + stride] = a * d + b * c;
            }
        }
        for (((ar, ai), br), bi) in self
            .re
            .chunks_exact_mut(stride)
            .zip(self.im.chunks_exact_mut(stride))
            .zip(h.re.chunks_exact(stride))
            .zip(h.im.chunks_exact(stride))
        {
            for i in 1..stride {
                let (a, b, c, d) = (ar[i], ai[i], br[i], bi[i]);
                ar[i] = a * c - b * d;
                ai[i] = a * d + b * c;
            }
        }
    }
    fn bytes(&self) -> usize {
        (self.re.len() + self.im.len()) * size_of::<f32>()
    }
}
pub(super) struct Apple2d {
    log: usize,
    plan: NonNull<c_void>,
}
impl Apple2d {
    pub(super) fn new(side: usize) -> Self {
        let log = side.ilog2() as usize;
        let plan =
            NonNull::new(unsafe { vDSP_create_fftsetup(log, 0) }).expect("Accelerate FFT setup");
        Self { log, plan }
    }
    fn run(&self, p: &mut PackedPlane, dir: i32) {
        let split = Split {
            re: p.re.as_mut_ptr(),
            im: p.im.as_mut_ptr(),
        };
        // L rows in disjoint split arrays, L/2 complex slots per row, matching plan.
        unsafe {
            vDSP_fft2d_zrip(
                self.plan.as_ptr(),
                &split,
                1,
                p.stride as isize,
                self.log,
                self.log,
                dir,
            )
        }
    }
}
impl Drop for Apple2d {
    fn drop(&mut self) {
        unsafe { vDSP_destroy_fftsetup(self.plan.as_ptr()) }
    }
}
impl Backend for Apple2d {
    type Plane = PackedPlane;
    fn forward(&mut self, p: &mut PackedPlane) {
        self.run(p, 1);
    }
    fn inverse(&mut self, p: &mut PackedPlane) {
        self.run(p, -1);
    }
    fn prepare_kernel(&mut self, p: &mut PackedPlane) {
        self.forward(p);
        // F(x)=2*DFT(x) for this routine, and I(y)=L²*IDFT(y).
        // Fold 1/(4 L²) into the reusable kernel so the inverse yields the signal.
        let norm = 1. / (4. * (p.re.len() * 2) as f32);
        for v in p.re.iter_mut().chain(&mut p.im) {
            *v *= norm;
        }
    }
    fn fixed_bytes(&self) -> usize {
        0
    } // SDK plan size is opaque.
    fn transient_bytes(&self) -> usize {
        0
    }
}
// The macOS SDK defines struct rusage as two timevals followed by fourteen longs.
pub(super) fn peak_rss() -> i64 {
    use std::ffi::c_long;
    #[repr(C)]
    struct Timeval {
        sec: c_long,
        usec: i32,
    }
    #[repr(C)]
    struct Usage {
        user: Timeval,
        system: Timeval,
        counters: [c_long; 14],
    }
    unsafe extern "C" {
        fn getrusage(who: i32, usage: *mut Usage) -> i32;
    }
    let mut u = std::mem::MaybeUninit::<Usage>::uninit();
    assert_eq!(unsafe { getrusage(0, u.as_mut_ptr()) }, 0);
    unsafe { u.assume_init() }.counters[0]
}
