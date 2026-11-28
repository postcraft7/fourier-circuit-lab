//! Optional library controls using the lab's exact image fixture, timing loop and crop.
#[allow(dead_code)]
#[path = "../../../examples/image_hybrid.rs"]
mod image;
use image::{Backend, Grid};
#[cfg(all(feature = "fftw", target_os = "macos"))]
#[path = "../../../examples/image_hybrid/fftw.rs"]
mod fftw;
use realfft::{ComplexToReal, RealFftPlanner, RealToComplex};
use rustfft::{Fft, FftPlanner, num_complex::Complex32 as C};
use std::sync::Arc;

struct Plane<const REAL: bool> {
    stride: usize,
    z: Vec<C>,
}
impl<const REAL: bool> Grid for Plane<REAL> {
    fn zeroed(n: usize) -> Self {
        let stride = if REAL { n / 2 + 1 } else { n };
        Self {
            stride,
            z: vec![C::default(); stride * n],
        }
    }
    fn clear(&mut self) {
        self.z.fill(C::default());
    }
    fn write_row(&mut self, y: usize, x: usize, src: &[f32]) {
        let row = &mut self.z[y * self.stride..][..self.stride];
        for (i, &v) in (x..).zip(src) {
            if REAL {
                if i % 2 == 0 {
                    row[i / 2].re = v;
                } else {
                    row[i / 2].im = v;
                }
            } else {
                row[i].re = v;
            }
        }
    }
    fn read_row(&self, y: usize, x: usize, out: &mut [f32]) {
        let row = &self.z[y * self.stride..][..self.stride];
        for (i, v) in (x..).zip(out) {
            *v = if REAL {
                if i % 2 == 0 {
                    row[i / 2].re
                } else {
                    row[i / 2].im
                }
            } else {
                row[i].re
            };
        }
    }
    fn multiply(&mut self, h: &Self) {
        for (a, b) in self.z.iter_mut().zip(&h.z) {
            *a *= *b;
        }
    }
    fn bytes(&self) -> usize {
        size_of_val(self.z.as_slice())
    }
}
struct Library<const REAL: bool> {
    n: usize,
    fwd: Arc<dyn Fft<f32>>,
    inv: Arc<dyn Fft<f32>>,
    r2c: Option<Arc<dyn RealToComplex<f32>>>,
    c2r: Option<Arc<dyn ComplexToReal<f32>>>,
    line: Vec<C>,
    time: Vec<f32>,
    scratch: Vec<C>,
}
impl<const REAL: bool> Library<REAL> {
    fn new(n: usize) -> Self {
        let mut p = FftPlanner::new();
        let fwd = p.plan_fft_forward(n);
        let inv = p.plan_fft_inverse(n);
        let mut rp = RealFftPlanner::new();
        let r2c = REAL.then(|| rp.plan_fft_forward(n));
        let c2r = REAL.then(|| rp.plan_fft_inverse(n));
        let size = fwd
            .get_inplace_scratch_len()
            .max(inv.get_inplace_scratch_len())
            .max(r2c.as_ref().map_or(0, |p| p.get_scratch_len()))
            .max(c2r.as_ref().map_or(0, |p| p.get_scratch_len()));
        Self {
            n,
            fwd,
            inv,
            r2c,
            c2r,
            line: vec![C::default(); n],
            time: vec![0.; if REAL { n } else { 0 }],
            scratch: vec![C::default(); size],
        }
    }
    fn columns(&mut self, p: &mut Plane<REAL>, inverse: bool) {
        for k in 0..p.stride {
            for (a, row) in self.line.iter_mut().zip(p.z.chunks_exact(p.stride)) {
                *a = row[k];
            }
            (if inverse { &self.inv } else { &self.fwd })
                .process_with_scratch(&mut self.line, &mut self.scratch);
            for (&a, row) in self.line.iter().zip(p.z.chunks_exact_mut(p.stride)) {
                row[k] = a;
            }
        }
    }
}
impl<const REAL: bool> Backend for Library<REAL> {
    type Plane = Plane<REAL>;
    fn forward(&mut self, p: &mut Plane<REAL>) {
        for row in p.z.chunks_exact_mut(p.stride) {
            if let Some(plan) = &self.r2c {
                for (t, z) in self.time.as_chunks_mut::<2>().0.iter_mut().zip(&*row) {
                    *t = [z.re, z.im];
                }
                plan.process_with_scratch(&mut self.time, row, &mut self.scratch)
                    .unwrap();
            } else {
                self.fwd.process_with_scratch(row, &mut self.scratch);
            }
        }
        self.columns(p, false);
    }
    fn inverse(&mut self, p: &mut Plane<REAL>) {
        self.columns(p, true);
        for row in p.z.chunks_exact_mut(p.stride) {
            if let Some(plan) = &self.c2r {
                row[0].im = 0.;
                row[self.n / 2].im = 0.;
                plan.process_with_scratch(row, &mut self.time, &mut self.scratch)
                    .unwrap();
                for (z, t) in row.iter_mut().zip(self.time.as_chunks::<2>().0) {
                    *z = C::new(t[0], t[1]);
                }
            } else {
                self.inv.process_with_scratch(row, &mut self.scratch);
            }
        }
    }
    fn prepare_kernel(&mut self, p: &mut Plane<REAL>) {
        self.forward(p);
        let scale = 1. / (self.n * self.n) as f32;
        for z in &mut p.z {
            *z *= scale;
        }
    }
    fn fixed_bytes(&self) -> usize {
        size_of_val(self.line.as_slice())
            + size_of_val(self.time.as_slice())
            + size_of_val(self.scratch.as_slice())
    }
    fn transient_bytes(&self) -> usize {
        0
    }
}
fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [action, method, side, kernel, tile] = args.as_slice() else {
        panic!("expected check|bench METHOD SIDE K TILE");
    };
    assert!(matches!(action.as_str(), "check" | "bench"));
    let (n, k, l) = (
        side.parse().unwrap(),
        kernel.parse().unwrap(),
        tile.parse().unwrap(),
    );
    let check = action == "check";
    match method.as_str() {
        "rustfft" => image::study_backend(|| Library::<false>::new(l), method, n, k, l, check),
        "realfft" => image::study_backend(|| Library::<true>::new(l), method, n, k, l, check),
        #[cfg(all(feature = "fftw", target_os = "macos"))]
        "fftw" => image::study_backend(fftw::Fftw2d::default, method, n, k, l, check),
        _ => panic!("unknown image library"),
    }
}
