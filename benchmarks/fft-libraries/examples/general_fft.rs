//! Standalone timings with immutable inputs, normalized inverses and preallocated storage.
use fft_research::kernels::{
    Algorithm, Complex as C, ComplexNdPlan, ConvolutionPlan, Cpu, KernelFloat, Real, RealNdPlan,
    RealPlan, SpectrumOrder,
};
use realfft::{ComplexToReal, RealFftPlanner, RealToComplex};
use rustfft::{Fft, FftNum, FftPlanner, num_complex::Complex as Z};
use std::{hint::black_box, sync::Arc, time::Instant};
#[cfg(target_os = "macos")]
#[path = "../../../examples/audio_stft/accelerate.rs"]
mod accelerate;
#[cfg(target_os = "macos")]
#[path = "general_fft/apple.rs"]
mod apple;
#[cfg(target_os = "macos")]
use apple::Sample as Platform;
#[cfg(not(target_os = "macos"))]
trait Platform {}
#[cfg(not(target_os = "macos"))]
impl<T> Platform for T {}
#[path = "../../../examples/support/allocations.rs"]
mod allocations;
const ALG: Algorithm = Algorithm::Newton8;
trait Sample: KernelFloat + FftNum + Platform {}
impl<T: KernelFloat + FftNum + Platform> Sample for T {}
fn val<T: Real>(v: f64) -> T {
    T::from_f64(v)
}
fn data<T: Sample>(i: usize) -> T {
    let mut v = (i as u32).wrapping_mul(747796405).wrapping_add(2891336453);
    v = ((v >> ((v >> 28) + 4)) ^ v).wrapping_mul(277803737);
    val(f64::from((v >> 22) ^ v) / f64::from(u32::MAX) - 0.5)
}
fn ext_mut<T: Sample>(x: &mut [C<T>]) -> &mut [Z<T>] {
    // Both types are repr(C) pairs of T. The unique reborrow covers the same elements.
    unsafe { std::slice::from_raw_parts_mut(x.as_mut_ptr().cast(), x.len()) }
}
fn ext<T: Sample>(x: &[C<T>]) -> &[Z<T>] {
    // Both complex representations have the same repr(C) scalar fields.
    unsafe { std::slice::from_raw_parts(x.as_ptr().cast(), x.len()) }
}
struct Axis<T: Sample> {
    f: Arc<dyn Fft<T>>,
    stride: usize,
    row: Vec<Z<T>>,
    work: Vec<Z<T>>,
}
impl<T: Sample> Axis<T> {
    fn run(&mut self, x: &mut [Z<T>]) {
        let n = self.f.len();
        if self.stride == 1 {
            self.f.process_with_scratch(x, &mut self.work);
            return;
        }
        for p in x.chunks_exact_mut(n * self.stride) {
            for c in 0..self.stride {
                for (j, z) in self.row.iter_mut().enumerate() {
                    *z = p[j * self.stride + c];
                }
                self.f.process_with_scratch(&mut self.row, &mut self.work);
                for (j, &z) in self.row.iter().enumerate() {
                    p[j * self.stride + c] = z;
                }
            }
        }
    }
}
fn axes<T: Sample>(shape: &[usize], mut stride: usize, inv: bool) -> Vec<Axis<T>> {
    let mut planner = FftPlanner::new();
    shape
        .iter()
        .rev()
        .map(|&n| {
            let f = if inv {
                planner.plan_fft_inverse(n)
            } else {
                planner.plan_fft_forward(n)
            };
            let work = vec![Z::default(); f.get_inplace_scratch_len()];
            let axis = Axis {
                f,
                stride,
                row: vec![Z::default(); n],
                work,
            };
            stride *= n;
            axis
        })
        .collect()
}
fn rotate<T: Copy>(src: &[T], dst: &mut [T], rows: usize, inv: bool) {
    let cols = src.len() / rows;
    for r0 in (0..rows).step_by(16) {
        for c0 in (0..cols).step_by(16) {
            for r in r0..(r0 + 16).min(rows) {
                for c in c0..(c0 + 16).min(cols) {
                    if inv {
                        dst[r * cols + c] = src[c * rows + r];
                    } else {
                        dst[c * rows + r] = src[r * cols + c];
                    }
                }
            }
        }
    }
}
struct ExternalReal<T: Sample> {
    f: Arc<dyn RealToComplex<T>>,
    i: Arc<dyn ComplexToReal<T>>,
    real: Vec<T>,
    freq: Vec<Z<T>>,
    work: Vec<Z<T>>,
    plane: Vec<C<T>>,
    af: Vec<Axis<T>>,
    ai: Vec<Axis<T>>,
    rows: usize,
    trans: bool,
    vol: usize,
}
impl<T: Sample> ExternalReal<T> {
    fn new(shape: &[usize], trans: bool) -> Self {
        let (&n, outer) = shape.split_last().unwrap();
        let vol: usize = shape.iter().product();
        let size = vol / n * (n / 2 + 1);
        let mut p = RealFftPlanner::new();
        let f = p.plan_fft_forward(n);
        let i = p.plan_fft_inverse(n);
        let work = vec![Z::default(); f.get_scratch_len().max(i.get_scratch_len())];
        Self {
            f,
            i,
            real: vec![T::default(); n],
            freq: vec![Z::default(); n / 2 + 1],
            work,
            plane: vec![C::default(); size],
            af: axes(outer, n / 2 + 1, false),
            ai: axes(outer, n / 2 + 1, true),
            rows: shape[0],
            trans,
            vol,
        }
    }
    fn forward(&mut self, x: &[T], y: &mut [C<T>]) {
        let n = self.real.len();
        let m = self.plane.len();
        for (v, o) in x.chunks_exact(self.vol).zip(y.chunks_exact_mut(m)) {
            let dst = if self.trans {
                &mut self.plane[..]
            } else {
                &mut *o
            };
            for (row, bins) in v.chunks_exact(n).zip(dst.chunks_exact_mut(n / 2 + 1)) {
                self.real.copy_from_slice(row);
                self.f
                    .process_with_scratch(&mut self.real, ext_mut(bins), &mut self.work)
                    .unwrap();
            }
            for a in &mut self.af {
                a.run(ext_mut(dst));
            }
            if self.trans {
                rotate(&self.plane, o, self.rows, false);
            }
        }
    }
    fn inverse(&mut self, y: &[C<T>], x: &mut [T]) {
        let n = self.real.len();
        let m = self.plane.len();
        let norm: T = val(1. / self.vol as f64);
        for (src, dst) in y.chunks_exact(m).zip(x.chunks_exact_mut(self.vol)) {
            let src = if self.ai.is_empty() {
                src
            } else {
                if self.trans {
                    rotate(src, &mut self.plane, self.rows, true);
                } else {
                    self.plane.copy_from_slice(src);
                }
                for a in &mut self.ai {
                    a.run(ext_mut(&mut self.plane));
                }
                &self.plane
            };
            for (bins, row) in src.chunks_exact(n / 2 + 1).zip(dst.chunks_exact_mut(n)) {
                for (v, z) in self.freq.iter_mut().zip(bins) {
                    *v = Z::new(z.re, z.im);
                }
                self.freq[0].im = T::default();
                if n % 2 == 0 {
                    self.freq[n / 2].im = T::default();
                }
                self.i
                    .process_with_scratch(&mut self.freq, row, &mut self.work)
                    .unwrap();
                for v in row {
                    *v = *v * norm;
                }
            }
        }
    }
}
type Case<'a, I, O> = (&'static str, Box<dyn FnMut(&[I], &mut [O]) + 'a>);
struct Cell<'a> {
    kind: &'a str,
    shape: &'a [usize],
    batch: usize,
    order: SpectrumOrder,
    trial: usize,
    bits: usize,
}
impl Cell<'_> {
    fn measure<I, O: Copy + Default>(
        &self,
        dir: &str,
        x: &[I],
        len: usize,
        mut cases: Vec<Case<'_, I, O>>,
        components: impl Fn(O) -> (f64, f64),
    ) {
        let (first, rest) = cases.split_first_mut().unwrap();
        let mut expected = vec![O::default(); len];
        (first.1)(x, &mut expected);
        let mut out = vec![O::default(); len];
        let mut errs = vec![0.0];
        for (_, p) in rest {
            p(x, &mut out);
            let (mut e, mut d) = (0., 0.);
            for (&v, &w) in out.iter().zip(&expected) {
                let (ar, ai) = components(v);
                let (br, bi) = components(w);
                e += (ar - br).powi(2) + (ai - bi).powi(2);
                d += br * br + bi * bi;
            }
            let rel: f64 = (e / d).sqrt();
            assert!(rel < if self.bits == 32 { 4e-6 } else { 4e-13 }, "{rel}");
            errs.push(rel);
        }
        let count = cases.len();
        let mut times = vec![Vec::new(); count];
        let reps = 131072usize.div_ceil(self.shape.iter().product::<usize>() * self.batch);
        for r in 0..7 {
            for j in 0..count {
                let idx = if self.trial % 2 == 0 {
                    (r + j) % count
                } else {
                    count - 1 - (r + j) % count
                };
                let p = &mut cases[idx].1;
                p(x, &mut out);
                let before = allocations::calls();
                let timer = Instant::now();
                for _ in 0..reps {
                    p(black_box(x), black_box(&mut out));
                    black_box(&out);
                }
                let elapsed = timer.elapsed().as_nanos();
                assert_eq!(
                    allocations::calls(),
                    before,
                    "allocation during timed transform"
                );
                times[idx].push(elapsed);
            }
        }
        let layout = if self.order == SpectrumOrder::Natural {
            "natural"
        } else {
            "transposed"
        };
        for (i, (name, _)) in cases.into_iter().enumerate() {
            println!(
                "{{\"kind\":\"{}\",\"shape\":{:?},\"batch\":{},\"bits\":{},\"order\":\"{}\",\"direction\":\"{}\",\"method\":\"{}\",\"trial\":{},\"reps\":{},\"allocations\":0,\"relative_l2_vs_control\":{:.9e},\"batches_ns\":{:?}}}",
                self.kind,
                self.shape,
                self.batch,
                self.bits,
                layout,
                dir,
                name,
                self.trial,
                reps,
                errs[i],
                times[i]
            );
        }
    }
    fn real<T: Sample>(&self) {
        #[cfg(target_os = "macos")]
        assert_eq!(T::BITS, self.bits);
        let vol = self.shape.iter().product::<usize>();
        let trans = self.order == SpectrumOrder::Transposed;
        let mut nd = RealNdPlan::<T>::with_order(self.shape, self.order, ALG, Cpu::Auto).unwrap();
        let mut batch =
            RealPlan::new(*self.shape.last().unwrap(), self.batch, ALG, Cpu::Auto).unwrap();
        let n = vol * self.batch;
        let m = nd.bins_per_volume() * self.batch;
        let time: Vec<T> = (0..n).map(data).collect();
        let mut ext = ExternalReal::new(self.shape, trans);
        let mut f: Vec<Case<'_, T, C<T>>> =
            vec![("realfft-rustfft", Box::new(|x, y| ext.forward(x, y)))];
        if self.shape.len() == 1 {
            f.push(("library", Box::new(|x, y| batch.forward(x, y))));
            f.push(("individual-rows", Box::new(|x, y| nd.forward(x, y))));
        } else {
            f.push(("library", Box::new(|x, y| nd.forward(x, y))));
        }
        #[cfg(target_os = "macos")]
        if let Some(mut p) = apple::Apple::new(self.shape, true, trans) {
            f.push(("vdsp-2d", Box::new(move |x, y| p.forward(x, y))));
        }
        #[cfg(target_os = "macos")]
        if self.shape.len() == 1 && vol >= 8 && vol.is_power_of_two() {
            let mut p = accelerate::Vdsp::new(vol);
            f.push((
                "vdsp-rows",
                Box::new(move |x, y| {
                    for (a, b) in x.chunks_exact(vol).zip(y.chunks_exact_mut(vol / 2 + 1)) {
                        p.forward(a, b);
                    }
                }),
            ));
        }
        self.measure("forward", &time, m, f, |z| (z.re.into(), z.im.into()));
        let mut bins = vec![C::<T>::default(); m];
        let other: Vec<T> = (0..n).map(|i| data(i + 153)).collect();
        ext.forward(&other, &mut bins);
        let mut inv: Vec<Case<'_, C<T>, T>> =
            vec![("realfft-rustfft", Box::new(|y, x| ext.inverse(y, x)))];
        if self.shape.len() == 1 {
            inv.push(("library", Box::new(|y, x| batch.inverse(y, x))));
            inv.push(("individual-rows", Box::new(|y, x| nd.inverse(y, x))));
        } else {
            inv.push(("library", Box::new(|y, x| nd.inverse(y, x))));
        }
        #[cfg(target_os = "macos")]
        if let Some(mut p) = apple::Apple::new(self.shape, true, trans) {
            inv.push(("vdsp-2d", Box::new(move |y, x| p.inverse(y, x))));
        }
        #[cfg(target_os = "macos")]
        if self.shape.len() == 1 && vol >= 8 && vol.is_power_of_two() {
            let mut p = accelerate::Vdsp::new(vol);
            inv.push((
                "vdsp-rows",
                Box::new(move |y, x| {
                    for (a, b) in y.chunks_exact(vol / 2 + 1).zip(x.chunks_exact_mut(vol)) {
                        p.inverse(a, b);
                    }
                }),
            ));
        }
        self.measure("inverse", &bins, n, inv, |v| (v.into(), 0.));
    }
    fn complex<T: Sample>(&self) {
        let vol: usize = self.shape.iter().product();
        let n = vol * self.batch;
        let src: Vec<_> = (0..n)
            .map(|i| C::<T> {
                re: data(i * 2),
                im: data(i * 2 + 1),
            })
            .collect();
        let mut local = ComplexNdPlan::with_order(self.shape, self.order, ALG, Cpu::Auto).unwrap();
        let trans = self.order == SpectrumOrder::Transposed;
        let rows = self.shape[0];
        for inv in [false, true] {
            let mut ax = axes(self.shape, 1, inv);
            let mut immutable = vec![Z::default(); ax[0].f.get_immutable_scratch_len()];
            let mut tmp = vec![C::default(); vol];
            let norm: T = val(1. / vol as f64);
            let control = move |x: &[C<T>], out: &mut [C<T>]| {
                if ax.len() == 1 {
                    ax[0]
                        .f
                        .process_immutable_with_scratch(ext(x), ext_mut(out), &mut immutable);
                    if inv {
                        for z in out {
                            z.re = z.re * norm;
                            z.im = z.im * norm;
                        }
                    }
                    return;
                }
                for (src, dst) in x.chunks_exact(vol).zip(out.chunks_exact_mut(vol)) {
                    let plane = if trans && !inv {
                        &mut tmp[..]
                    } else {
                        &mut *dst
                    };
                    if trans && inv {
                        rotate(src, plane, rows, true);
                        ax[0].run(ext_mut(plane));
                    } else {
                        ax[0].f.process_immutable_with_scratch(
                            ext(src),
                            ext_mut(plane),
                            &mut immutable,
                        );
                    }
                    for a in &mut ax[1..] {
                        a.run(ext_mut(plane));
                    }
                    if inv {
                        for z in plane {
                            z.re = z.re * norm;
                            z.im = z.im * norm;
                        }
                    }
                    if trans && !inv {
                        rotate(&tmp, dst, rows, false);
                    }
                }
            };
            let run = |x: &[C<T>], y: &mut [C<T>]| {
                if inv {
                    local.inverse(x, y)
                } else {
                    local.forward(x, y)
                }
            };
            let controls: Vec<Case<'_, C<T>, C<T>>> =
                vec![("rustfft", Box::new(control)), ("library", Box::new(run))];
            #[cfg(target_os = "macos")]
            let controls = {
                let mut v = controls;
                if let Some(mut p) = apple::Apple::new(self.shape, false, trans) {
                    let name = if self.shape.len() == 1 {
                        "vdsp-rows"
                    } else {
                        "vdsp-2d"
                    };
                    v.push((name, Box::new(move |x, y| p.complex(x, y, inv))));
                }
                v
            };
            self.measure(
                if inv { "inverse" } else { "forward" },
                &src,
                n,
                controls,
                |z| (z.re.into(), z.im.into()),
            );
        }
    }
    fn convolution<T: Sample>(&self) {
        let n = self.shape[0];
        let x: Vec<T> = (0..n).map(data).collect();
        let kernel: Vec<T> = (n..2 * n).map(data).collect();
        let mut plan = ConvolutionPlan::circular(&kernel, ALG, Cpu::Auto).unwrap();
        let mut fft = RealPlan::new(n, 1, ALG, Cpu::Auto).unwrap();
        let mut response = vec![C::default(); n / 2 + 1];
        fft.forward(&kernel, &mut response);
        let mut bins = response.clone();
        let reference = |x: &[T], out: &mut [T]| {
            fft.forward(x, &mut bins);
            for (z, &w) in bins.iter_mut().zip(&response) {
                *z = C {
                    re: z.re * w.re - z.im * w.im,
                    im: z.re * w.im + z.im * w.re,
                };
            }
            fft.inverse(&bins, out);
        };
        self.measure(
            "apply",
            &x,
            n,
            vec![
                ("separate-product", Box::new(reference)),
                ("library", Box::new(|x, y| plan.apply(x, y))),
            ],
            |v| (v.into(), 0.),
        );
    }
}
fn run<T: Sample>(trial: usize, bits: usize) {
    let mut cases = vec![
        (vec![16], 32),
        (vec![32], 32),
        (vec![64], 32),
        (vec![128], 32),
        (vec![257], 7),
        (vec![2048], 32),
        (vec![64, 96], 3),
        (vec![64, 128], 3),
        (vec![256, 256], 1),
        (vec![1024, 1024], 1),
        (vec![16, 24, 32], 2),
    ];
    if trial % 2 == 1 {
        cases.reverse();
    }
    for (shape, batch) in cases {
        for order in [SpectrumOrder::Natural, SpectrumOrder::Transposed] {
            if shape.len() == 1 && order == SpectrumOrder::Transposed {
                continue;
            }
            let mut cell = Cell {
                kind: "real",
                shape: &shape,
                batch,
                order,
                trial,
                bits,
            };
            cell.real::<T>();
            if shape.len() > 1 || shape[0] >= 257 {
                cell.kind = "complex";
                cell.complex::<T>();
            }
        }
    }
    let mut complex_lengths = [8, 17, 64, 128, 256, 480, 1009, 2048, 65536, 1048576];
    if trial % 2 == 1 {
        complex_lengths.reverse();
    }
    for n in complex_lengths {
        Cell {
            kind: "complex",
            shape: &[n],
            batch: 1,
            order: SpectrumOrder::Natural,
            trial,
            bits,
        }
        .complex::<T>();
    }
    for n in [480, 2048, 65536] {
        Cell {
            kind: "convolution",
            shape: &[n],
            batch: 1,
            order: SpectrumOrder::Natural,
            trial,
            bits,
        }
        .convolution::<T>();
    }
}
fn main() {
    let trial = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "0".to_string())
        .parse()
        .unwrap();
    if trial % 2 == 0 {
        run::<f32>(trial, 32);
        run::<f64>(trial, 64);
    } else {
        run::<f64>(trial, 64);
        run::<f32>(trial, 32);
    }
}
