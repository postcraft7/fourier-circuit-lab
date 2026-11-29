//! Reused, natural-order real FFTs. Each method reads the same immutable input
//! and writes the same caller-owned output. See scripts/fft_range.py for the grid.
use fft_research::kernels::{Algorithm, Complex, Cpu, Fft, KernelFloat, Real, RealPlan};
use realfft::{RealFftPlanner, num_complex::Complex as External};
use rustfft::FftNum;
use std::{hint::black_box, time::Instant};

#[cfg(target_os = "macos")]
#[allow(dead_code)]
#[path = "../../../examples/audio_stft/accelerate.rs"]
mod accelerate;

#[cfg(target_os = "macos")]
use accelerate::Sample as PlatformSample;
#[cfg(all(windows, feature = "fftw"))]
#[path = "real_range/fftw.rs"]
mod fftw;
#[cfg(all(windows, feature = "fftw"))]
use fftw::Sample as PlatformSample;
#[cfg(not(any(target_os = "macos", all(windows, feature = "fftw"))))]
trait PlatformSample {}
#[cfg(not(any(target_os = "macos", all(windows, feature = "fftw"))))]
impl<T> PlatformSample for T {}

trait Sample: KernelFloat + FftNum + PlatformSample {}
impl<T: KernelFloat + FftNum + PlatformSample> Sample for T {}

struct Options {
    sizes: Vec<usize>,
    rounds: usize,
    points: usize,
    order: usize,
    bits: String,
    direction: String,
    methods: String,
}

impl Options {
    fn read() -> Self {
        let args: Vec<_> = std::env::args().skip(1).collect();
        let at = |i, default| args.get(i).map_or(default, String::as_str);
        let low: u32 = at(0, "6").parse().expect("min log2");
        let high: u32 = at(1, "20").parse().expect("max log2");
        assert!(low <= high && high <= 20);
        let sizes = if let Some(list) = args.get(8) {
            list.split(',')
                .map(|s| s.parse::<usize>().expect("length"))
                .collect()
        } else {
            (low..=high).map(|log| 1 << log).collect()
        };
        let o = Self {
            sizes,
            rounds: at(2, "4").parse().expect("rounds"),
            points: at(3, "262144").parse().expect("points per batch"),
            order: at(4, "0").parse().expect("order"),
            bits: at(5, "both").to_owned(),
            direction: at(6, "both").to_owned(),
            methods: at(7, "all").to_owned(),
        };
        assert!(
            args.len() <= 9
                && o.sizes.iter().all(|n| (1..=(1 << 20)).contains(n))
                && !o
                    .sizes
                    .iter()
                    .enumerate()
                    .any(|(i, n)| o.sizes[..i].contains(n))
                && o.points > 0
                && o.rounds > 0
                && ["32", "64", "both"].contains(&o.bits.as_str())
                && ["forward", "inverse", "both"].contains(&o.direction.as_str())
                && (o.methods == "all"
                    || o.methods
                        .split(',')
                        .all(|m| ["classical", "newton8", "realfft"].contains(&m)
                            || (m == "vdsp" && cfg!(target_os = "macos"))
                            || (["fftw-estimate", "fftw-measure"].contains(&m)
                                && cfg!(all(windows, feature = "fftw"))))),
            "real_range MIN_LOG2 MAX_LOG2 ROUNDS POINTS_PER_BATCH ORDER [32|64|both] [forward|inverse|both] [all|comma-separated methods] [comma-separated lengths]"
        );
        o
    }

    fn includes(&self, method: &str) -> bool {
        self.methods == "all" || self.methods.split(',').any(|m| m == method)
    }
}

type Case<I, O> = (&'static str, Box<dyn FnMut(&[I], &mut [O])>);
const ALGORITHMS: [(&str, Algorithm); 2] = [
    ("classical", Algorithm::Classical),
    ("newton8", Algorithm::Newton8),
];

fn forward<T: Sample>(
    cell: Cell<'_>,
    _x: &mut [T],
    _y: &mut [Complex<T>],
) -> Vec<Case<T, Complex<T>>> {
    let n = cell.n;
    let mut cases: Vec<Case<T, Complex<T>>> = Vec::new();
    for (name, algorithm) in ALGORITHMS {
        if let Some(mut p) = cell.local_plan(name, algorithm) {
            cases.push((name, Box::new(move |x, bins| p.forward(x, bins))));
        }
    }
    if cell.options.includes("realfft") {
        let p = RealFftPlanner::<T>::new().plan_fft_forward(n);
        let mut work = p.make_input_vec();
        let mut scratch = p.make_scratch_vec();
        cases.push((
            "realfft",
            Box::new(move |x, bins| {
                work.copy_from_slice(x);
                // Both complex representations are repr(C) with precisely two T fields.
                // Reborrow the caller's output so all timed writes use the same address.
                let external =
                    unsafe { std::slice::from_raw_parts_mut(bins.as_mut_ptr().cast(), bins.len()) };
                p.process_with_scratch(&mut work, external, &mut scratch)
                    .unwrap();
            }),
        ));
    }
    #[cfg(target_os = "macos")]
    if cell.vdsp_available() {
        let mut p = accelerate::Vdsp::new(n);
        cases.push(("vdsp", Box::new(move |x, bins| p.forward(x, bins))));
    }
    #[cfg(all(windows, feature = "fftw"))]
    for method in ["fftw-estimate", "fftw-measure"] {
        // "all" includes the quick planner. MEASURE is explicitly opt-in.
        if (method != "fftw-measure" || cell.options.methods != "all")
            && cell.options.includes(method)
        {
            cases.push(fftw::forward(method, _x, _y));
        }
    }
    cases
}

fn inverse<T: Sample>(
    cell: Cell<'_>,
    _y: &mut [Complex<T>],
    _x: &mut [T],
) -> Vec<Case<Complex<T>, T>> {
    let n = cell.n;
    let mut cases: Vec<Case<Complex<T>, T>> = Vec::new();
    for (name, algorithm) in ALGORITHMS {
        if let Some(mut p) = cell.local_plan(name, algorithm) {
            cases.push((name, Box::new(move |bins, x| p.inverse(bins, x))));
        }
    }
    if cell.options.includes("realfft") {
        let p = RealFftPlanner::<T>::new().plan_fft_inverse(n);
        let mut work = p.make_input_vec();
        let mut scratch = p.make_scratch_vec();
        let scale = <T as Real>::from_f64(1. / n as f64);
        cases.push((
            "realfft",
            Box::new(move |bins, x| {
                // The plan consumes its input. Preserve the caller's bins inside the timing.
                for (dst, b) in work.iter_mut().zip(bins) {
                    *dst = External::new(b.re, b.im);
                }
                p.process_with_scratch(&mut work, x, &mut scratch).unwrap();
                for v in x {
                    *v = *v * scale;
                }
            }),
        ));
    }
    #[cfg(target_os = "macos")]
    if cell.vdsp_available() {
        let mut p = accelerate::Vdsp::new(n);
        cases.push(("vdsp", Box::new(move |bins, x| p.inverse(bins, x))));
    }
    #[cfg(all(windows, feature = "fftw"))]
    for method in ["fftw-estimate", "fftw-measure"] {
        // "all" includes the quick planner. MEASURE is explicitly opt-in.
        if (method != "fftw-measure" || cell.options.methods != "all")
            && cell.options.includes(method)
        {
            cases.push(fftw::inverse(method, _y, _x));
        }
    }
    cases
}

fn product(a: Complex, b: Complex) -> Complex {
    Complex {
        re: a.re * b.re - a.im * b.im,
        im: a.re * b.im + a.im * b.re,
    }
}

fn direct_bin(x: &[Complex], roots: &[Complex], k: usize, scale: f64) -> Complex {
    let mut sum = Complex::<f64>::default();
    let mut phase = 0;
    for &z in x {
        let term = product(z, roots[phase]);
        sum.re += term.re;
        sum.im += term.im;
        phase += k;
        if phase >= x.len() {
            phase -= x.len();
        }
    }
    Complex {
        re: sum.re * scale,
        im: sum.im * scale,
    }
}

// Full-complex f64 oracles, outside timing. The radix-2 implementation shares
// neither packing, native codelets nor planning with the optimized methods.
fn reference(mut x: Vec<Complex>, inverse: bool) -> Vec<Complex> {
    let n = x.len();
    if n.is_power_of_two() && n > 256 {
        Fft::<f64>::new(n).apply(&mut x, inverse);
        return x;
    }
    let sign = if inverse { 1. } else { -1. };
    let scale = if inverse { 1. / n as f64 } else { 1. };
    let roots: Vec<_> = (0..n)
        .map(|j| Complex::<f64>::cis(sign * std::f64::consts::TAU * j as f64 / n as f64))
        .collect();
    if n <= 1024 {
        return (0..n).map(|k| direct_bin(&x, &roots, k, scale)).collect();
    }
    // Evaluate every non-power-of-two bin with a zero-padded full-complex
    // chirp convolution. Check independent sums as well, so its sign, chirps
    // and indexing are audited even if the candidate also uses Bluestein.
    let checkpoints = [0, 1, n / 7, n / 2, n - 1].map(|k| (k, direct_bin(&x, &roots, k, scale)));
    let absolute_bound = 2e-12 * scale * x.iter().map(|z| z.re.hypot(z.im)).sum::<f64>();
    let padded = (2 * n - 1).next_power_of_two();
    let chirp: Vec<_> = (0..n)
        .map(|j| {
            let j = j as u64;
            let phase = j * j % (2 * n as u64);
            Complex::<f64>::cis(sign * std::f64::consts::PI * phase as f64 / n as f64)
        })
        .collect();
    let mut signal = vec![Complex::default(); padded];
    let mut kernel = vec![Complex::default(); padded];
    for (j, (&z, &c)) in x.iter().zip(&chirp).enumerate() {
        signal[j] = product(z, c);
        kernel[j] = Complex {
            re: c.re,
            im: -c.im,
        };
        if j > 0 {
            kernel[padded - j] = kernel[j];
        }
    }
    let fft = Fft::<f64>::new(padded);
    fft.apply(&mut signal, false);
    fft.apply(&mut kernel, false);
    for (a, b) in signal.iter_mut().zip(kernel) {
        *a = product(*a, b);
    }
    fft.apply(&mut signal, true);
    for ((dst, &value), c) in x.iter_mut().zip(&signal).zip(chirp) {
        let z = product(value, c);
        *dst = Complex {
            re: z.re * scale,
            im: z.im * scale,
        };
    }
    for (k, z) in checkpoints {
        assert!(
            (x[k].re - z.re).hypot(x[k].im - z.im) <= absolute_bound,
            "reference disagrees with direct DFT at n={n} k={k}"
        );
    }
    x
}

#[derive(Clone, Copy)]
struct Cell<'a> {
    n: usize,
    bits: u32,
    direction: &'a str,
    options: &'a Options,
}

impl Cell<'_> {
    fn unsupported(&self, method: &str, reason: &str) {
        let Self {
            n,
            bits,
            direction,
            options,
        } = self;
        print!(
            "{n},{bits},{direction},{method},0,,,unsupported,\"{}\"",
            reason.replace('"', "\"\"")
        );
        for _ in 0..options.rounds {
            print!(",");
        }
        println!();
    }

    fn local_plan<T: KernelFloat>(
        &self,
        method: &str,
        algorithm: Algorithm,
    ) -> Option<RealPlan<T>> {
        if !self.options.includes(method) {
            return None;
        }
        match RealPlan::new(self.n, 1, algorithm, Cpu::Auto) {
            Ok(plan) => Some(plan),
            Err(reason) => {
                self.unsupported(method, reason);
                None
            }
        }
    }

    #[cfg(target_os = "macos")]
    fn vdsp_available(&self) -> bool {
        if !self.options.includes("vdsp") {
            return false;
        }
        if self.n.is_power_of_two() && self.n >= 8 {
            return true;
        }
        self.unsupported(
            "vdsp",
            "vDSP radix-2 zrip adapter requires a power of two >= 8",
        );
        false
    }
}

// The 64-element array occupies a multiple of 64 bytes for every sample
// type. The alignment attribute lets FFTW pick its SIMD plan on the same
// addresses used by the Rust kernels, independently of the system allocator.
#[derive(Copy, Clone)]
#[repr(C, align(64))]
struct Aligned<T>([T; 64]);

fn aligned<T>(buf: &mut [Aligned<T>], len: usize) -> &mut [T] {
    assert_eq!(size_of::<Aligned<T>>(), 64 * size_of::<T>());
    assert!(len <= buf.len() * 64);
    // repr(C), no inter-block padding, initialized T elements, exclusive borrow.
    unsafe { std::slice::from_raw_parts_mut(buf.as_mut_ptr().cast(), len) }
}

fn measure<I: Copy + PartialEq, O: Copy>(
    cell: Cell<'_>,
    input: &[I],
    expected: &[Complex],
    sentinel: O,
    to_complex: impl Fn(O) -> Complex,
    plans: impl FnOnce(&mut [I], &mut [O]) -> Vec<Case<I, O>>,
) {
    let Cell {
        n,
        bits,
        direction,
        options: o,
    } = cell;
    let mut src = vec![Aligned([input[0]; 64]); input.len().div_ceil(64)];
    let mut dst = vec![Aligned([sentinel; 64]); expected.len().div_ceil(64)];
    let original = input;
    let input = aligned(&mut src, original.len());
    let out = aligned(&mut dst, expected.len());
    let mut cases = plans(input, out);
    input.copy_from_slice(original);
    let mut errors = Vec::new();
    for (name, plan) in &mut cases {
        out.fill(sentinel);
        plan(input, out);
        assert!(input == original, "{name} modified its input");
        let (mut sum, mut energy, mut max, mut peak) = (0., 0., 0_f64, 0_f64);
        for (&v, b) in out.iter().zip(expected) {
            let v = to_complex(v);
            let d = (v.re - b.re).hypot(v.im - b.im);
            assert!(
                d.is_finite(),
                "{name} n={n} {direction} produced non-finite output"
            );
            sum += d * d;
            energy += b.re * b.re + b.im * b.im;
            max = max.max(d);
            peak = peak.max(b.re.hypot(b.im));
        }
        let relative = (sum / energy).sqrt();
        let tol = if bits == 32 { 3e-6 } else { 3e-13 };
        assert!(
            relative < tol && max < 4. * tol * peak,
            "{name} n={n} f{bits} {direction} relative_l2={relative} max={max} peak={peak}"
        );
        errors.push((relative, max));
    }
    let count = cases.len();
    let mut samples = vec![Vec::with_capacity(o.rounds); count];
    let reps = o.points.div_ceil(n);
    for round in 0..o.rounds {
        for position in 0..count {
            let j = (round + o.order + position) % count;
            let index = if o.order.is_multiple_of(2) {
                j
            } else {
                count - 1 - j
            };
            let (_, plan) = &mut cases[index];
            plan(black_box(input), black_box(&mut *out));
            let start = Instant::now();
            for _ in 0..reps {
                plan(black_box(input), black_box(&mut *out));
                black_box(&*out);
            }
            samples[index].push(start.elapsed().as_nanos());
        }
    }
    for (((name, _), (relative, max)), batches) in cases.into_iter().zip(errors).zip(samples) {
        print!("{n},{bits},{direction},{name},{reps},{relative:.8e},{max:.8e},ok,");
        for ns in batches {
            print!(",{ns}");
        }
        println!();
    }
}

fn run<T: Sample>(n: usize, bits: u32, o: &Options) {
    let cast = <T as Real>::from_f64;
    let nan = cast(f64::NAN);
    let mut directions = ["forward", "inverse"];
    if o.order % 2 == 1 {
        directions.reverse();
    }
    for direction in directions {
        if o.direction != "both" && o.direction != direction {
            continue;
        }
        let cell = Cell {
            n,
            bits,
            direction,
            options: o,
        };
        let mut state = 984_951_u32;
        let mut noise = || {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            f64::from(state) / f64::from(u32::MAX) - 0.5
        };
        if direction == "forward" {
            let x: Vec<T> = (0..n)
                .map(|i| cast(noise() + if i % 2 == 0 { 0.25 } else { -0.125 }))
                .collect();
            let reference = reference(
                x.iter()
                    .map(|&v| Complex {
                        re: v.into(),
                        im: 0.,
                    })
                    .collect(),
                false,
            );
            measure(
                cell,
                &x,
                &reference[..=n / 2],
                Complex { re: nan, im: nan },
                |z| Complex {
                    re: z.re.into(),
                    im: z.im.into(),
                },
                |x, y| forward(cell, x, y),
            );
        } else {
            let bins: Vec<_> = (0..=n / 2)
                .map(|k| Complex {
                    re: cast(noise()),
                    im: if k == 0 || 2 * k == n {
                        T::default()
                    } else {
                        cast(noise())
                    },
                })
                .collect();
            // These spectra are generated independently of every forward transform.
            let full = (0..n)
                .map(|k| {
                    let z = bins[k.min(n - k)];
                    let im: f64 = z.im.into();
                    Complex {
                        re: z.re.into(),
                        im: if k <= n / 2 { im } else { -im },
                    }
                })
                .collect();
            let mut reference = reference(full, true);
            for z in &mut reference {
                z.im = 0.;
            }
            measure(
                cell,
                &bins,
                &reference,
                nan,
                |v| Complex {
                    re: v.into(),
                    im: 0.,
                },
                |y, x| inverse(cell, y, x),
            );
        }
    }
}

fn main() {
    let o = Options::read();
    print!("n,bits,direction,method,reps,relative_l2,max_abs_error,status,reason");
    for r in 0..o.rounds {
        print!(",batch{r}_ns");
    }
    println!();
    let mut sizes = o.sizes.clone();
    let mut precisions = [32, 64];
    if o.order % 2 == 1 {
        sizes.reverse();
        precisions.reverse();
    }
    for n in sizes {
        for bits in precisions {
            if o.bits == "both" || o.bits == bits.to_string() {
                match bits {
                    32 => run::<f32>(n, bits, &o),
                    64 => run::<f64>(n, bits, &o),
                    _ => unreachable!(),
                }
            }
        }
    }
}
