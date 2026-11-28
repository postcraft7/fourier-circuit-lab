//! Centered binary32 2D convolution, using one shared overlap-save schedule.
#[path = "support/allocations.rs"]
mod allocations;
#[cfg(target_os = "macos")]
#[path = "image_hybrid/apple.rs"]
mod apple;
#[cfg(all(windows, feature = "fftw"))]
#[path = "image_hybrid/fftw.rs"]
mod fftw;
use fft_research::kernels::Variant;
#[path = "image_hybrid/rust_fft.rs"]
mod rust_fft;
#[cfg(windows)]
#[path = "image_hybrid/windows.rs"]
mod windows;
use rust_fft::Rust2d;
use std::{env, error::Error, hint::black_box, time::Instant};

pub trait Grid {
    fn zeroed(side: usize) -> Self;
    fn clear(&mut self);
    fn write_row(&mut self, y: usize, x: usize, src: &[f32]);
    fn read_row(&self, y: usize, x: usize, out: &mut [f32]);
    fn multiply(&mut self, rhs: &Self);
    fn bytes(&self) -> usize;
}
pub trait Backend {
    type Plane: Grid;
    fn forward(&mut self, p: &mut Self::Plane);
    fn inverse(&mut self, p: &mut Self::Plane);
    fn prepare_kernel(&mut self, p: &mut Self::Plane) {
        self.forward(p);
    }
    fn fixed_bytes(&self) -> usize;
    fn transient_bytes(&self) -> usize;
}

struct Fixture {
    n: usize,
    k: usize,
    image: Vec<f32>,
    kernel: Vec<f32>,
}
impl Fixture {
    fn new(n: usize, k: usize) -> Self {
        let mut seed = 79u32;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 17;
            seed ^= seed << 5;
            seed
        };
        let image = (0..n * n).map(|_| (next() & 255) as f32 / 256.).collect();
        let mut kernel: Vec<_> = (0..k * k)
            .map(|_| ((next() % 7) as i32 - 3) as f32 / 256.)
            .collect();
        kernel[0] = 1. / 256.;
        kernel[k + 1] = 1. / 256.;
        kernel[1] = 0.;
        kernel[k] = 0.;
        Self {
            n,
            k,
            image,
            kernel,
        }
    }
    // Exact integer spatial oracle for dyadic input and kernel with denominator 256.
    fn direct(&self) -> Vec<i32> {
        let n = self.n;
        let image: Vec<i32> = self.image.iter().map(|v| (v * 256.) as i32).collect();
        let mut result = vec![0; n * n];
        for (y, row) in result.chunks_exact_mut(n).enumerate() {
            for j in 0..self.k {
                let sy = (y + self.k / 2) as isize - j as isize;
                if !(0..n as isize).contains(&sy) {
                    continue;
                }
                for i in 0..self.k {
                    let dx = (self.k / 2) as isize - i as isize;
                    let start = (-dx).max(0) as usize;
                    let end = n - dx.max(0) as usize;
                    let src = sy as usize * n + start.checked_add_signed(dx).unwrap();
                    let weight = (self.kernel[j * self.k + i] * 256.) as i32;
                    for (o, &v) in row[start..end]
                        .iter_mut()
                        .zip(&image[src..src + end - start])
                    {
                        *o += weight * v;
                    }
                }
            }
        }
        result
    }
}
#[derive(Default)]
struct Phases {
    pack: u128,
    forward: u128,
    product: u128,
    inverse: u128,
    crop: u128,
}

#[inline]
fn lap<const PROFILE: bool>(clock: &mut Option<Instant>, sum: &mut u128) {
    if PROFILE {
        let now = Instant::now();
        *sum += now.duration_since(clock.replace(now).unwrap()).as_nanos();
    }
}
struct Plan<B: Backend> {
    backend: B,
    live: B::Plane,
    kernel: B::Plane,
    n: usize,
    k: usize,
    l: usize,
}
impl<B: Backend> Plan<B> {
    fn new(mut backend: B, f: &Fixture, l: usize) -> Self {
        let mut kernel = B::Plane::zeroed(l);
        for (j, src) in f.kernel.chunks_exact(f.k).enumerate() {
            kernel.write_row(j, 0, src);
        }
        backend.prepare_kernel(&mut kernel);
        Self {
            backend,
            live: B::Plane::zeroed(l),
            kernel,
            n: f.n,
            k: f.k,
            l,
        }
    }
    fn explicit_bytes(&self) -> usize {
        4 * (2 * self.n * self.n + self.k * self.k)
            + self.live.bytes()
            + self.kernel.bytes()
            + self.backend.fixed_bytes()
            + self.backend.transient_bytes()
    }
    fn apply<const PROFILE: bool>(&mut self, image: &[f32], out: &mut [f32]) -> Phases {
        let (n, k, l) = (self.n, self.k, self.l);
        assert_eq!(image.len(), n * n);
        assert_eq!(out.len(), n * n);
        let valid = l - k + 1;
        let radius = k / 2;
        let mut phases = Phases::default();
        let mut last = PROFILE.then(Instant::now);
        for oy in (0..n).step_by(valid) {
            let sy = oy.saturating_sub(radius);
            let top = radius.saturating_sub(oy);
            let height = (n - sy).min(l - top);
            for ox in (0..n).step_by(valid) {
                let sx = ox.saturating_sub(radius);
                let left = radius.saturating_sub(ox);
                let width = (n - sx).min(l - left);
                self.live.clear();
                for j in 0..height {
                    let start = (sy + j) * n + sx;
                    self.live
                        .write_row(top + j, left, &image[start..start + width]);
                }
                lap::<PROFILE>(&mut last, &mut phases.pack);
                self.backend.forward(&mut self.live);
                lap::<PROFILE>(&mut last, &mut phases.forward);
                self.live.multiply(&self.kernel);
                lap::<PROFILE>(&mut last, &mut phases.product);
                self.backend.inverse(&mut self.live);
                lap::<PROFILE>(&mut last, &mut phases.inverse);
                for y in 0..(n - oy).min(valid) {
                    let dest = (oy + y) * n + ox;
                    self.live.read_row(
                        k - 1 + y,
                        k - 1,
                        &mut out[dest..dest + (n - ox).min(valid)],
                    );
                }
                lap::<PROFILE>(&mut last, &mut phases.crop);
            }
        }
        phases
    }
}
fn errors(reference: &[i32], out: &[f32]) -> (f64, f64, f64) {
    assert_eq!(reference.len(), out.len());
    let (mut abs, mut peak, mut sq, mut norm) = (0f64, 0f64, 0f64, 0f64);
    for (&count, &v) in reference.iter().zip(out) {
        assert!(v.is_finite(), "nonfinite output");
        let r = f64::from(count) / 65536.;
        let d = f64::from(v) - r;
        abs = abs.max(d.abs());
        peak = peak.max(r.abs());
        sq += d * d;
        norm += r * r;
    }
    let rel = if norm == 0. {
        assert_eq!(abs, 0.);
        0.
    } else {
        (sq / norm).sqrt()
    };
    assert!(
        rel <= 3e-5 && abs <= 3e-5 * peak.max(1.),
        "image mismatch max={abs} rel={rel}"
    );
    (abs, rel, peak)
}
fn validate<B: Backend>(
    backend: B,
    name: &str,
    case: &str,
    f: &Fixture,
    l: usize,
    reference: &[i32],
) {
    let mut p = Plan::new(backend, f, l);
    let mut out = vec![f32::NAN; f.n * f.n];
    p.apply::<false>(&f.image, &mut out);
    let (abs, rel, peak) = errors(reference, &out);
    let sum: i64 = reference.iter().map(|&v| i64::from(v)).sum();
    println!(
        r#"{{"method":"{name}","fixture":"{case}","pixels":{},"max_abs":{abs:e},"relative_l2":{rel:e},"reference_peak":{peak:e},"reference_sum_units":{sum},"nonfinite":0}}"#,
        out.len()
    );
}
fn validate_all(f: &Fixture, l: usize, case: &str) {
    let reference = f.direct();
    validate(Rust2d::new(l, false), "radix2", case, f, l, &reference);
    validate(Rust2d::new(l, true), "newton8", case, f, l, &reference);
    #[cfg(target_os = "macos")]
    validate(apple::Apple2d::new(l), "vdsp_real", case, f, l, &reference);
    #[cfg(all(windows, feature = "fftw"))]
    validate(fftw::Fftw2d::default(), "fftw_real", case, f, l, &reference);
}
fn bench<B: Backend>(build: impl FnOnce() -> B, f: &Fixture, l: usize) {
    let mut out = vec![0.; f.n * f.n];
    let start = Instant::now();
    let mut plan = Plan::new(build(), f, l);
    let prepared = start.elapsed().as_nanos();
    plan.apply::<false>(black_box(&f.image), black_box(&mut out));
    let first = start.elapsed().as_nanos();
    plan.apply::<false>(black_box(&f.image), black_box(&mut out));
    let mut prefixes = [first, start.elapsed().as_nanos(), 0, 0];
    let samples: [u128; 5] = std::array::from_fn(|i| {
        let clock = Instant::now();
        plan.apply::<false>(black_box(&f.image), black_box(&mut out));
        black_box(&out);
        let elapsed = clock.elapsed().as_nanos();
        if i == 1 {
            prefixes[2] = start.elapsed().as_nanos();
        }
        if i == 4 {
            prefixes[3] = start.elapsed().as_nanos();
        }
        elapsed
    });
    let p = plan.apply::<true>(black_box(&f.image), black_box(&mut out));
    let sum: f64 = out.iter().map(|&v| f64::from(v)).sum();
    #[cfg(target_os = "macos")]
    let rss = apple::peak_rss().to_string();
    #[cfg(windows)]
    let rss = windows::peak_working_set().to_string();
    #[cfg(not(any(target_os = "macos", windows)))]
    let rss = "null";
    println!(
        r#"{{"plan_ns":{prepared},"first_total_ns":{first},"first_batch_ns":{prefixes:?},"reuse_ns":{samples:?},"explicit_bytes":{},"process_max_rss_bytes":{rss},"checksum":{sum:e},"profile_ns":{{"pack":{},"forward":{},"product":{},"inverse":{},"crop":{}}}}}"#,
        plan.explicit_bytes(),
        p.pack,
        p.forward,
        p.product,
        p.inverse,
        p.crop
    );
}
/// Shared exact oracle and end-to-end timer, also used by optional library controls.
pub fn study_backend<B: Backend>(
    build: impl FnOnce() -> B,
    method: &str,
    n: usize,
    k: usize,
    l: usize,
    check: bool,
) {
    assert!((8..=1024).contains(&n) && (3..=63).contains(&k) && k % 2 == 1 && k <= n);
    assert!(l.is_power_of_two() && (8..=2048).contains(&l) && l >= k);
    let mut f = Fixture::new(n, k);
    if check {
        let mut plan = Plan::new(build(), &f, l);
        let mut out = vec![f32::NAN; n * n];
        for case in ["dense", "zero", "impulses", "checkerboard"] {
            if case != "dense" && n != 33 {
                break;
            }
            match case {
                "zero" => f.image.fill(0.),
                "impulses" => {
                    f.image.fill(0.);
                    f.image[0] = 0.5;
                    f.image[n - 1] = -0.25;
                    f.image[(l - k + 1).min(n - 1) * (n + 1)] = 1.;
                    f.image[n * n - 1] = -1.;
                }
                "checkerboard" => {
                    for (i, x) in f.image.iter_mut().enumerate() {
                        *x = if (i / n + i % n).is_multiple_of(2) {
                            1.
                        } else {
                            -1.
                        };
                    }
                }
                _ => (),
            }
            let exact = f.direct();
            plan.apply::<false>(&f.image, &mut out);
            let (abs, rel, peak) = errors(&exact, &out);
            let sum: i64 = exact.iter().map(|&v| i64::from(v)).sum();
            println!(
                r#"{{"method":"{method}","case":"{case}","pixels":{},"reference_sum_units":{sum},"max_abs":{abs:e},"relative_l2":{rel:e},"reference_peak":{peak:e}}}"#,
                n * n
            );
        }
        return;
    }
    let mut out = vec![0.; n * n];
    let start = Instant::now();
    let mut p = Plan::new(build(), &f, l);
    let setup = start.elapsed().as_nanos();
    let before = allocations::calls();
    p.apply::<false>(black_box(&f.image), black_box(&mut out));
    let first = start.elapsed().as_nanos();
    let mut samples = [0u64; 101];
    for z in &mut samples {
        let time = Instant::now();
        p.apply::<false>(black_box(&f.image), black_box(&mut out));
        black_box(&out);
        *z = time.elapsed().as_nanos() as u64;
    }
    let allocs = allocations::calls() - before;
    assert_eq!(allocs, 0, "application allocated after planning");
    let phases = p.apply::<true>(&f.image, &mut out);
    let checksum: f64 = out.iter().map(|&v| f64::from(v)).sum();
    #[cfg(target_os = "macos")]
    let rss = apple::peak_rss();
    #[cfg(windows)]
    let rss = windows::peak_working_set();
    #[cfg(not(any(target_os = "macos", windows)))]
    let rss = 0;
    println!(
        r#"{{"setup_ns":{setup},"first_ns":{first},"samples_ns":{samples:?},"alloc_calls":{allocs},"heap_payload_bytes":{},"rss_bytes":{rss},"sum":{checksum},"phase_ns":[{},{},{},{},{}]}}"#,
        p.explicit_bytes(),
        phases.pack,
        phases.forward,
        phases.product,
        phases.inverse,
        phases.crop
    );
}

fn preview() {
    let f = Fixture::new(128, 63);
    let l = 128;
    let mut p = Plan::new(Rust2d::new(l, true), &f, l);
    let reference = f.direct();
    let mut out = vec![0.; f.n * f.n];
    p.apply::<false>(&f.image, &mut out);
    errors(&reference, &out);
    let pixels: Vec<_> = (48..80)
        .flat_map(|y| (48..80).map(move |x| y * 128 + x))
        .collect();
    let input: Vec<_> = pixels.iter().map(|&i| (256. * f.image[i]) as u8).collect();
    let exact: Vec<_> = pixels.iter().map(|&i| reference[i]).collect();
    let bits: Vec<_> = pixels.iter().map(|&i| out[i].to_bits()).collect();
    println!(
        r#"{{"side":128,"kernel":63,"fft_side":128,"crop_xy":[48,48],"crop_width":32,"input_u8":{input:?},"reference_units":{exact:?},"hybrid_f32_bits":{bits:?}}}"#
    );
}
fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = env::args().skip(1).collect();
    if args.as_slice() == ["preview"] {
        preview();
        return Ok(());
    }
    let [mode, n, k, l] = args.as_slice() else {
        return Err("usage: image_hybrid check|newton8|radix2|vdsp_real|fftw_real SIDE ODD_KERNEL FFT_SIDE, or preview".into());
    };
    let (n, k, l) = (
        n.parse::<usize>()?,
        k.parse::<usize>()?,
        l.parse::<usize>()?,
    );
    if !(8..=1024).contains(&n)
        || !(3..=63).contains(&k)
        || k.is_multiple_of(2)
        || k > n
        || !(8..=2048).contains(&l)
        || !l.is_power_of_two()
        || l < k
    {
        return Err("unsupported image, kernel or FFT side".into());
    }
    if let Some(request) = mode.strip_prefix("p5-") {
        let (action, method) = request
            .split_once('-')
            .ok_or("expected p5-check or p5-bench")?;
        if !matches!(action, "check" | "bench") {
            return Err("unknown phase5 action".into());
        }
        let check = action == "check";
        match method {
            #[cfg(target_os = "macos")]
            "vdsp" => study_backend(|| apple::Apple2d::new(l), method, n, k, l, check),
            #[cfg(all(windows, feature = "fftw"))]
            "fftw" => study_backend(fftw::Fftw2d::default, method, n, k, l, check),
            _ => {
                let (variant, alg) = method
                    .split_once('-')
                    .ok_or("expected variant and algorithm")?;
                let blocked = variant == "v4";
                let lanes = variant == "v4cols";
                let variant = if variant == "v4plain" || lanes {
                    Variant::Fused
                } else {
                    Variant::parse(variant).ok_or("unknown variant")?
                };
                if !matches!(alg, "radix2" | "newton8") {
                    return Err("unknown algorithm".into());
                }
                study_backend(
                    || Rust2d::optimized(l, alg == "newton8", variant, lanes, blocked),
                    method,
                    n,
                    k,
                    l,
                    check,
                );
            }
        }
        return Ok(());
    }
    let mut f = Fixture::new(n, k);
    match mode.as_str() {
        "check" => {
            validate_all(&f, l, "dense");
            if n == 33 {
                rust_fft::check_spectrum();
                f.image.fill(0.);
                validate_all(&f, l, "zero");
                for (y, x, v) in [
                    (0, 0, 1.),
                    (32, 32, -1.),
                    (0, 32, 0.5),
                    (32, 0, -0.25),
                    (12, 12, 0.75),
                ] {
                    f.image[y * n + x] = v;
                }
                validate_all(&f, l, "corner_seam_impulses");
                for (i, x) in f.image.iter_mut().enumerate() {
                    *x = if (i / n + i % n).is_multiple_of(2) {
                        1.
                    } else {
                        -1.
                    };
                }
                validate_all(&f, l, "checkerboard");
            }
        }
        "radix2" | "newton8" => bench(|| Rust2d::new(l, mode == "newton8"), &f, l),
        #[cfg(target_os = "macos")]
        "vdsp_real" => bench(|| apple::Apple2d::new(l), &f, l),
        #[cfg(all(windows, feature = "fftw"))]
        "fftw_real" => bench(fftw::Fftw2d::default, &f, l),
        _ => return Err("unsupported backend or mode".into()),
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn partial_tiles_and_reused_plan_match_every_pixel() {
        for (n, k, l) in [(8, 3, 16), (33, 5, 16), (29, 7, 8), (31, 7, 64)] {
            let mut f = Fixture::new(n, k);
            for hybrid in [false, true] {
                let mut plan = Plan::new(Rust2d::new(l, hybrid), &f, l);
                let mut got = vec![f32::NAN; n * n];
                for _ in 0..2 {
                    plan.apply::<false>(&f.image, &mut got);
                    errors(&f.direct(), &got);
                    f.image.rotate_right(7);
                }
            }
        }
    }
    #[test]
    fn both_forward_axes_match_direct_complex_bins() {
        rust_fft::check_spectrum();
    }
    #[cfg(any(target_os = "macos", all(windows, feature = "fftw")))]
    #[test]
    fn native_real_packing_includes_dc_nyquist_and_corner() {
        let mut f = Fixture::new(33, 5);
        for i in 0..f.image.len() {
            f.image[i] = 0.25
                + if (i / 33 + i % 33) % 2 == 0 {
                    0.5
                } else {
                    -0.5
                };
        }
        f.image[32] = 1.;
        #[cfg(target_os = "macos")]
        let backend = apple::Apple2d::new(16);
        #[cfg(all(windows, feature = "fftw"))]
        let backend = fftw::Fftw2d::default();
        let mut plan = Plan::new(backend, &f, 16);
        let mut output = vec![f32::NAN; f.n * f.n];
        for _ in 0..2 {
            plan.apply::<false>(&f.image, &mut output);
            errors(&f.direct(), &output);
            f.image.rotate_right(7);
        }
    }
}
