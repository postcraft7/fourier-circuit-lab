//! Matched real audio contract for textbook FFT, Newton-8 and the platform library.
#[path = "study_check.rs"]
mod check;
#[cfg(target_os = "macos")]
#[path = "accelerate.rs"]
mod native;
#[cfg(all(windows, feature = "fftw"))]
#[path = "fftw.rs"]
mod native;
use super::{
    RATE, TAU,
    fft::{Complex, Fft},
    newton::Newton,
};
use fft_research::kernels::{Algorithm, Cpu, RealPlan};
#[cfg(all(windows, feature = "fftw"))]
use native::Fftw as NativeFft;
#[cfg(any(target_os = "macos", all(windows, feature = "fftw")))]
use native::Sample;
#[cfg(not(any(target_os = "macos", all(windows, feature = "fftw"))))]
trait Sample: fft_research::kernels::KernelFloat {
    const BITS: usize = size_of::<Self>() * u8::BITS as usize;
}
#[cfg(not(any(target_os = "macos", all(windows, feature = "fftw"))))]
impl<T: fft_research::kernels::KernelFloat> Sample for T {}
#[cfg(target_os = "macos")]
use native::Vdsp as NativeFft;
use std::{ffi::OsString, hint::black_box, io, path::Path, time::Instant};

#[cfg(target_os = "macos")]
const NATIVE_METHOD: &str = "vdsp";
#[cfg(all(windows, feature = "fftw"))]
const NATIVE_METHOD: &str = "fftw";

#[derive(Clone, Copy)]
enum Method {
    Radix2,
    Newton8,
    Fast(Algorithm, bool),
    #[cfg(any(target_os = "macos", all(windows, feature = "fftw")))]
    Native,
}
impl Method {
    fn parse(s: &str) -> io::Result<Self> {
        match s {
            "p5-radix2" => Ok(Self::Fast(Algorithm::Classical, false)),
            "p5-newton8" => Ok(Self::Fast(Algorithm::Newton8, false)),
            "p5-batch-radix2" => Ok(Self::Fast(Algorithm::Classical, true)),
            "p5-batch-newton8" => Ok(Self::Fast(Algorithm::Newton8, true)),
            "radix2" => Ok(Self::Radix2),
            "newton8" => Ok(Self::Newton8),
            #[cfg(any(target_os = "macos", all(windows, feature = "fftw")))]
            NATIVE_METHOD => Ok(Self::Native),
            _ => Err(invalid("unknown FFT backend")),
        }
    }
}
enum Transform<T: Sample> {
    Complex {
        fft: Fft<T>,
        row: Vec<Complex<T>>,
        leaf: Option<Box<Newton<8, T>>>,
    },
    #[cfg(any(target_os = "macos", all(windows, feature = "fftw")))]
    Real(NativeFft<T>),
    Fast(Box<RealPlan<T>>),
}
impl<T: Sample> Transform<T> {
    fn new(n: usize, method: Method) -> Self {
        match method {
            Method::Fast(alg, _) => {
                Self::Fast(Box::new(RealPlan::new(n, 1, alg, Cpu::Auto).unwrap()))
            }
            #[cfg(any(target_os = "macos", all(windows, feature = "fftw")))]
            Method::Native => Self::Real(NativeFft::new(n)),
            _ => Self::Complex {
                fft: Fft::new(n),
                row: vec![Complex::default(); n],
                leaf: matches!(method, Method::Newton8).then(|| Box::new(Newton::new())),
            },
        }
    }
    fn forward(&mut self, x: &[T], bins: &mut [Complex<T>]) {
        match self {
            Self::Fast(fft) => fft.forward(x, bins),
            #[cfg(any(target_os = "macos", all(windows, feature = "fftw")))]
            Self::Real(fft) => fft.forward(x, bins),
            Self::Complex { fft, row, leaf } => {
                assert_eq!(x.len(), row.len());
                assert_eq!(bins.len(), row.len() / 2 + 1);
                for (z, &v) in row.iter_mut().zip(x) {
                    *z = Complex {
                        re: v,
                        im: T::default(),
                    };
                }
                fft.transform(row, false, leaf.as_deref());
                bins.copy_from_slice(&row[..bins.len()]);
                // Both endpoints of the mathematical real DFT are real.
                bins[0].im = T::default();
                bins.last_mut().unwrap().im = T::default();
            }
        }
    }
    fn inverse(&mut self, bins: &[Complex<T>], x: &mut [T]) {
        match self {
            Self::Fast(fft) => fft.inverse(bins, x),
            #[cfg(any(target_os = "macos", all(windows, feature = "fftw")))]
            Self::Real(fft) => fft.inverse(bins, x),
            Self::Complex { fft, row, .. } => {
                let n = row.len();
                assert_eq!(x.len(), n);
                assert_eq!(bins.len(), n / 2 + 1);
                row[..bins.len()].copy_from_slice(bins);
                for i in 1..n / 2 {
                    row[n - i] = Complex {
                        re: bins[i].re,
                        im: -bins[i].im,
                    };
                }
                fft.apply(row, true);
                for (v, z) in x.iter_mut().zip(row) {
                    *v = z.re;
                }
            }
        }
    }
    // Numerical storage owned by the wrapper. Backend-private allocations are opaque.
    fn bytes(&self, _n: usize) -> (usize, usize) {
        match self {
            Self::Fast(plan) => (plan.heap_bytes(), 0),
            #[cfg(target_os = "macos")]
            Self::Real(_) => (0, _n * size_of::<T>()),
            #[cfg(all(windows, feature = "fftw"))]
            Self::Real(_) => (0, (2 * _n + 2) * size_of::<T>()),
            Self::Complex { fft, row, leaf } => {
                let plan = std::mem::size_of_val(fft.roots.as_slice())
                    + leaf
                        .as_ref()
                        .map_or(0, |p| std::mem::size_of_val(p.as_ref()));
                let temp = if leaf.is_some() {
                    16 * size_of::<Complex<T>>()
                } else {
                    0
                };
                (plan, std::mem::size_of_val(row.as_slice()) + temp)
            }
        }
    }
}

// Same prescribed gain as the frozen eight-second effect. This streaming implementation
// also returns every one-sided amplitude, so a time-domain filter alone cannot fulfill it.
fn radio_gain(hz: f64) -> f64 {
    let ramp = |low: f64, high: f64| {
        let x = ((hz - low) / (high - low)).clamp(0., 1.);
        x * x * (3. - 2. * x)
    };
    ramp(200., 380.) * (1. - ramp(2350., 3200.))
}
struct Stream<T: Sample> {
    fft: Transform<T>,
    win: Vec<T>,
    gain: Vec<T>,
    weight: Vec<T>,
    frame: Vec<T>,
    bins: Vec<Complex<T>>,
}
struct Channel<T: Sample> {
    oldest: usize,
    history: Vec<T>,
    overlap: Vec<T>,
    amplitudes: Vec<T>,
    output: Vec<T>,
}
impl<T: Sample> Channel<T> {
    fn new(n: usize) -> Self {
        Self {
            oldest: 0,
            history: vec![T::default(); n - n / 4],
            overlap: vec![T::default(); n - n / 4],
            amplitudes: vec![T::default(); n / 2 + 1],
            output: vec![T::default(); n / 4],
        }
    }
}
impl<T: Sample> Stream<T> {
    fn new(n: usize, fft: Transform<T>) -> Self {
        Self::with_channels(n, fft, 1)
    }
    fn with_channels(n: usize, fft: Transform<T>, channels: usize) -> Self {
        let window: Vec<_> = (0..n)
            .map(|j| 0.5 - 0.5 * (TAU * j as f64 / n as f64).cos())
            .collect();
        let h = n / 4;
        let weight = (0..h)
            .map(|i| {
                T::from_f64(
                    (0..4)
                        .map(|k| window[i + k * h].powi(2))
                        .sum::<f64>()
                        .recip(),
                )
            })
            .collect();
        Self {
            fft,
            win: window.into_iter().map(T::from_f64).collect(),
            gain: (0..=n / 2)
                .map(|i| T::from_f64(radio_gain(i as f64 * RATE as f64 / n as f64)))
                .collect(),
            weight,
            frame: vec![T::default(); n * channels],
            bins: vec![Complex::default(); (n / 2 + 1) * channels],
        }
    }

    // Output is delayed by three hops. All buffer allocation and coefficient generation precede this call.
    fn block(&mut self, channel: &mut Channel<T>, input: &[T]) {
        self.block_group(std::slice::from_mut(channel), input);
    }
    fn block_group(&mut self, channels: &mut [Channel<T>], inputs: &[T]) {
        let n = self.win.len();
        let h = n / 4;
        assert_eq!(inputs.len(), h * channels.len());
        assert_eq!(self.frame.len(), n * channels.len());
        for ((channel, input), frame) in channels
            .iter_mut()
            .zip(inputs.chunks_exact(h))
            .zip(self.frame.chunks_exact_mut(n))
        {
            // Three retained hops and the live input form the four-hop analysis window.
            for k in 0..3 {
                let slot = (channel.oldest + k) % 3 * h;
                let at = k * h;
                for ((v, &x), &w) in frame[at..at + h]
                    .iter_mut()
                    .zip(&channel.history[slot..slot + h])
                    .zip(&self.win[at..at + h])
                {
                    *v = x * w;
                }
            }
            for ((v, &x), &w) in frame[3 * h..].iter_mut().zip(input).zip(&self.win[3 * h..]) {
                *v = x * w;
            }
            let slot = channel.oldest * h;
            channel.history[slot..slot + h].copy_from_slice(input);
        }
        self.fft.forward(&self.frame, &mut self.bins);
        let single = T::from_f64(4. / n as f64);
        let endpoint = T::from_f64(2. / n as f64);
        for (channel, bins) in channels
            .iter_mut()
            .zip(self.bins.chunks_exact_mut(n / 2 + 1))
        {
            for (k, ((z, m), &gain)) in bins
                .iter_mut()
                .zip(&mut channel.amplitudes)
                .zip(&self.gain)
                .enumerate()
            {
                *m = z.magnitude()
                    * if k == 0 || k == n / 2 {
                        endpoint
                    } else {
                        single
                    };
                z.re = z.re * gain;
                z.im = z.im * gain;
            }
        }
        self.fft.inverse(&self.bins, &mut self.frame);
        for (channel, frame) in channels.iter_mut().zip(self.frame.chunks_exact(n)) {
            // Finish the oldest overlap slot and reuse it for the newest contribution.
            let slot = channel.oldest * h;
            let oldest = &mut channel.overlap[slot..slot + h];
            for i in 0..h {
                channel.output[i] = (oldest[i] + frame[i] * self.win[i]) * self.weight[i];
                oldest[i] = frame[3 * h + i] * self.win[3 * h + i];
            }
            for k in 1..3 {
                let slot = (channel.oldest + k) % 3 * h;
                let at = k * h;
                for ((d, &v), &w) in channel.overlap[slot..slot + h]
                    .iter_mut()
                    .zip(&frame[at..at + h])
                    .zip(&self.win[at..at + h])
                {
                    *d += v * w;
                }
            }
            channel.oldest = (channel.oldest + 1) % 3;
        }
    }
    fn known_stream_bytes(&self, channels: usize) -> usize {
        let n = self.win.len();
        let h = n / 4;
        // Includes external hop inputs and both caller-visible outputs on each channel.
        let common = self.win.len()
            + self.gain.len()
            + self.weight.len()
            + self.frame.len()
            + 2 * self.bins.len();
        let per_channel = 2 * (n - h) + 2 * h + n / 2 + 1;
        (common + channels * per_channel) * size_of::<T>()
    }
}

struct Noise(u32);
impl Noise {
    fn sample<T: Sample>(&mut self) -> T {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 17;
        self.0 ^= self.0 << 5;
        T::from_f64(f64::from(self.0) / f64::from(u32::MAX) - 0.5)
    }
}
fn bench<T: Sample>(method: Method, n: usize, channels: usize) {
    let h = n / 4;
    let start = Instant::now();
    let mut fft = black_box(Transform::<T>::new(n, method));
    let plan_ns = start.elapsed().as_nanos();
    let (known_fft_plan, fft_work) = fft.bytes(n);
    let mut noise = Noise(0x5bd1_e995);
    let x: Vec<T> = (0..n).map(|_| noise.sample()).collect();
    let mut bins = vec![Complex::default(); n / 2 + 1];
    let mut time = vec![T::default(); n];
    // Ready-to-use real input <-> mathematical one-sided bins, copies and scaling included.
    for _ in 0..64 {
        fft.forward(black_box(&x), &mut bins);
        fft.inverse(black_box(&bins), &mut time);
        black_box(&time);
    }
    const BATCH: usize = 16;
    let mut forward_ns = [0u128; 41];
    let mut inverse_ns = forward_ns;
    for i in 0..forward_ns.len() {
        for direction in [i % 2, 1 - i % 2] {
            let start = Instant::now();
            if direction == 0 {
                for _ in 0..BATCH {
                    fft.forward(black_box(&x), black_box(&mut bins));
                    black_box(&bins);
                }
                forward_ns[i] = start.elapsed().as_nanos();
            } else {
                for _ in 0..BATCH {
                    fft.inverse(black_box(&bins), black_box(&mut time));
                    black_box(&time);
                }
                inverse_ns[i] = start.elapsed().as_nanos();
            }
        }
    }
    let start = Instant::now();
    let batched = matches!(method, Method::Fast(_, true)) && channels > 1;
    let mut stream = if let Method::Fast(alg, true) = method
        && batched
    {
        drop(fft);
        Stream::with_channels(
            n,
            Transform::Fast(Box::new(
                RealPlan::new(n, channels, alg, Cpu::Auto).unwrap(),
            )),
            channels,
        )
    } else {
        Stream::new(n, fft)
    };
    let (stream_plan, stream_fft_work) = stream.fft.bytes(n);
    let mut states: Vec<_> = (0..channels).map(|_| Channel::new(n)).collect();
    let mut inputs = vec![T::default(); h * channels];
    let stream_setup_ns = start.elapsed().as_nanos();
    let stream_bytes = stream.known_stream_bytes(channels);
    const WARM: usize = 64;
    let mut samples = vec![0u64; 512];
    let before = crate::allocations::calls();
    for i in 0..WARM + samples.len() {
        for x in &mut inputs {
            *x = noise.sample();
        }
        let start = Instant::now();
        if batched {
            stream.block_group(&mut states, black_box(&inputs));
        } else {
            for (state, input) in states.iter_mut().zip(inputs.chunks_exact(h)) {
                stream.block(state, black_box(input));
            }
        }
        black_box(&states);
        let elapsed = start.elapsed().as_nanos() as u64;
        if i >= WARM {
            samples[i - WARM] = elapsed;
        }
    }
    let allocs = crate::allocations::calls() - before;
    let rss = crate::rss::peak();
    // The portable RSS probe returns zero on hosts without a peak-RSS implementation.
    let rss = if rss == 0 {
        "null".to_owned()
    } else {
        rss.to_string()
    };
    assert_eq!(allocs, 0);
    println!(
        r#"{{"rss_bytes":{rss},"alloc_calls":{allocs},"stream_plan_bytes":{stream_plan},"stream_fft_work_bytes":{stream_fft_work},"fft_plan_ns":{plan_ns},"stream_prepare_ns":{stream_setup_ns},"known_fft_plan_bytes":{known_fft_plan},"fft_workspace_bytes":{fft_work},"stream_and_io_bytes":{stream_bytes},"transform_batch":{BATCH},"forward_batches_ns":{forward_ns:?},"inverse_batches_ns":{inverse_ns:?},"blocks_ns":{samples:?}}}"#
    );
}

fn invalid(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, msg)
}
fn execute<T: Sample>(mode: &str, method: Method, n: usize, arg: &str) -> io::Result<()> {
    match mode {
        "check" => check::fixture::<T>(method, n, Path::new(arg)),
        "bench" => {
            let channels = arg.parse().map_err(|_| invalid("invalid channel count"))?;
            let samples = n
                .checked_mul(channels)
                .ok_or_else(|| invalid("channel dimensions overflow"))?;
            if channels == 0 || std::alloc::Layout::array::<Complex<T>>(samples).is_err() {
                return Err(invalid("invalid channel dimensions"));
            }
            bench::<T>(method, n, channels);
            Ok(())
        }
        _ => Err(invalid("expected check or bench")),
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(any(target_os = "macos", all(windows, feature = "fftw")))]
    #[test]
    fn real_spectrum_packing_preserves_dc_and_nyquist() {
        fn verify<T: Sample>() {
            let n = 256;
            let x: Vec<T> = (0..n)
                .map(|j| T::from_f64(if j % 2 == 0 { 0.75 } else { -0.25 }))
                .collect();
            let mut bins = vec![Complex::default(); n / 2 + 1];
            let mut y = vec![T::default(); n];
            let mut fft = Transform::new(n, Method::Native);
            fft.forward(&x, &mut bins);
            assert_eq!(bins[0].re.into(), 64.);
            assert_eq!(bins[n / 2].re.into(), 128.);
            assert!(bins[1..n / 2].iter().all(|z| z.magnitude().into() == 0.));
            fft.inverse(&bins, &mut y);
            assert!(y.iter().zip(x).all(|(&a, b)| a.into() == b.into()));
        }
        verify::<f32>();
        verify::<f64>();
    }

    #[test]
    fn grouped_stream_matches_separate_reference_channels() {
        fn compare<T: Sample>() {
            let (n, c) = (256, 9);
            let h = n / 4;
            for alg in [Algorithm::Classical, Algorithm::Newton8] {
                let mut group = Stream::with_channels(
                    n,
                    Transform::Fast(Box::new(RealPlan::<T>::new(n, c, alg, Cpu::Auto).unwrap())),
                    c,
                );
                let mut single = Stream::new(n, Transform::new(n, Method::Radix2));
                let mut a: Vec<_> = (0..c).map(|_| Channel::new(n)).collect();
                let mut b: Vec<_> = (0..c).map(|_| Channel::new(n)).collect();
                let mut rand = Noise(79);
                let tol = if T::BITS == 32 { 2e-5 } else { 2e-11 };
                for _ in 0..12 {
                    let x: Vec<_> = (0..c * h).map(|_| rand.sample::<T>()).collect();
                    group.block_group(&mut a, &x);
                    for ((aa, bb), input) in a.iter().zip(&mut b).zip(x.chunks_exact(h)) {
                        single.block(bb, input);
                        for (&u, &v) in aa
                            .output
                            .iter()
                            .chain(&aa.amplitudes)
                            .zip(bb.output.iter().chain(&bb.amplitudes))
                        {
                            assert!((u.into() - v.into()).abs() < tol);
                        }
                    }
                }
            }
        }
        compare::<f32>();
        compare::<f64>();
    }
    #[test]
    fn overlapping_channels_return_identity_after_three_hops() {
        let n = 256;
        let h = n / 4;
        let x: Vec<f64> = (0..3 * h + 7).map(|i| (i as f64 * 0.17).sin()).collect();
        for mode in [
            Method::Radix2,
            Method::Newton8,
            #[cfg(any(target_os = "macos", all(windows, feature = "fftw")))]
            Method::Native,
        ] {
            let mut stream = Stream::new(n, Transform::new(n, mode));
            stream.gain.fill(1.);
            let mut active = Channel::new(n);
            let mut quiet = Channel::new(n);
            let zeros = vec![0.; h];
            let mut output = Vec::new();
            for i in 0..x.len().div_ceil(h) + 3 {
                let mut input = vec![0.; h];
                for (j, v) in input.iter_mut().enumerate() {
                    *v = x.get(i * h + j).copied().unwrap_or(0.);
                }
                stream.block(&mut active, &input);
                stream.block(&mut quiet, &zeros);
                assert!(quiet.output.iter().all(|&v| v == 0.));
                if i >= 3 {
                    output.extend_from_slice(&active.output);
                }
            }
            assert!(output.iter().zip(&x).all(|(a, b)| (a - b).abs() < 1e-12));
            assert!(output[x.len()..].iter().all(|a| a.abs() < 1e-12));
        }
    }
}

pub(super) fn run(args: impl Iterator<Item = OsString>) -> io::Result<()> {
    let args: Vec<_> = args
        .map(|v| v.into_string().map_err(|_| invalid("invalid UTF-8")))
        .collect::<Result<_, _>>()?;
    let [mode, backend, bits, n, arg] = args.as_slice() else {
        return Err(invalid(
            "--backend-study check|bench BACKEND 32|64 FRAME_LENGTH FIXTURE|CHANNELS",
        ));
    };
    let n: usize = n.parse().map_err(|_| invalid("invalid FFT size"))?;
    let method = Method::parse(backend)?;
    if n < 4 || !n.is_multiple_of(4) {
        return Err(invalid(
            "the four-hop overlap-add window needs a positive multiple of four",
        ));
    }
    if !matches!(method, Method::Fast(..)) && (n < 8 || !n.is_power_of_two()) {
        return Err(invalid(
            "this backend adapter requires a power of two of at least eight",
        ));
    }
    match bits.as_str() {
        "32" => execute::<f32>(mode, method, n, arg),
        "64" => execute::<f64>(mode, method, n, arg),
        _ => Err(invalid("invalid precision")),
    }
}
