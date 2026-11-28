//! Dependency-free audio STFT demonstration using a conventional radix-2 FFT.
#[path = "audio_stft/effect_demo.rs"]
mod effect_demo;
#[path = "audio_stft/newton.rs"]
mod newton;
use newton::Newton;

use std::f64::consts::TAU;
use std::fs::File;
use std::hint::black_box;
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::time::Instant;

const RATE: usize = 48_000;
const N: usize = 2048;
const HOP: usize = 512;
const FRAMES: usize = 1 + (RATE - N) / HOP;
const COVERED: usize = (FRAMES - 1) * HOP + N;
const SAMPLES: usize = 21;
const PLOT_BINS: usize = 1 + 2400 * N / RATE;

#[derive(Clone, Copy, Default)]
struct Complex {
    re: f64,
    im: f64,
}

impl Complex {
    fn cis(angle: f64) -> Self {
        let (im, re) = angle.sin_cos();
        Self { re, im }
    }

    fn magnitude(self) -> f64 {
        self.re.hypot(self.im)
    }
}

struct Fft {
    roots: Vec<Complex>,
}

impl Fft {
    fn new(len: usize) -> Self {
        assert!(len.is_power_of_two() && len >= 2);
        let roots = (0..len / 2)
            .map(|k| Complex::cis(-TAU * k as f64 / len as f64))
            .collect();
        Self { roots }
    }

    fn apply(&self, x: &mut [Complex], inverse: bool) {
        self.transform(x, inverse, None);
    }

    fn transform(&self, x: &mut [Complex], inverse: bool, leaf: Option<&Newton<8>>) {
        let n = x.len();
        assert_eq!(n, self.roots.len() * 2);
        let bits = n.ilog2();
        for i in 0..n {
            let j = i.reverse_bits() >> (usize::BITS - bits);
            if i < j {
                x.swap(i, j);
            }
        }
        let mut len = 2;
        if let Some(leaf) = leaf {
            assert!(!inverse && n >= 8);
            for group in x.as_chunks_mut::<8>().0 {
                group.swap(1, 4);
                group.swap(3, 6);
                leaf.apply(group);
            }
            len = 16;
        }
        while len <= n {
            for block in x.chunks_exact_mut(len) {
                let (lo, hi) = block.split_at_mut(len / 2);
                for (k, (a, b)) in lo.iter_mut().zip(hi).enumerate() {
                    let mut w = self.roots[k * (n / len)];
                    if inverse {
                        w.im = -w.im;
                    }
                    let re = b.re * w.re - b.im * w.im;
                    let im = b.re * w.im + b.im * w.re;
                    *b = Complex {
                        re: a.re - re,
                        im: a.im - im,
                    };
                    *a = Complex {
                        re: a.re + re,
                        im: a.im + im,
                    };
                }
            }
            len *= 2;
        }
        if inverse {
            for value in x {
                value.re /= n as f64;
                value.im /= n as f64;
            }
        }
    }
}

fn direct_bin(x: &[Complex], k: usize) -> Complex {
    let mut total = Complex::default();
    for (i, value) in x.iter().enumerate() {
        let angle = -TAU * ((i * k) % x.len()) as f64 / x.len() as f64;
        let (sin, cos) = angle.sin_cos();
        total.re += value.re * cos - value.im * sin;
        total.im += value.re * sin + value.im * cos;
    }
    total
}

fn error(a: Complex, b: Complex) -> f64 {
    (a.re - b.re).hypot(a.im - b.im)
}

fn signal() -> Vec<f64> {
    (0..RATE)
        .map(|i| {
            let t = i as f64 / RATE as f64;
            let changing_cycles = if i < RATE / 2 {
                1000.0 * t
            } else {
                500.0 + 1500.0 * (t - 0.5)
            };
            0.60 * (TAU * 375.0 * t).sin() + 0.32 * (TAU * changing_cycles).sin()
        })
        .collect()
}

fn load_frame(frame: &mut [Complex], signal: &[f64], window: &[f64], start: usize) {
    for ((cell, &sample), &gain) in frame.iter_mut().zip(&signal[start..start + N]).zip(window) {
        *cell = Complex {
            re: sample * gain,
            im: 0.0,
        };
    }
}

fn analyze(
    signal: &[f64],
    window: &[f64],
    fft: &Fft,
    frame: &mut [Complex],
    spectra: &mut [f64],
    leaf: Option<&Newton<8>>,
) {
    let scale = 2.0 / window.iter().sum::<f64>();
    for (i, output) in spectra
        .as_chunks_mut::<{ N / 2 + 1 }>()
        .0
        .iter_mut()
        .enumerate()
    {
        load_frame(frame, signal, window, i * HOP);
        fft.transform(frame, false, leaf);
        for (k, (amplitude, bin)) in output.iter_mut().zip(frame.iter()).enumerate() {
            let endpoint = if k == 0 || k == N / 2 { 0.5 } else { 1.0 };
            *amplitude = scale * endpoint * bin.magnitude();
        }
    }
}

fn check_short_dft() -> f64 {
    let input: Vec<_> = (0..64)
        .map(|i| Complex {
            re: (0.37 * i as f64).cos(),
            im: 0.2 * (0.19 * i as f64).sin(),
        })
        .collect();
    let mut actual = input.clone();
    Fft::new(input.len()).apply(&mut actual, false);
    actual
        .iter()
        .enumerate()
        .map(|(k, &value)| error(value, direct_bin(&input, k)))
        .fold(0.0, f64::max)
}

fn check_inverse(
    signal: &[f64],
    window: &[f64],
    fft: &Fft,
    frame: &mut [Complex],
    leaf: Option<&Newton<8>>,
) -> (f64, f64, usize) {
    let mut sum = vec![0.0; COVERED];
    let mut weight = vec![0.0; COVERED];
    let mut frame_error = 0.0_f64;
    for i in 0..FRAMES {
        let start = i * HOP;
        load_frame(frame, signal, window, start);
        fft.transform(frame, false, leaf);
        fft.apply(frame, true);
        for (j, (&value, &gain)) in frame.iter().zip(window).enumerate() {
            let index = start + j;
            frame_error = frame_error.max(error(
                value,
                Complex {
                    re: signal[index] * gain,
                    im: 0.0,
                },
            ));
            sum[index] += value.re * gain;
            weight[index] += gain * gain;
        }
    }
    let mut reconstruction_error = 0.0_f64;
    let mut checked = 0;
    for ((sum, weight), reference) in sum.into_iter().zip(weight).zip(signal) {
        if weight >= 0.1 {
            reconstruction_error = reconstruction_error.max((sum / weight - reference).abs());
            checked += 1;
        }
    }
    (frame_error, reconstruction_error, checked)
}

fn peaks(spectra: &[f64], frame: usize) -> [(usize, f64); 2] {
    let row = &spectra[frame * (N / 2 + 1)..][..N / 2 + 1];
    let mut peaks = [(0, 0.0), (0, 0.0)];
    for k in 1..row.len() - 1 {
        let value = row[k];
        if value > row[k - 1] && value > row[k + 1] {
            if value > peaks[0].1 {
                peaks = [(k, value), peaks[0]];
            } else if value > peaks[1].1 {
                peaks[1] = (k, value);
            }
        }
    }
    peaks
}

fn newton_error<const SIZE: usize>() -> f64 {
    let input: [Complex; SIZE] = std::array::from_fn(|i| Complex {
        re: (0.37 * i as f64).cos(),
        im: 0.2 * (0.19 * i as f64).sin(),
    });
    let plan = Newton::new();
    let mut actual = input;
    plan.apply(&mut actual);
    let (mut delta, mut norm) = (0.0, 0.0);
    for (k, &value) in actual.iter().enumerate() {
        let expected = direct_bin(&input, k);
        delta += error(value, expected).powi(2);
        norm += expected.magnitude().powi(2);
    }
    (delta / norm).sqrt()
}

fn compare_complex_frames(
    signal: &[f64],
    window: &[f64],
    fft: &Fft,
    leaf: &Newton<8>,
) -> (f64, f64) {
    let mut ordinary = vec![Complex::default(); N];
    let mut hybrid = ordinary.clone();
    let (mut max_error, mut squared, mut norm) = (0.0_f64, 0.0, 0.0);
    for i in 0..FRAMES {
        load_frame(&mut ordinary, signal, window, i * HOP);
        hybrid.copy_from_slice(&ordinary);
        fft.apply(&mut ordinary, false);
        fft.transform(&mut hybrid, false, Some(leaf));
        for (&a, &b) in ordinary.iter().zip(&hybrid) {
            let delta = error(a, b);
            max_error = max_error.max(delta);
            squared += delta * delta;
            norm += a.re * a.re + a.im * a.im;
        }
    }
    (max_error, (squared / norm).sqrt())
}

fn main() -> std::io::Result<()> {
    let mut args = std::env::args_os().skip(1);
    let arg = args
        .next()
        .expect("usage: audio_stft OUTPUT_CSV | --effect-demo OUTPUT_DIR");
    if arg == "--effect-demo" {
        let dir = args.next().map(PathBuf::from).expect("missing OUTPUT_DIR");
        assert!(
            args.next().is_none(),
            "usage: audio_stft --effect-demo OUTPUT_DIR"
        );
        return effect_demo::demo(&dir);
    }
    let path = PathBuf::from(arg);
    assert!(args.next().is_none(), "usage: audio_stft OUTPUT_CSV");
    let signal = signal();
    let start = Instant::now();
    let fft = Fft::new(N);
    let window: Vec<_> = (0..N)
        .map(|i| 0.5 - 0.5 * (TAU * i as f64 / N as f64).cos())
        .collect();
    let mut frame = vec![Complex::default(); N];
    let mut spectra = vec![0.0; FRAMES * (N / 2 + 1)];
    let prepare_ns = start.elapsed().as_nanos();

    let coefficient_start = Instant::now();
    let leaf = black_box(Newton::new());
    let leaf_prepare_ns = coefficient_start.elapsed().as_nanos();
    let newton_relative = [
        newton_error::<8>(),
        newton_error::<16>(),
        newton_error::<32>(),
        newton_error::<64>(),
    ];
    assert!(newton_relative[0] < 1e-12);
    analyze(&signal, &window, &fft, &mut frame, &mut spectra, None);
    let early = peaks(&spectra, 20);
    let late = peaks(&spectra, 70);
    assert_eq!(
        [early[0].0, early[1].0, late[0].0, late[1].0],
        [16, 43, 16, 64]
    );
    analyze(
        &signal,
        &window,
        &fft,
        &mut frame,
        &mut spectra,
        Some(&leaf),
    );
    let hybrid_early = peaks(&spectra, 20);
    let hybrid_late = peaks(&spectra, 70);
    assert_eq!(
        [
            hybrid_early[0].0,
            hybrid_early[1].0,
            hybrid_late[0].0,
            hybrid_late[1].0
        ],
        [16, 43, 16, 64]
    );
    let (hybrid_max, hybrid_relative) = compare_complex_frames(&signal, &window, &fft, &leaf);
    assert!(hybrid_max < 1e-8 && hybrid_relative < 1e-11);
    let short = check_short_dft();
    load_frame(&mut frame, &signal, &window, 20 * HOP);
    let expected = [0, 16, 42, 43, 44, N / 2].map(|k| (k, direct_bin(&frame, k)));
    fft.apply(&mut frame, false);
    let audio_direct = expected
        .into_iter()
        .map(|(k, expected)| error(frame[k], expected))
        .fold(0.0, f64::max);
    let (inverse, reconstructed, count) = check_inverse(&signal, &window, &fft, &mut frame, None);
    let (hybrid_inverse, hybrid_reconstructed, _) =
        check_inverse(&signal, &window, &fft, &mut frame, Some(&leaf));
    assert!(hybrid_inverse < 1e-11 && hybrid_reconstructed < 1e-11);
    assert!(short < 1e-11 && audio_direct < 1e-9 && inverse < 1e-11 && reconstructed < 1e-11);
    assert!(count > COVERED - 2 * HOP);

    for _ in 0..4 {
        for choice in [None, Some(&leaf)] {
            analyze(
                black_box(&signal),
                &window,
                &fft,
                &mut frame,
                &mut spectra,
                choice,
            );
            black_box(&spectra);
        }
    }
    let mut samples = [[0; 2]; SAMPLES];
    for (i, times) in samples.iter_mut().enumerate() {
        for mode in [i % 2, 1 - i % 2] {
            let start = Instant::now();
            let choice = (mode == 1).then_some(&leaf);
            analyze(
                black_box(&signal),
                &window,
                &fft,
                &mut frame,
                &mut spectra,
                choice,
            );
            black_box(&spectra);
            times[mode] = start.elapsed().as_nanos();
        }
    }
    let raw = [samples.map(|times| times[0]), samples.map(|times| times[1])];
    let mut sorted = raw;
    sorted
        .iter_mut()
        .for_each(|samples| samples.sort_unstable());
    analyze(
        &signal,
        &window,
        &fft,
        &mut frame,
        &mut spectra,
        Some(&leaf),
    );

    let mut out = BufWriter::new(File::create(path)?);
    writeln!(out, "frame,center_s,bin,hz,amplitude_dbfs")?;
    for (i, row) in spectra.as_chunks::<{ N / 2 + 1 }>().0.iter().enumerate() {
        for (k, amplitude) in row[..PLOT_BINS].iter().enumerate() {
            let center = (i * HOP + N / 2) as f64 / RATE as f64;
            let hz = k as f64 * RATE as f64 / N as f64;
            let db = 20.0 * amplitude.max(1e-12).log10();
            writeln!(out, "{i},{center:.9},{k},{hz:.6},{db:.6}")?;
        }
    }
    out.flush()?;

    println!(
        r#"{{"sample_rate":{RATE},"input_samples":{RATE},"fft_size":{N},"hop":{HOP},"frames":{FRAMES},"covered_samples":{COVERED},"hz_per_bin":{},"prepare_ns":{prepare_ns},"mode_order":["radix2","newton8_hybrid"],"stft_ns":{:?},"q1_ns":{:?},"median_ns":{:?},"q3_ns":{:?},"short_dft_max_abs_error":{short:e},"audio_direct_6_bins_max_abs_error":{audio_direct:e},"inverse_frame_max_abs_error":{inverse:e},"overlap_add_max_abs_error":{reconstructed:e},"overlap_add_samples_checked":{count},"early_peaks":{:?},"late_peaks":{:?},"hybrid_early_peaks":{:?},"hybrid_late_peaks":{:?},"hybrid_prepare_extra_ns":{leaf_prepare_ns},"hybrid_max_abs_error":{hybrid_max:e},"hybrid_relative_l2":{hybrid_relative:e},"hybrid_inverse_frame_max_abs_error":{hybrid_inverse:e},"hybrid_overlap_add_max_abs_error":{hybrid_reconstructed:e},"newton_sizes":[8,16,32,64],"newton_relative_l2":{newton_relative:?},"buffers_bytes":{{"signal":{},"window":{},"twiddles":{},"frame":{},"one_sided_spectra":{},"inverse_sum_and_weights":{},"hybrid_coefficients":{},"hybrid_leaf_work":{}}}}}"#,
        RATE as f64 / N as f64,
        raw,
        sorted.map(|s| s[5]),
        sorted.map(|s| s[10]),
        sorted.map(|s| s[15]),
        early.map(|(k, amplitude)| [k as f64, amplitude]),
        late.map(|(k, amplitude)| [k as f64, amplitude]),
        hybrid_early.map(|(k, amplitude)| [k as f64, amplitude]),
        hybrid_late.map(|(k, amplitude)| [k as f64, amplitude]),
        std::mem::size_of_val(signal.as_slice()),
        std::mem::size_of_val(window.as_slice()),
        std::mem::size_of_val(fft.roots.as_slice()),
        std::mem::size_of_val(frame.as_slice()),
        std::mem::size_of_val(spectra.as_slice()),
        2 * COVERED * std::mem::size_of::<f64>(),
        std::mem::size_of_val(&leaf),
        2 * 8 * std::mem::size_of::<Complex>()
    );
    Ok(())
}

#[test]
fn short_fft_agrees_with_direct_complex_dft() {
    assert!(check_short_dft() < 1e-11);
}

#[test]
fn eight_point_newton_agrees_with_direct_complex_dft() {
    assert!(newton_error::<8>() < 1e-12);
}
