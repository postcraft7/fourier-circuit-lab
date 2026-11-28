//! Original musical signal and a linear, frequency-domain radio-band effect.
use super::{Complex, Fft, HOP, N, Newton, RATE, SAMPLES, TAU};
use std::{
    fs::{self, File},
    hint::black_box,
    io::{self, BufWriter, Write},
    path::Path,
    time::Instant,
};

const LENGTH: usize = 8 * RATE;
const GAP: usize = 3 * RATE / 5;

fn tone(note: f64, t: f64, loud: f64) -> f64 {
    let hz = 440.0 * 2f64.powf((note - 69.0) / 12.0);
    let a = TAU * hz * t;
    let env = (t / 0.012).clamp(0.0, 1.0) * (-6.0 * t).exp();
    loud * env * (a.sin() + 0.28 * (2.0 * a).sin() + 0.12 * (3.0 * a).sin())
}

fn melody() -> Vec<f64> {
    let chords = [
        [57., 60., 64., 67.],
        [53., 57., 60., 64.],
        [48., 52., 55., 59.],
        [55., 59., 62., 65.],
    ];
    let phrase = [0, 2, 3, 1, 2, 1, 3, 2];
    let mut state = 0x2f34_9a83_u32;
    (0..LENGTH)
        .map(|i| {
            let t = i as f64 / RATE as f64;
            let step = (t * 4.) as usize;
            let beat = t - step as f64 * 0.25;
            let bar = step / 8;
            let chord = chords[bar];
            let bass_t = t - (step / 2) as f64 * 0.5;
            let bass_a = TAU * 440.0 * 2f64.powf((chord[0] - 24. - 69.) / 12.) * bass_t;
            let bass = 0.32
                * (bass_t / 0.016).clamp(0., 1.)
                * (-3.7 * bass_t).exp()
                * (bass_a.sin() + 0.12 * (2. * bass_a).sin());
            let lead = tone(chord[phrase[step % 8]] + 12., beat, 0.30);
            let echo = if step > 0 {
                let prev = chords[(step - 1) / 8][phrase[(step - 1) % 8]] + 12.;
                tone(prev, beat + 0.085, 0.085)
            } else {
                0.
            };
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            let noise = state as f64 / u32::MAX as f64 * 2. - 1.;
            let hat = 0.10
                * (noise - (TAU * 5800. * t).sin() * 0.29)
                * (beat / 0.002).clamp(0., 1.)
                * (-45. * beat).exp();
            let fade = (t / 0.03).clamp(0., 1.) * ((8. - t) / 0.24).clamp(0., 1.);
            fade * (bass + lead + echo + hat)
        })
        .collect()
}

fn smooth(lo: f64, hi: f64, hz: f64) -> f64 {
    let x = ((hz - lo) / (hi - lo)).clamp(0., 1.);
    x * x * (3. - 2. * x)
}

fn radio_gain(hz: f64) -> f64 {
    smooth(200., 380., hz) * (1. - smooth(2350., 3200., hz))
}

struct Effect {
    fft: Fft,
    window: Vec<f64>,
    gains: Vec<f64>,
    inverse_weight: Vec<f64>,
}

impl Effect {
    fn new(samples: usize) -> Self {
        let window: Vec<_> = (0..N)
            .map(|j| 0.5 - 0.5 * (TAU * j as f64 / N as f64).cos())
            .collect();
        let gains = (0..N)
            .map(|k| radio_gain(k.min(N - k) as f64 * RATE as f64 / N as f64))
            .collect();
        let inverse_weight = (0..HOP)
            .map(|i| {
                (0..N / HOP)
                    .map(|k| window[i + k * HOP].powi(2))
                    .sum::<f64>()
                    .recip()
            })
            .collect();
        assert!(samples > 0);
        Self {
            fft: Fft::new(N),
            window,
            gains,
            inverse_weight,
        }
    }

    fn apply(
        &self,
        input: &[f64],
        output: &mut [f64],
        frame: &mut [Complex],
        leaf: Option<&Newton<8>>,
        enabled: bool,
    ) -> usize {
        assert_eq!(input.len(), output.len());
        output.fill(0.);
        let before = (N - HOP) as isize;
        let mut frames = 0;
        for raw in (0..input.len() + N - HOP).step_by(HOP) {
            let start = raw as isize - before;
            let from = (-start).max(0) as usize;
            let to = (input.len() as isize - start).clamp(0, N as isize) as usize;
            frame.fill(Complex::default());
            let offset = (start + from as isize) as usize;
            for (j, slot) in frame.iter_mut().enumerate().take(to).skip(from) {
                slot.re = input[offset + j - from] * self.window[j];
            }
            self.fft.transform(frame, false, leaf);
            if enabled {
                for (z, gain) in frame.iter_mut().zip(&self.gains) {
                    z.re *= gain;
                    z.im *= gain;
                }
            }
            self.fft.apply(frame, true);
            for (j, z) in frame.iter().enumerate().take(to).skip(from) {
                output[offset + j - from] += z.re * self.window[j];
            }
            frames += 1;
        }
        for (i, s) in output.iter_mut().enumerate() {
            *s *= self.inverse_weight[i % HOP];
        }
        frames
    }
}

fn pcm(x: f64) -> i16 {
    (x * 32767.).round().clamp(-32768., 32767.) as i16
}

fn wav(path: &Path, count: usize, values: impl Iterator<Item = f64>) -> io::Result<()> {
    let size = u32::try_from(2 * count).expect("WAV too large");
    let mut f = BufWriter::new(File::create(path)?);
    f.write_all(b"RIFF")?;
    f.write_all(&(36 + size).to_le_bytes())?;
    f.write_all(b"WAVEfmt ")?;
    f.write_all(&16u32.to_le_bytes())?;
    for x in [1u16, 1] {
        f.write_all(&x.to_le_bytes())?;
    }
    for x in [RATE as u32, 2 * RATE as u32] {
        f.write_all(&x.to_le_bytes())?;
    }
    for x in [2u16, 16] {
        f.write_all(&x.to_le_bytes())?;
    }
    f.write_all(b"data")?;
    f.write_all(&size.to_le_bytes())?;
    let mut actual = 0;
    for x in values {
        f.write_all(&pcm(x).to_le_bytes())?;
        actual += 1;
    }
    assert_eq!(count, actual);
    f.flush()
}

fn compare(actual: &[f64], expected: &[f64]) -> (f64, f64) {
    let (mut peak, mut squared, mut norm) = (0.0_f64, 0., 0.);
    for (&a, &b) in actual.iter().zip(expected) {
        let d = (a - b).abs();
        peak = peak.max(d);
        squared += d * d;
        norm += b * b;
    }
    (peak, (squared / norm).sqrt())
}

fn band_probe(effect: &Effect, hz: f64) -> f64 {
    let a: Vec<_> = (0..RATE / 2)
        .map(|i| (TAU * hz * i as f64 / RATE as f64).sin())
        .collect();
    let mut b = vec![0.; a.len()];
    effect.apply(&a, &mut b, &mut vec![Complex::default(); N], None, true);
    let range = N..a.len() - N;
    let norm = |x: &[f64]| x[range.clone()].iter().map(|v| v * v).sum::<f64>();
    10. * (norm(&b) / norm(&a)).log10()
}

pub(super) fn demo(dir: &Path) -> io::Result<()> {
    fs::create_dir_all(dir)?;
    let input = melody();
    let p = Instant::now();
    let effect = Effect::new(input.len());
    let mut output = vec![0.; input.len()];
    let mut frame = vec![Complex::default(); N];
    let prepare_ns = p.elapsed().as_nanos();
    let p = Instant::now();
    let leaf = black_box(Newton::new());
    let hybrid_prepare_ns = p.elapsed().as_nanos();
    let frames = effect.apply(&input, &mut output, &mut frame, None, true);
    let reference = output.clone();
    effect.apply(&input, &mut output, &mut frame, Some(&leaf), true);
    let (hybrid_max_abs, hybrid_rel_l2) = compare(&output, &reference);
    let pcm_diff = output
        .iter()
        .zip(&reference)
        .filter(|(a, b)| pcm(**a) != pcm(**b))
        .count();
    let peaks =
        [&input, &reference, &output].map(|a| a.iter().fold(0.0_f64, |x, y| x.max(y.abs())));
    assert!(peaks.iter().all(|p| *p < 1.) && hybrid_max_abs < 1e-10);
    effect.apply(&input, &mut output, &mut frame, None, false);
    let (unity_max_abs, _) = compare(&output, &input);
    assert!(unity_max_abs < 1e-12);
    let attenuation_db = [94., 750., 6100.].map(|hz| band_probe(&effect, hz));
    assert!(attenuation_db[0] < -35. && attenuation_db[1].abs() < 0.1 && attenuation_db[2] < -35.);
    for leaf in [None, Some(&leaf)] {
        effect.apply(&input, &mut output, &mut frame, leaf, true);
    }
    let mut samples = [[0u128; 2]; SAMPLES];
    for (i, sample) in samples.iter_mut().enumerate() {
        for mode in [i % 2, 1 - i % 2] {
            let start = Instant::now();
            effect.apply(
                black_box(&input),
                &mut output,
                &mut frame,
                (mode == 1).then_some(&leaf),
                true,
            );
            black_box(&output);
            sample[mode] = start.elapsed().as_nanos();
        }
    }
    let times = [samples.map(|a| a[0]), samples.map(|a| a[1])];
    let mut sorted = times;
    for t in &mut sorted {
        t.sort_unstable();
    }
    let buffer_bytes = (input.len()
        + output.len()
        + effect.window.len()
        + effect.gains.len()
        + effect.inverse_weight.len())
        * 8
        + (frame.len() + effect.fft.roots.len()) * 16;
    let hybrid_extra_bytes = std::mem::size_of_val(&leaf) + 2 * 8 * std::mem::size_of::<Complex>();
    wav(&dir.join("original.wav"), LENGTH, input.iter().copied())?;
    wav(
        &dir.join("radio-effect.wav"),
        LENGTH,
        reference.iter().copied(),
    )?;
    wav(
        &dir.join("original-then-radio.wav"),
        2 * LENGTH + GAP,
        input
            .iter()
            .copied()
            .chain(std::iter::repeat_n(0., GAP))
            .chain(reference.iter().copied()),
    )?;
    let json = format!(
        r#"{{"sample_rate":{RATE},"samples":{LENGTH},"fft_size":{N},"hop":{HOP},"frames":{frames},"mode_order":["radix2","newton8_hybrid"],"sample_times_ns":{times:?},"median_ns":{:?},"q1_ns":{:?},"q3_ns":{:?},"setup_ns":{prepare_ns},"hybrid_extra_setup_ns":{hybrid_prepare_ns},"explicit_buffers_bytes_including_input_output":{buffer_bytes},"hybrid_extra_bytes":{hybrid_extra_bytes},"hybrid_max_abs_error":{hybrid_max_abs:e},"hybrid_relative_l2":{hybrid_rel_l2:e},"pcm16_different_samples":{pcm_diff},"unity_max_abs_error":{unity_max_abs:e},"track_peaks_original_classical_hybrid":{peaks:?},"probe_frequency_hz":[94,750,6100],"probe_attenuation_db":{attenuation_db:?}}}"#,
        sorted.map(|x| x[10]),
        sorted.map(|x| x[5]),
        sorted.map(|x| x[15])
    );
    fs::write(dir.join("benchmark.json"), format!("{json}\n"))?;
    println!("{json}");
    Ok(())
}

#[test]
fn radio_effect_preserves_passband_and_reconstructs_edges() {
    let input = melody();
    let effect = Effect::new(input.len());
    let mut buffer = vec![Complex::default(); N];
    let mut out = vec![0.; input.len()];
    effect.apply(&input, &mut out, &mut buffer, None, false);
    assert!(compare(&out, &input).0 < 1e-12);
    assert!(band_probe(&effect, 94.) < -35.);
    assert!(band_probe(&effect, 750.).abs() < 0.1);
    assert!(band_probe(&effect, 6100.) < -35.);
}

#[test]
fn hybrid_produces_same_radio_effect() {
    let input = melody();
    let effect = Effect::new(input.len());
    let mut buffer = vec![Complex::default(); N];
    let mut a = vec![0.; input.len()];
    let mut b = a.clone();
    effect.apply(&input, &mut a, &mut buffer, None, true);
    effect.apply(&input, &mut b, &mut buffer, Some(&Newton::new()), true);
    assert!(compare(&a, &b).0 < 1e-10);
}
