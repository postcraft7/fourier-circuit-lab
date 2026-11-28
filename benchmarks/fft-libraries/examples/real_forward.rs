//! Same read-only real input and reusable, natural-order one-sided output for every plan.
use fft_research::kernels::{Algorithm, Complex, Cpu, RealPlan};
use realfft::RealFftPlanner;
use std::{hint::black_box, time::Instant};

#[cfg(target_os = "macos")]
#[allow(dead_code)]
#[path = "../../../examples/audio_stft/accelerate.rs"]
mod accelerate;

type Forward = Box<dyn FnMut(&[f64], &mut [Complex])>;

fn errors(bins: &[Complex], expected: &[Complex]) -> (f64, f64) {
    let (mut error, mut energy, mut max_error) = (0., 0., 0_f64);
    for (z, b) in bins.iter().zip(expected) {
        let delta = (z.re - b.re).hypot(z.im - b.im);
        error += delta * delta;
        energy += b.re * b.re + b.im * b.im;
        max_error = max_error.max(delta);
    }
    ((error / energy).sqrt(), max_error)
}

fn main() {
    println!("n,method,round,reps,elapsed_ns,relative_l2,max_abs_error");
    for n in [256, 2048, 8192] {
        let mut state = 984_951_u32;
        let x: Vec<_> = (0..n)
            .map(|j| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                let noise = f64::from(state) / f64::from(u32::MAX) - 0.5;
                noise + if j % 2 == 0 { 0.25 } else { -0.125 }
            })
            .collect();
        let roots: Vec<_> = (0..n)
            .map(|k| Complex::<f64>::cis(-std::f64::consts::TAU * k as f64 / n as f64))
            .collect();
        let expected: Vec<_> = (0..=n / 2)
            .map(|k| {
                x.iter().enumerate().fold(Complex::default(), |a, (j, v)| {
                    let w = roots[(k * j) % n];
                    Complex {
                        re: a.re + v * w.re,
                        im: a.im + v * w.im,
                    }
                })
            })
            .collect();
        let sentinel = Complex {
            re: f64::NAN,
            im: f64::NAN,
        };
        let mut bins = vec![sentinel; expected.len()];
        let mut cases: Vec<(&str, Forward)> = Vec::new();
        for (name, alg, cpu) in [
            ("classical", Algorithm::Classical, Cpu::Auto),
            ("newton8", Algorithm::Newton8, Cpu::Auto),
            ("classical_scalar", Algorithm::Classical, Cpu::Scalar),
            ("newton8_scalar", Algorithm::Newton8, Cpu::Scalar),
        ] {
            let mut plan = RealPlan::new(n, 1, alg, cpu).unwrap();
            cases.push((name, Box::new(move |x, y| plan.forward(x, y))));
        }
        let plan = RealFftPlanner::<f64>::new().plan_fft_forward(n);
        let mut work = plan.make_input_vec();
        let mut scratch = plan.make_scratch_vec();
        cases.push((
            "realfft",
            Box::new(move |x, y| {
                work.copy_from_slice(x);
                // Both repr(C) types contain exactly two f64 fields (re, im).
                // All adapters write the same caller buffer, including its alignment.
                let bins =
                    unsafe { std::slice::from_raw_parts_mut(y.as_mut_ptr().cast(), y.len()) };
                plan.process_with_scratch(&mut work, bins, &mut scratch)
                    .unwrap();
            }),
        ));
        #[cfg(target_os = "macos")]
        {
            let mut plan = accelerate::Vdsp::new(n);
            cases.push(("vdsp", Box::new(move |x, y| plan.forward(x, y))));
        }
        let mut accuracy = Vec::new();
        for (name, transform) in &mut cases {
            bins.fill(sentinel);
            transform(&x, &mut bins);
            let (relative, maximum) = errors(&bins, &expected);
            assert!(
                relative < 1e-12 && maximum < 1e-9,
                "{name} n={n} {relative} {maximum}"
            );
            accuracy.push((relative, maximum));
            for _ in 0..64 {
                transform(black_box(&x), black_box(&mut bins));
                black_box(&bins);
            }
        }
        let reps = 1_048_576 / n;
        let count = cases.len();
        for round in 0..24 {
            for j in 0..count {
                let index = (round + j) % count;
                let (name, transform) = &mut cases[index];
                let start = Instant::now();
                for _ in 0..reps {
                    transform(black_box(&x), black_box(&mut bins));
                    black_box(&bins);
                }
                let elapsed = start.elapsed().as_nanos();
                let (relative, maximum) = accuracy[index];
                println!("{n},{name},{round},{reps},{elapsed},{relative:.6e},{maximum:.6e}");
            }
        }
    }
}
