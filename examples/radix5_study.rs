//! Isolated radix-five codelet study. Argument: fresh-process run number.
//! Forward/inverse, both precisions and dispatches; no whole-FFT speed claim.
#[path = "support/allocations.rs"]
mod allocations;

use fft_research::kernels::{
    Complex as C, Cpu,
    radix5_experiment::{Radix5Float, Radix5Plan, Radix5Variant},
};
use std::{hint::black_box, time::Instant};

fn input<T: Radix5Float>(rows: usize, mut seed: u64) -> Vec<C<T>> {
    let mut value = || {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        T::from_f64(((seed >> 32) as u32 as f64 / u32::MAX as f64) * 2.0 - 1.0)
    };
    (0..5 * rows)
        .map(|_| C {
            re: value(),
            im: value(),
        })
        .collect()
}

fn error<T: Radix5Float>(x: &[C<T>], y: &[C<T>], inverse: bool) -> (f64, f64) {
    let (mut squared_error, mut energy, mut maximum) = (0.0, 0.0, 0.0_f64);
    for (input, output) in x.as_chunks::<5>().0.iter().zip(y.as_chunks::<5>().0.iter()) {
        for (k, actual) in output.iter().enumerate() {
            let mut expected = C::<f64>::default();
            for (j, z) in input.iter().enumerate() {
                let angle =
                    (if inverse { 1.0 } else { -1.0 }) * std::f64::consts::TAU * (j * k) as f64
                        / 5.0;
                let (s, c) = angle.sin_cos();
                expected.re += z.re.into() * c - z.im.into() * s;
                expected.im += z.re.into() * s + z.im.into() * c;
            }
            if inverse {
                expected.re /= 5.0;
                expected.im /= 5.0;
            }
            let re = actual.re.into() - expected.re;
            let im = actual.im.into() - expected.im;
            squared_error += re * re + im * im;
            energy += expected.re * expected.re + expected.im * expected.im;
            maximum = maximum.max(re.abs()).max(im.abs());
        }
    }
    (
        (squared_error / energy.max(f64::MIN_POSITIVE)).sqrt(),
        maximum,
    )
}

fn measure<T: Radix5Float + PartialEq + std::fmt::Debug>(
    run: usize,
    precision: &str,
    tolerance: f64,
) {
    const BATCHES: usize = 9;
    let variants = [
        Radix5Variant::Current,
        Radix5Variant::CosineFactored,
        Radix5Variant::Winograd,
    ];
    let cases = [1, 3, 8, 32, 512];
    for case in 0..cases.len() {
        let rows = cases[(case + run) % cases.len()];
        let inputs: [_; 4] = std::array::from_fn(|bank| {
            input::<T>(rows, 113 + (run as u64) * 7919 + (bank as u64) * 193)
        });
        let saved = inputs.clone();
        let mut output = vec![C::<T>::default(); rows * 5];
        for cpu in if run.is_multiple_of(2) {
            [Cpu::Scalar, Cpu::Auto]
        } else {
            [Cpu::Auto, Cpu::Scalar]
        } {
            // Warm feature detection before the individual plan timing.
            black_box(Radix5Plan::<T>::new(rows, Radix5Variant::Current, cpu).unwrap());
            let mut planning_ns = [0_u128; 3];
            let plans: [_; 3] = std::array::from_fn(|j| {
                let start = Instant::now();
                let plan = black_box(Radix5Plan::<T>::new(rows, variants[j], cpu).unwrap());
                planning_ns[j] = start.elapsed().as_nanos();
                plan
            });
            for inverse in [false, true] {
                let apply = |plan: &Radix5Plan<T>, input: &[C<T>], output: &mut [C<T>]| {
                    if inverse {
                        plan.inverse(input, output);
                    } else {
                        plan.forward(input, output);
                    }
                };
                let mut relative_error = [0.0_f64; 3];
                let mut max_absolute_error = [0.0_f64; 3];
                for (i, plan) in plans.iter().enumerate() {
                    for input in &inputs {
                        apply(plan, input, &mut output);
                        let (relative, absolute) = error(input, &output, inverse);
                        assert!(
                            relative <= tolerance,
                            "{precision} {:?} {cpu:?} inverse={inverse}: {relative}",
                            variants[i]
                        );
                        relative_error[i] = relative_error[i].max(relative);
                        max_absolute_error[i] = max_absolute_error[i].max(absolute);
                    }
                    for rep in 0..64 {
                        apply(
                            black_box(plan),
                            black_box(&inputs[rep % 4]),
                            black_box(&mut output),
                        );
                        black_box(&output);
                    }
                }
                let reps = 65_536_usize.div_ceil(rows);
                let mut times = [[0_u128; 3]; BATCHES];
                let mut allocation_calls = [0_usize; 3];
                for (batch, times) in times.iter_mut().enumerate() {
                    for j in 0..3 {
                        let i = (j + batch + run) % 3;
                        let plan = &plans[i];
                        let before = allocations::calls();
                        let start = Instant::now();
                        for rep in 0..reps {
                            apply(
                                black_box(plan),
                                black_box(&inputs[(rep + batch) % 4]),
                                black_box(&mut output),
                            );
                            black_box(&output);
                        }
                        times[i] = start.elapsed().as_nanos();
                        allocation_calls[i] += allocations::calls() - before;
                    }
                }
                assert_eq!(saved, inputs, "immutable input changed during timing");
                for (i, variant) in variants.iter().enumerate() {
                    assert_eq!(allocation_calls[i], 0, "execution allocated");
                    let method = variant.name();
                    let backend = plans[i].backend();
                    let elapsed_ns = times.map(|batch| batch[i]);
                    let setup = planning_ns[i];
                    let relative = relative_error[i];
                    let absolute = max_absolute_error[i];
                    let direction = if inverse { "inverse" } else { "forward" };
                    let os = std::env::consts::OS;
                    let arch = std::env::consts::ARCH;
                    println!(
                        r#"{{"schema":"radix5-study-v1","run":{run},"os":"{os}","arch":"{arch}","precision":"{precision}","rows":{rows},"cpu":"{cpu:?}","backend":"{backend}","method":"{method}","direction":"{direction}","reps":{reps},"elapsed_ns":{elapsed_ns:?},"planning_ns":{setup},"allocation_calls":0,"relative_l2_error":{relative},"max_absolute_error":{absolute},"input_banks":4}}"#
                    );
                }
            }
        }
    }
}

fn main() {
    let run = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "0".to_owned())
        .parse()
        .expect("run number");
    if run % 2 == 0 {
        measure::<f64>(run, "f64", 4e-15);
        measure::<f32>(run, "f32", 8e-7);
    } else {
        measure::<f32>(run, "f32", 8e-7);
        measure::<f64>(run, "f64", 4e-15);
    }
}
