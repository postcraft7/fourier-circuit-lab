#![cfg(feature = "upstream-experiments")]

use fft_research::kernels::{
    Complex as C, Cpu,
    radix5_experiment::{Radix5Float, Radix5Plan, Radix5Variant},
};

fn direct<T: Radix5Float>(input: &[C<T>], inverse: bool) -> Vec<C<f64>> {
    input
        .as_chunks::<5>()
        .0
        .iter()
        .flat_map(|row| {
            (0..5).map(move |k| {
                let mut out = C::default();
                for (j, z) in row.iter().enumerate() {
                    let angle =
                        (if inverse { 1.0 } else { -1.0 }) * std::f64::consts::TAU * (j * k) as f64
                            / 5.0;
                    let (s, c) = angle.sin_cos();
                    out.re += z.re.into() * c - z.im.into() * s;
                    out.im += z.re.into() * s + z.im.into() * c;
                }
                if inverse {
                    out.re /= 5.0;
                    out.im /= 5.0;
                }
                out
            })
        })
        .collect()
}

fn check<T: Radix5Float + PartialEq + std::fmt::Debug>(tolerance: f64) {
    let mut fixtures = vec![vec![C::<f64>::default(); 5]];
    for j in 0..10 {
        let mut row = vec![C::<f64>::default(); 5];
        if j % 2 == 0 {
            row[j / 2].re = 1.0;
        } else {
            row[j / 2].im = 1.0;
        }
        fixtures.push(row);
    }
    fixtures.push(vec![C { re: 1.0, im: -0.3 }; 5]);
    fixtures.push(
        (0..5)
            .map(|j| C {
                re: if j % 2 == 0 { 1.0 } else { -1.0 },
                im: 0.0,
            })
            .collect(),
    );
    fixtures.push(vec![
        C { re: 1e6, im: 1e-6 },
        C { re: -1e6, im: 1e6 },
        C { re: 1e-6, im: -1e6 },
        C { re: 3.0, im: -2.0 },
        C { re: -3.0, im: 2.0 },
    ]);
    fixtures.push(
        (0..5)
            .map(|j| C {
                re: 1.0 + (j as f64) * 1e-7,
                im: -1.0 + (j as f64) * 1e-7,
            })
            .collect(),
    );
    for rows in [1, 3, 8, 9, 37] {
        for shift in 0..fixtures.len() {
            let input: Vec<_> = (0..rows)
                .flat_map(|r| fixtures[(r + shift) % fixtures.len()].iter())
                .map(|z| C {
                    re: T::from_f64(z.re),
                    im: T::from_f64(z.im),
                })
                .collect();
            let saved = input.clone();
            for cpu in [Cpu::Scalar, Cpu::Auto] {
                for variant in [
                    Radix5Variant::Current,
                    Radix5Variant::CosineFactored,
                    Radix5Variant::Winograd,
                ] {
                    let plan = Radix5Plan::new(rows, variant, cpu).unwrap();
                    let mut output = vec![C::<T>::default(); input.len()];
                    for inverse in [false, true] {
                        let expected = direct(&input, inverse);
                        if inverse {
                            plan.inverse(&input, &mut output);
                        } else {
                            plan.forward(&input, &mut output);
                        }
                        for ((x, actual), expected) in input
                            .as_chunks::<5>()
                            .0
                            .iter()
                            .zip(output.as_chunks::<5>().0.iter())
                            .zip(expected.as_chunks::<5>().0.iter())
                        {
                            let scale = x
                                .iter()
                                .map(|v| v.re.into().abs() + v.im.into().abs())
                                .sum::<f64>()
                                .max(1.0);
                            for (a, e) in actual.iter().zip(expected) {
                                let error =
                                    (a.re.into() - e.re).abs().max((a.im.into() - e.im).abs());
                                assert!(
                                    error <= tolerance * scale,
                                    "{variant:?} {cpu:?} inverse={inverse} error={error} scale={scale}"
                                );
                            }
                        }
                    }
                    assert_eq!(saved, input, "immutable input modified");
                }
            }
        }
    }
}

#[test]
fn radix5_f32_matches_independent_dft_and_inverse() {
    check::<f32>(8e-7);
}

#[test]
fn radix5_f64_matches_independent_dft_and_inverse() {
    check::<f64>(4e-15);
}

#[test]
fn radix5_rejects_empty_or_overflowing_batches() {
    assert!(Radix5Plan::<f64>::new(0, Radix5Variant::Current, Cpu::Scalar).is_err());
    assert!(Radix5Plan::<f32>::new(usize::MAX, Radix5Variant::Winograd, Cpu::Auto).is_err());
}

// Natural bins and the sign/scale are independently known for an off-origin impulse.
// Three rows exercise the short-plan batch and its scalar tail; 125 nests two radix-five merges.
#[test]
fn generated_formulas_reach_batched_nested_and_real_plans() {
    use fft_research::kernels::{Algorithm, ComplexPlan, RealPlan};
    for cpu in [Cpu::Auto, Cpu::Scalar] {
        for v in [
            Radix5Variant::Current,
            Radix5Variant::CosineFactored,
            Radix5Variant::Winograd,
        ] {
            for n in [5, 25, 40, 125, 480] {
                let mut p = ComplexPlan::<f64>::with_radix5(n, Algorithm::Newton8, cpu, v).unwrap();
                let mut x = vec![C::default(); 3 * n];
                for (i, row) in x.chunks_exact_mut(n).enumerate() {
                    row[1 + i].im = 1.;
                }
                for inv in [false, true] {
                    let mut y = x.clone();
                    p.transform(&mut y, inv);
                    for (i, row) in y.chunks_exact(n).enumerate() {
                        for (k, actual) in row.iter().enumerate() {
                            let w = C::<f64>::cis(
                                (if inv { 1. } else { -1. })
                                    * std::f64::consts::TAU
                                    * ((k * (i + 1)) % n) as f64
                                    / n as f64,
                            );
                            let scale = if inv { 1. / n as f64 } else { 1. };
                            assert!(
                                (actual.re + w.im * scale).hypot(actual.im - w.re * scale) < 2e-14
                            );
                        }
                    }
                }
            }
            let n = 960;
            let mut p = RealPlan::<f32>::with_radix5(n, 3, Algorithm::Newton8, cpu, v).unwrap();
            let mut time = vec![0.; 3 * n];
            for (j, row) in time.chunks_exact_mut(n).enumerate() {
                row[j * 31 + 3] = 1.;
            }
            let mut y = vec![C::default(); 3 * (n / 2 + 1)];
            p.forward(&time, &mut y);
            for (j, row) in y.chunks_exact(n / 2 + 1).enumerate() {
                for (k, v) in row.iter().enumerate() {
                    let w = C::<f64>::cis(
                        -std::f64::consts::TAU * ((k * (j * 31 + 3)) % n) as f64 / n as f64,
                    );
                    assert!((v.re as f64 - w.re).hypot(v.im as f64 - w.im) < 1e-6);
                }
            }
            let mut restored = vec![0.; 3 * n];
            p.inverse(&y, &mut restored);
            assert!(
                restored
                    .iter()
                    .zip(&time)
                    .all(|(a, b)| (a - b).abs() < 1e-6)
            );
        }
    }
}
