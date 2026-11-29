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
