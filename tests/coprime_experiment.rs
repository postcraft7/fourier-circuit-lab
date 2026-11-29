#![cfg(feature = "upstream-experiments")]

use fft_research::kernels::coprime_experiment::{CoprimeLayout, CoprimePlan, has_in_place_columns};
use fft_research::kernels::{Algorithm, Complex, Cpu, KernelFloat};
use std::f64::consts::TAU;

fn direct<T: KernelFloat>(input: &[Complex<T>], inverse: bool) -> Vec<Complex<f64>> {
    let n = input.len();
    (0..n)
        .map(|k| {
            let mut z = Complex::default();
            for (j, x) in input.iter().enumerate() {
                let angle = if inverse { TAU } else { -TAU } * ((j * k) % n) as f64 / n as f64;
                let (s, c) = angle.sin_cos();
                z.re += x.re.into() * c - x.im.into() * s;
                z.im += x.re.into() * s + x.im.into() * c;
            }
            if inverse {
                z.re /= n as f64;
                z.im /= n as f64;
            }
            z
        })
        .collect()
}

fn fixture<T: KernelFloat>(n: usize, kind: usize) -> Vec<Complex<T>> {
    (0..n)
        .map(|j| {
            let (re, im) = match kind {
                0 => (0., 0.),
                1 => (if j == n - 1 { 1. } else { 0. }, 0.),
                2 => (0.7, -0.3),
                3 => (if j.is_multiple_of(2) { 1. } else { -1. }, 0.25),
                4 => {
                    let (s, c) = (TAU * (7 * j % n) as f64 / n as f64).sin_cos();
                    (c, s)
                }
                5 => {
                    let scale = if j.is_multiple_of(5) { 1e8 } else { 1e-8 };
                    (((j * 17 + 3) % 41) as f64 / 20. * scale, -scale)
                }
                _ => (
                    ((j * 73 + kind * 19 + 3) % 103) as f64 / 51. - 1.,
                    ((j * 29 + kind * 11 + 7) % 83) as f64 / 41. - 1.,
                ),
            };
            Complex {
                re: T::from_f64(re),
                im: T::from_f64(im),
            }
        })
        .collect()
}

fn check_precision<T: KernelFloat>(eps: f64) {
    // Both orientations, non-square and unit factors, a nested Bluestein child,
    // and the 480-complex-point workload behind a 960-real-point transform.
    for (p, q) in [
        (1, 1),
        (1, 13),
        (7, 1),
        (3, 5),
        (5, 3),
        (5, 8),
        (7, 9),
        (9, 7),
        (24, 5),
        (11, 19),
        (3, 160),
        (160, 3),
        (5, 96),
        (96, 5),
        (15, 32),
        (32, 15),
    ] {
        let n = p * q;
        for cpu in [Cpu::Scalar, Cpu::Auto] {
            for algorithm in [Algorithm::Classical, Algorithm::Newton8] {
                let layouts = [
                    CoprimeLayout::Compact,
                    CoprimeLayout::Batched,
                    CoprimeLayout::InPlaceColumns,
                ];
                for layout in layouts {
                    if layout == CoprimeLayout::InPlaceColumns && !has_in_place_columns(p) {
                        continue;
                    }
                    let mut plan =
                        CoprimePlan::<T>::with_layout(p, q, algorithm, cpu, layout).unwrap();
                    assert_eq!(plan.len(), n);
                    assert!(!plan.is_empty());
                    assert_eq!(plan.factors(), (p, q));
                    assert_eq!(plan.layout(), layout);
                    let before = plan.heap_bytes();
                    let mut output = vec![Complex::default(); n];
                    // Reusing one plan alternates unrelated inputs and directions;
                    // inverse inputs are independent spectra, not this plan's output.
                    for kind in 0..8 {
                        let input = fixture::<T>(n, kind);
                        let unchanged = input.clone();
                        let input_l1: f64 =
                            input.iter().map(|z| z.re.into().hypot(z.im.into())).sum();
                        for inverse in [false, true] {
                            let expected = direct(&input, inverse);
                            if inverse {
                                plan.inverse(&input, &mut output);
                            } else {
                                plan.forward(&input, &mut output);
                            }
                            let norm = if inverse { n as f64 } else { 1. };
                            // Absolute bound scaled by input norm also covers exact
                            // zero/cancelled bins without dividing by a tiny result.
                            let tolerance = eps * input_l1.max(1.) / norm;
                            for (k, (actual, expected)) in output.iter().zip(&expected).enumerate()
                            {
                                let error = (actual.re.into() - expected.re)
                                    .hypot(actual.im.into() - expected.im);
                                assert!(
                                    error <= tolerance,
                                    "P={p} Q={q} kind={kind} inverse={inverse} bin={k}: error={error} tolerance={tolerance}"
                                );
                            }
                            for (actual, original) in input.iter().zip(&unchanged) {
                                assert_eq!(actual.re.into(), original.re.into());
                                assert_eq!(actual.im.into(), original.im.into());
                            }
                            assert_eq!(before, plan.heap_bytes());
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn coprime_f64_matches_independent_dft_in_both_directions() {
    check_precision::<f64>(8e-13);
}

#[test]
fn coprime_f32_matches_independent_dft_in_both_directions() {
    check_precision::<f32>(5e-6);
}

#[test]
fn dimensions_and_accounting_are_explicit() {
    for (p, q) in [
        (0, 1),
        (1, 0),
        (2, 2),
        (6, 9),
        (usize::MAX, 2),
        (usize::MAX, 1),
    ] {
        assert!(CoprimePlan::<f64>::new(p, q, Algorithm::Classical, Cpu::Scalar).is_err());
    }
    let plan = CoprimePlan::<f64>::new(15, 32, Algorithm::Classical, Cpu::Scalar).unwrap();
    let metrics = plan.metrics();
    assert_eq!(metrics.matched_outer_twiddle_sites, 448);
    assert_eq!(metrics.cross_factor_twiddle_sites, 0);
    assert_eq!(metrics.permutation_payload_bytes, 6 * 480 * 16);
    assert_eq!(metrics.own_workspace_bytes, (480 + 15) * 16);
    assert_eq!(metrics.index_bytes, 2 * 480 * size_of::<usize>());
    assert_eq!(
        plan.heap_bytes(),
        metrics.own_workspace_bytes + metrics.index_bytes + metrics.child_heap_bytes
    );
    let batched = CoprimePlan::<f64>::with_layout(
        15,
        32,
        Algorithm::Classical,
        Cpu::Scalar,
        CoprimeLayout::Batched,
    )
    .unwrap();
    assert_eq!(batched.metrics().own_workspace_bytes, 2 * 480 * 16);
    assert_eq!(batched.metrics().index_bytes, metrics.index_bytes);
    assert_eq!(
        batched.metrics().permutation_payload_bytes,
        metrics.permutation_payload_bytes
    );
    let columns = CoprimePlan::<f64>::with_layout(
        7,
        144,
        Algorithm::Newton8,
        Cpu::Auto,
        CoprimeLayout::InPlaceColumns,
    )
    .unwrap()
    .metrics();
    assert_eq!(columns.own_workspace_bytes, 1008 * 16);
    assert_eq!(columns.permutation_payload_bytes, 4 * 1008 * 16);
    assert!(
        CoprimePlan::<f64>::with_layout(
            9,
            7,
            Algorithm::Newton8,
            Cpu::Auto,
            CoprimeLayout::InPlaceColumns,
        )
        .is_err()
    );
}

#[test]
#[should_panic(expected = "wrong coprime FFT output length")]
fn wrong_output_length_fails_before_execution() {
    let mut plan = CoprimePlan::<f64>::new(3, 5, Algorithm::Classical, Cpu::Scalar).unwrap();
    plan.forward(&[Complex::default(); 15], &mut [Complex::default(); 14]);
}

#[test]
fn closed_filter_undoes_crt_order_for_every_time_sample() {
    use fft_research::kernels::coprime_experiment::CoprimeFilter;
    for (p, q) in [(1, 1), (5, 1), (3, 5), (5, 3), (24, 5), (7, 144)] {
        let n = p * q;
        for cpu in [Cpu::Scalar, Cpu::Auto] {
            let mut h = vec![Complex::<f64>::default(); n];
            h[n - 1].im = -1.;
            let batched = CoprimeFilter::new(p, q, &h, Algorithm::Newton8, cpu).unwrap();
            let columns = CoprimeFilter::with_layout(
                p,
                q,
                &h,
                Algorithm::Newton8,
                cpu,
                CoprimeLayout::InPlaceColumns,
            );
            assert_eq!(columns.is_ok(), has_in_place_columns(p));
            let x: Vec<_> = (0..n)
                .map(|j| Complex {
                    re: (j % 29) as f64,
                    im: (j % 7) as f64,
                })
                .collect();
            let mut y = vec![Complex::default(); n];
            for mut plan in std::iter::once(batched).chain(columns.ok()) {
                for _ in 0..2 {
                    plan.apply(&x, &mut y);
                    for (j, v) in y.iter().enumerate() {
                        let a = x[(j + 1) % n];
                        assert!((v.re - a.im).hypot(v.im + a.re) < 1e-12);
                    }
                }
            }
        }
    }
    assert!(
        CoprimeFilter::<f32>::new(
            2,
            2,
            &[Complex::default(); 4],
            Algorithm::Newton8,
            Cpu::Auto
        )
        .is_err()
    );
    assert!(CoprimeFilter::<f32>::new(2, 3, &[], Algorithm::Newton8, Cpu::Auto).is_err());
}
