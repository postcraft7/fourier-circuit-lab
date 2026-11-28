use fft_research::kernels::{Algorithm, Complex, Cpu, KernelFloat, RealPlan};

fn check<T: KernelFloat>(tol: f64) {
    for n in [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 14, 15, 17, 22, 25, 45, 55, 77, 96, 125, 127, 210,
        255, 480, 501,
    ] {
        let channels = 3;
        let bins = n / 2 + 1;
        let time: Vec<_> = (0..channels * n)
            .map(|i| T::from_f64((i * 73 % 113) as f64 / 39. - 1.))
            .collect();
        let roots: Vec<_> = (0..n)
            .map(|k| Complex::<f64>::cis(-std::f64::consts::TAU * k as f64 / n as f64))
            .collect();
        let spectrum: Vec<_> = (0..channels * bins)
            .map(|i| Complex {
                re: T::from_f64((i * 31 % 79) as f64 / 29. - 1.),
                im: T::from_f64((i * 11 % 47) as f64 / 23. - 1.),
            })
            .collect();
        for alg in [Algorithm::Classical, Algorithm::Newton8] {
            for cpu in [Cpu::Scalar, Cpu::Auto] {
                let mut plan = RealPlan::new(n, channels, alg, cpu).unwrap();
                let mut freq = vec![Complex::default(); spectrum.len()];
                let mut output = vec![T::default(); time.len()];
                plan.forward(&time, &mut freq);
                plan.inverse(&spectrum, &mut output);
                for ch in 0..channels {
                    let x = &time[ch * n..][..n];
                    let y = &spectrum[ch * bins..][..bins];
                    assert_eq!(freq[ch * bins].im.into(), 0.);
                    if n % 2 == 0 {
                        assert_eq!(freq[ch * bins + n / 2].im.into(), 0.);
                    }
                    for (k, z) in freq[ch * bins..][..bins].iter().enumerate() {
                        let mut want = Complex::<f64>::default();
                        for (j, v) in x.iter().enumerate() {
                            let w = roots[j * k % n];
                            want.re += (*v).into() * w.re;
                            want.im += (*v).into() * w.im;
                        }
                        assert!(
                            (z.re.into() - want.re).hypot(z.im.into() - want.im) < tol * n as f64,
                            "forward {n} {k} {cpu:?} {alg:?}"
                        );
                    }
                    for (j, v) in output[ch * n..][..n].iter().enumerate() {
                        let mut want = y[0].re.into();
                        for (k, z) in y.iter().enumerate().skip(1) {
                            let w = roots[j * k % n];
                            if 2 * k == n {
                                want += z.re.into() * w.re;
                            } else {
                                want += 2. * (z.re.into() * w.re + z.im.into() * w.im);
                            }
                        }
                        assert!(
                            ((*v).into() - want / n as f64).abs() < tol,
                            "inverse {n} {j} {cpu:?} {alg:?}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn real_lengths_match_forward_and_arbitrary_inverse() {
    check::<f32>(2e-6);
    check::<f64>(2e-13);
}

#[test]
fn real_plan_rejects_unrepresentable_shapes() {
    for (n, c) in [
        (0, 1),
        (3, 0),
        (usize::MAX, 1),
        (2, usize::MAX),
        (usize::MAX / 16, 4),
    ] {
        assert!(RealPlan::<f64>::new(n, c, Algorithm::Newton8, Cpu::Auto).is_err());
    }
}

// Sparse independent input gives a closed-form answer at every output of a
// complex row, including both sides of the block/merge boundary and SIMD lanes.
#[test]
fn tiled_complex_rows_match_shifted_impulses_in_both_directions() {
    use fft_research::kernels::{Plan, Variant};
    for n in [128, 512, 1024, 2048, 4096, 32768] {
        for alg in [Algorithm::Classical, Algorithm::Newton8] {
            let mut plan = Plan::new(n, alg, Variant::Fused, Cpu::Auto).unwrap();
            for inv in [false, true] {
                let mut x = vec![Complex::<f64>::default(); 3 * n];
                for (ch, row) in x.chunks_exact_mut(n).enumerate() {
                    row[n / 2 + 3 + ch] = Complex { re: 1., im: -0.25 };
                }
                plan.transform(&mut x, inv);
                for (ch, row) in x.chunks_exact(n).enumerate() {
                    for (k, z) in row.iter().enumerate() {
                        let phase = ((n / 2 + 3 + ch) * k) % n;
                        let sign = if inv { 1. } else { -1. };
                        let (s, c) =
                            (sign * std::f64::consts::TAU * phase as f64 / n as f64).sin_cos();
                        let scale = if inv { 1. / n as f64 } else { 1. };
                        assert!(
                            (z.re - (c + 0.25 * s) * scale).hypot(z.im - (s - 0.25 * c) * scale)
                                < 3e-14 * scale
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn fermat_prime_plans_cover_every_nonzero_residue() {
    for n in [17, 257, 65537] {
        let mut plan = RealPlan::<f64>::new(n, 1, Algorithm::Newton8, Cpu::Auto).unwrap();
        let mut x = vec![0.; n];
        let shift = 11;
        x[shift] = 1.;
        let mut bins = vec![Complex::default(); n / 2 + 1];
        plan.forward(&x, &mut bins);
        for (k, z) in bins.iter().enumerate() {
            let want =
                Complex::<f64>::cis(-std::f64::consts::TAU * ((shift * k) % n) as f64 / n as f64);
            assert!((z.re - want.re).hypot(z.im - want.im) < 1e-13);
        }
        bins.fill(Complex::default());
        let k = n / 2;
        bins[k] = Complex { re: 0., im: 1. };
        plan.inverse(&bins, &mut x);
        for (j, got) in x.into_iter().enumerate() {
            let phase = (k as u64 * j as u64) % n as u64;
            let want = -2. * (std::f64::consts::TAU * phase as f64 / n as f64).sin();
            assert!((got * n as f64 - want).abs() < 1e-13);
        }
    }
}
