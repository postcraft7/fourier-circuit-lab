use fft_research::kernels::{Algorithm::*, Complex, Cpu, KernelFloat, Plan, Variant::*};
fn check<T: KernelFloat>(tol: f64) {
    for n in [8, 16, 32, 64, 256, 1024, 2048] {
        let len = if n == 8 { 8 * 11 } else { n };
        let x: Vec<_> = (0..len)
            .map(|i| Complex {
                re: T::from_f64((i * 73 % 109) as f64 / 100. - 0.5),
                im: T::from_f64((i * 31 % 67) as f64 / 55. - 0.5),
            })
            .collect();
        let mut expected = x.clone();
        Plan::new(n, Classical, Reference, Cpu::Scalar)
            .unwrap()
            .transform(&mut expected, false);
        for (a, b) in x.chunks_exact(n).zip(expected.chunks_exact(n)) {
            for k in if n <= 64 {
                (0..n).collect()
            } else {
                vec![0, 1, 7, n / 2, n - 1]
            } {
                let (mut re, mut im) = (0., 0.);
                for (j, z) in a.iter().enumerate() {
                    let (s, c) = (-std::f64::consts::TAU * (k * j) as f64 / n as f64).sin_cos();
                    re += z.re.into() * c - z.im.into() * s;
                    im += z.im.into() * c + z.re.into() * s;
                }
                assert!((b[k].re.into() - re).hypot(b[k].im.into() - im) < tol * (n as f64).sqrt());
            }
        }
        for cpu in [Cpu::Auto, Cpu::Scalar] {
            for alg in [Classical, Newton8] {
                for var in [Fixed, Within, Across, Fused] {
                    let mut p = Plan::new(n, alg, var, cpu).unwrap();
                    let mut got = x.clone();
                    p.transform(&mut got, false);
                    let close = |a: &[Complex<T>], b: &[Complex<T>]| {
                        let mut d = 0.;
                        let mut norm = 0.;
                        let mut max = 0f64;
                        let mut peak = 0f64;
                        for (z, w) in a.iter().zip(b) {
                            let e = (z.re.into() - w.re.into()).hypot(z.im.into() - w.im.into());
                            let r = w.re.into().hypot(w.im.into());
                            d += e * e;
                            norm += r * r;
                            max = max.max(e);
                            peak = peak.max(r);
                        }
                        assert!(
                            (d / norm).sqrt() < tol && max < tol * peak.max(1.),
                            "{var:?} {alg:?} {cpu:?} {n}: {}",
                            (d / norm).sqrt()
                        );
                    };
                    close(&got, &expected);
                    p.transform(&mut got, true);
                    close(&got, &x);
                    if n == 8 && matches!(var, Across | Fused) {
                        let len = (len / (8 * p.lanes())) * 8 * p.lanes();
                        let mut tile = vec![T::default(); 2 * len];
                        p.pack8(&x[..len], &mut tile);
                        p.forward_packed8(&mut tile);
                        p.unpack8(&tile, &mut got[..len]);
                        close(&got[..len], &expected[..len]);
                        let mut planes = vec![T::default(); 2 * x.len()];
                        p.pack_split8(&x, &mut planes);
                        p.forward_split8(&mut planes);
                        p.unpack_split8(&planes, &mut got);
                        close(&got, &expected);
                    }
                }
            }
        }
    }
}
#[test]
fn multichannel_real_matches_independent_channels() {
    use fft_research::kernels::RealPlan;
    for alg in [Classical, Newton8] {
        for c in [1, 3, 8, 11] {
            let n = 256;
            let x: Vec<_> = (0..n * c)
                .map(|j| ((j * 67 % 83) as f32 - 40.) / 48.)
                .collect();
            let mut plan = RealPlan::new(n, c, alg, Cpu::Auto).unwrap();
            let mut y = vec![Complex::default(); c * (n / 2 + 1)];
            let mut out = vec![0.; x.len()];
            plan.forward(&x, &mut y);
            plan.inverse(&y, &mut out);
            for (ch, row) in x.chunks_exact(n).enumerate() {
                let mut z: Vec<_> = row
                    .iter()
                    .map(|v| Complex {
                        re: f64::from(*v),
                        im: 0.,
                    })
                    .collect();
                Plan::new(n, Classical, Reference, Cpu::Scalar)
                    .unwrap()
                    .transform(&mut z, false);
                for (a, b) in y[ch * (n / 2 + 1)..][..n / 2 + 1].iter().zip(z) {
                    assert!((f64::from(a.re) - b.re).hypot(f64::from(a.im) - b.im) < 2e-4);
                }
            }
            for (a, b) in x.iter().zip(out) {
                assert!((a - b).abs() < 2e-5);
            }
        }
    }
}

#[test]
fn real_endpoints_and_inverse_of_arbitrary_bins() {
    use fft_research::kernels::RealPlan;
    for n in [16, 32, 64, 128, 256, 512] {
        let m = n / 2;
        let roots: Vec<_> = (0..n)
            .map(|k| Complex::<f64>::cis(-std::f64::consts::TAU * k as f64 / n as f64))
            .collect();
        let channels = 3;
        let time: Vec<_> = (0..channels * n)
            .map(|i| match i / n {
                0 => {
                    if i % 2 == 0 {
                        3.
                    } else {
                        -1.
                    }
                }
                1 => [0., 1., 0., -1.][i % 4],
                _ => f64::from((i % 73) as u32) / 37. - 1.,
            })
            .collect();
        for cpu in [Cpu::Auto, Cpu::Scalar] {
            let mut plan = RealPlan::new(n, channels, Newton8, cpu).unwrap();
            let mut bins = vec![
                Complex {
                    re: f64::NAN,
                    im: f64::NAN
                };
                channels * (m + 1)
            ];
            plan.forward(&time, &mut bins);
            for (x, y) in time.chunks_exact(n).zip(bins.chunks_exact(m + 1)) {
                assert_eq!((y[0].im, y[m].im), (0., 0.));
                for (k, z) in y.iter().enumerate() {
                    let mut want = Complex::<f64>::default();
                    for (j, &v) in x.iter().enumerate() {
                        let w = roots[k * j % n];
                        want.re += w.re * v;
                        want.im += w.im * v;
                    }
                    assert!((z.re - want.re).hypot(z.im - want.im) < 2e-11);
                }
            }
            for (i, z) in bins.iter_mut().enumerate() {
                *z = Complex {
                    re: (i * 17 % 97) as f64 - 48.,
                    im: (i * 43 % 83) as f64 - 41.,
                };
            }
            let mut out = vec![f64::NAN; time.len()];
            plan.inverse(&bins, &mut out);
            for (y, x) in bins.chunks_exact(m + 1).zip(out.chunks_exact(n)) {
                for (j, &got) in x.iter().enumerate() {
                    let mut sum = y[0].re + if j % 2 == 0 { y[m].re } else { -y[m].re };
                    for (k, z) in y.iter().enumerate().take(m).skip(1) {
                        let w = roots[j * k % n];
                        sum += 2. * (z.re * w.re + z.im * w.im);
                    }
                    assert!((got - sum / n as f64).abs() < 2e-12);
                }
            }
            let lanes = Plan::<f64>::new(n, Newton8, Fused, cpu).unwrap().lanes();
            if n == 32 && lanes > 1 && channels >= lanes {
                // This batch runs its independent rows entirely in registers.
                assert_eq!(plan.heap_bytes(), 0);
            } else {
                let single = RealPlan::<f64>::new(n, 1, Newton8, cpu).unwrap();
                assert_eq!(plan.heap_bytes(), single.heap_bytes());
            }
        }
    }
}

#[test]
fn fused_columns_match_each_complex_dft() {
    // Five columns exercise full SIMD vectors and the scalar tail on NEON.
    let columns = 5;
    for n in [8, 16, 32, 64, 128, 256, 512] {
        let input: Vec<_> = (0..n * columns)
            .map(|i| Complex {
                re: (i * 13 % 47) as f64 / 37.,
                im: (i * 41 % 97) as f64 / 81.,
            })
            .collect();
        for cpu in [Cpu::Auto, Cpu::Scalar] {
            let plan = Plan::new(n, Newton8, Fused, cpu).unwrap();
            let mut scratch = vec![0.; plan.column_scratch_len()];
            let mut got = input.clone();
            plan.transform_columns(&mut got, columns, &mut scratch, false);
            for c in 0..columns {
                let mut row: Vec<_> = input.chunks_exact(columns).map(|v| v[c]).collect();
                Plan::new(n, Classical, Reference, Cpu::Scalar)
                    .unwrap()
                    .transform(&mut row, false);
                for (i, z) in row.iter().enumerate() {
                    let v = got[i * columns + c];
                    assert!((v.re - z.re).hypot(v.im - z.im) < 2e-11);
                }
            }
            plan.transform_columns(&mut got, columns, &mut scratch, true);
            for (v, z) in got.iter().zip(&input) {
                assert!((v.re - z.re).hypot(v.im - z.im) < 2e-12);
            }
        }
    }
}
#[test]
fn exact_simd_wht_handles_tail_and_boundaries() {
    use fft_research::{MODULUS, direct, wht_kernel::*};
    let input: Vec<_> = (0..9 * 256)
        .map(|j| match j % 7 {
            0 => 0,
            1 => MODULUS - 1,
            _ => (12345 * j) % MODULUS,
        })
        .collect();
    let mut expected = vec![0; input.len()];
    for (a, b) in input
        .as_chunks::<256>()
        .0
        .iter()
        .zip(expected.as_chunks_mut::<256>().0)
    {
        direct(a, b).unwrap();
    }
    for alg in [WhtAlgorithm::Classical, WhtAlgorithm::Contracted] {
        for cpu in [Cpu::Scalar, Cpu::Auto] {
            let mut p = WhtPlan::new(alg, cpu);
            let mut got = vec![0; input.len()];
            p.transform(&input, &mut got).unwrap();
            assert_eq!(got, expected);
            let mut bad = input.clone();
            bad[256] = MODULUS;
            assert!(p.transform(&bad, &mut got).is_err());
            assert_eq!(got, expected);
        }
    }
}

#[test]
fn paired_wht_axes_match_every_basis_sign() {
    use fft_research::{MODULUS, wht_kernel::*};
    let mut basis = vec![0; 256 * 256];
    for (i, row) in basis.as_chunks_mut::<256>().0.iter_mut().enumerate() {
        row[i] = 1;
    }
    let mut got = vec![0; basis.len()];
    for alg in [WhtAlgorithm::Classical, WhtAlgorithm::Contracted] {
        for cpu in [Cpu::Scalar, Cpu::Auto] {
            WhtPlan::new(alg, cpu).transform(&basis, &mut got).unwrap();
            for (i, row) in got.as_chunks::<256>().0.iter().enumerate() {
                for (k, &v) in row.iter().enumerate() {
                    assert_eq!(
                        v,
                        if (i & k).count_ones() % 2 == 0 {
                            1
                        } else {
                            MODULUS - 1
                        }
                    );
                }
            }
        }
    }
}

#[test]
fn complex32_and_tail_rows() {
    check::<f32>(2e-5);
}
#[test]
fn complex64_and_tail_rows() {
    check::<f64>(2e-11);
}
