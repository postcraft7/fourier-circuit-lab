use fft_research::kernels::{
    Algorithm, Complex as C, ComplexNdPlan, ComplexPlan, ConvolutionPlan, Cpu, KernelFloat,
    RealNdPlan, RealPlan, SpectrumOrder, StftPlan,
};
use std::f64::consts::TAU;
const ALG: Algorithm = Algorithm::Newton8;

fn signal(i: usize) -> C {
    C {
        re: ((73 * i + 3) % 103) as f64 / 51. - 1.,
        im: ((29 * i + 7) % 83) as f64 / 41. - 1.,
    }
}
fn coords(mut i: usize, dims: &[usize]) -> Vec<usize> {
    let mut pos = vec![0; dims.len()];
    for (j, &n) in dims.iter().enumerate().rev() {
        pos[j] = i % n;
        i /= n;
    }
    pos
}
fn direct(x: &[C], shape: &[usize], k: &[usize], inverse: bool) -> C {
    let mut y = C::default();
    for (i, z) in x.iter().enumerate() {
        let phase: f64 = coords(i, shape)
            .iter()
            .zip(k)
            .zip(shape)
            .map(|((&t, &f), &s)| ((t * f) % s) as f64 / s as f64)
            .sum();
        let (s, c) = (if inverse { TAU } else { -TAU } * phase).sin_cos();
        y.re += z.re * c - z.im * s;
        y.im += z.im * c + z.re * s;
    }
    if inverse {
        y.re /= x.len() as f64;
        y.im /= x.len() as f64;
    }
    y
}
fn physical(i: usize, shape: &[usize], order: SpectrumOrder) -> usize {
    if order == SpectrumOrder::Natural {
        return i;
    }
    let cols = shape.iter().product::<usize>() / shape[0];
    i % cols * shape[0] + i / cols
}
fn close<T: KernelFloat>(got: C<T>, want: C, tol: f64) {
    assert!(
        (got.re.into() - want.re).hypot(got.im.into() - want.im) < tol,
        "got {:?} expected {want:?}",
        (got.re.into(), got.im.into())
    );
}
fn cast<T: KernelFloat>(z: C) -> C<T> {
    C {
        re: T::from_f64(z.re),
        im: T::from_f64(z.im),
    }
}

fn nd<T: KernelFloat>(eps: f64) {
    for shape in [
        &[1][..],
        &[11],
        &[8, 5],
        &[3, 8, 5],
        &[7, 3, 2],
        &[2, 1, 4, 3],
        &[1, 7],
        &[9, 16],
        &[8, 1],
    ] {
        let n: usize = shape.iter().product();
        let mut half = shape.to_vec();
        *half.last_mut().unwrap() = shape.last().unwrap() / 2 + 1;
        let m = half.iter().product::<usize>();
        for cpu in [Cpu::Scalar, Cpu::Auto] {
            for order in [SpectrumOrder::Natural, SpectrumOrder::Transposed] {
                let mut complex = ComplexNdPlan::<T>::with_order(shape, order, ALG, cpu).unwrap();
                let mut real = RealNdPlan::<T>::with_order(shape, order, ALG, cpu).unwrap();
                assert_eq!((real.samples_per_volume(), real.bins_per_volume()), (n, m));
                let a: Vec<_> = (0..2 * n).map(|i| cast::<T>(signal(i))).collect();
                let xr: Vec<_> = a.iter().map(|z| z.re).collect();
                let mut yf = vec![C::default(); 2 * n];
                let mut yr = vec![C::default(); 2 * m];
                complex.forward(&a, &mut yf);
                real.forward(&xr, &mut yr);
                let mut freq = vec![C::default(); 2 * n];
                let mut half_input = vec![C::default(); 2 * m];
                for b in 0..2 {
                    let row: Vec<_> = a[b * n..(b + 1) * n]
                        .iter()
                        .map(|z| C {
                            re: z.re.into(),
                            im: z.im.into(),
                        })
                        .collect();
                    let re: Vec<_> = row.iter().map(|z| C { re: z.re, im: 0. }).collect();
                    for k in 0..n {
                        let idx = physical(k, shape, order);
                        close(
                            yf[b * n + idx],
                            direct(&row, shape, &coords(k, shape), false),
                            n as f64 * eps,
                        );
                        freq[b * n + idx] = cast(signal(k + 13 + b));
                    }
                    for k in 0..m {
                        let idx = physical(k, &half, order);
                        close(
                            yr[b * m + idx],
                            direct(&re, shape, &coords(k, &half), false),
                            n as f64 * eps,
                        );
                        // Spectrum from a different real signal verifies the inverse independently.
                        let independent: Vec<_> = (0..n)
                            .map(|j| C {
                                re: signal(j + 11 + b).im,
                                im: 0.,
                            })
                            .collect();
                        half_input[b * m + idx] =
                            cast(direct(&independent, shape, &coords(k, &half), false));
                    }
                }
                complex.inverse(&freq, &mut yf);
                let mut back = vec![T::default(); 2 * n];
                real.inverse(&half_input, &mut back);
                for b in 0..2 {
                    let f: Vec<_> = (0..n).map(|k| signal(k + 13 + b)).collect();
                    for j in 0..n {
                        close(
                            yf[b * n + j],
                            direct(&f, shape, &coords(j, shape), true),
                            eps * 4.,
                        );
                        assert!((back[b * n + j].into() - signal(j + 11 + b).im).abs() < eps * 4.);
                    }
                }
            }
        }
    }
}
#[test]
fn multidimensional_dfts_match_the_definition() {
    nd::<f32>(2e-6);
    nd::<f64>(2e-13);
}

#[test]
fn complex_lengths_and_batched_paths() {
    for cpu in [Cpu::Scalar, Cpu::Auto] {
        for n in [
            1, 2, 3, 4, 5, 6, 7, 8, 11, 13, 16, 17, 22, 32, 49, 64, 77, 128, 243, 257, 512, 1024,
        ] {
            let mut p = ComplexPlan::<f64>::new(n, ALG, cpu).unwrap();
            let mut src = vec![C::default(); n * 3];
            for (b, row) in src.chunks_exact_mut(n).enumerate() {
                row[(b + 3) % n] = C { re: 1., im: -0.17 };
            }
            for inv in [false, true] {
                let mut a = vec![C::default(); n * 3];
                if inv {
                    p.inverse(&src, &mut a);
                } else {
                    p.forward(&src, &mut a);
                }
                let mut b = src.clone();
                p.transform(&mut b, inv);
                for ch in 0..3 {
                    for k in 0..n {
                        let (s, c) = ((if inv { TAU } else { -TAU }) * (((ch + 3) * k) % n) as f64
                            / n as f64)
                            .sin_cos();
                        let norm = if inv { 1. / n as f64 } else { 1. };
                        let want = C {
                            re: (c + 0.17 * s) * norm,
                            im: (s - 0.17 * c) * norm,
                        };
                        close(a[ch * n + k], want, 3e-13 * norm);
                        close(b[ch * n + k], want, 3e-13 * norm);
                    }
                }
            }
        }
    }
}

#[test]
fn short_batches_preserve_channel_independence_and_ignore_endpoint_imaginaries() {
    for n in [2, 4, 8, 16, 32, 64, 128, 256] {
        for channels in [1, 2, 3, 4, 7, 8, 17] {
            let mut p = RealPlan::<f32>::new(n, channels, ALG, Cpu::Auto).unwrap();
            let input: Vec<_> = (0..n * channels)
                .map(|i| signal(i).re as f32 * [0., 1e15, 1e-15, 1.][i / n % 4])
                .collect();
            let mut bins = vec![C::default(); channels * (n / 2 + 1)];
            p.forward(&input, &mut bins);
            for row in bins.chunks_exact_mut(n / 2 + 1) {
                row[0].im = f32::NAN;
                row[n / 2].im = f32::NAN;
            }
            let mut output = vec![0.; input.len()];
            p.inverse(&bins, &mut output);
            for (i, (&a, &b)) in input.iter().zip(&output).enumerate() {
                let scale = [0., 1e15, 1e-15, 1.][i / n % 4];
                assert!((a - b).abs() <= 1e-6 * scale);
            }
        }
    }
}

#[test]
fn prepared_products_and_linear_tails_match_direct_convolution() {
    for cpu in [Cpu::Scalar, Cpu::Auto] {
        for n in [1, 4, 11, 16, 17, 20, 22, 32, 64, 128, 480] {
            let x: Vec<_> = (0..n).map(|i| signal(i).re).collect();
            let h: Vec<_> = (0..n).map(|i| signal(i + 8).im).collect();
            let mut circ = ConvolutionPlan::circular(&h, ALG, cpu).unwrap();
            let mut hp = RealPlan::new(n, 1, ALG, cpu).unwrap();
            let mut bins = vec![C::default(); n / 2 + 1];
            hp.forward(&h, &mut bins);
            bins[0].im = 42.;
            if n % 2 == 0 {
                bins[n / 2].im = 42.;
            }
            let mut freq = ConvolutionPlan::from_response(n, &bins, ALG, cpu).unwrap();
            let mut y = vec![0.; n];
            let mut z = y.clone();
            circ.apply(&x, &mut y);
            freq.apply(&x, &mut z);
            for k in 0..n {
                let want: f64 = (0..n).map(|j| x[j] * h[(n + k - j) % n]).sum();
                assert!((y[k] - want).abs() < 2e-12 && (z[k] - want).abs() < 2e-12);
            }
            for size in [1, n.min(9)] {
                let mut lin = ConvolutionPlan::linear(n, &h[..size], ALG, cpu).unwrap();
                let mut y = vec![0.; lin.output_len()];
                for gain in [1., 0., -0.5] {
                    let a: Vec<_> = x.iter().map(|x| x * gain).collect();
                    lin.apply(&a, &mut y);
                    for (k, &v) in y.iter().enumerate() {
                        let want: f64 = (0..size)
                            .filter(|&j| j <= k && k - j < n)
                            .map(|j| a[k - j] * h[j])
                            .sum();
                        assert!((v - want).abs() < 1e-12);
                    }
                }
            }
        }
    }
}

#[test]
fn streaming_windows_wrap_flush_and_reset() {
    for (n, hop) in [(12, 4), (15, 4), (16, 16), (1, 1)] {
        // Each phase's overlapping synthesis weights sum to one, including non-divisor hops.
        let a = vec![1.; n];
        let s: Vec<_> = (0..n)
            .map(|i| 1. / ((n - 1 - i % hop) / hop + 1) as f64)
            .collect();
        let mut p = StftPlan::new(&a, &s, hop, ALG, Cpu::Auto).unwrap();
        let mut bins = vec![C::default(); n / 2 + 1];
        let mut out = vec![0.; hop];
        for _ in 0..2 {
            let input: Vec<_> = (0..8 * hop).map(|i| signal(i).re).collect();
            let mut got = Vec::new();
            for chunk in input
                .chunks_exact(hop)
                .chain(std::iter::repeat_n(&vec![0.; hop][..], n.div_ceil(hop)))
            {
                p.analyze(chunk, &mut bins);
                p.synthesize(&bins, &mut out);
                got.extend_from_slice(&out);
            }
            for (i, &v) in got.iter().enumerate() {
                let want = i
                    .checked_sub(n - hop)
                    .and_then(|j| input.get(j))
                    .copied()
                    .unwrap_or(0.);
                assert!((v - want).abs() < 1e-12);
            }
            p.reset();
        }
    }
}

#[test]
fn invalid_shapes_fail_at_planning() {
    for dim in [
        &[][..],
        &[0],
        &[3, 0, 1],
        &[usize::MAX, 2],
        &[usize::MAX / 2],
    ] {
        assert!(
            ComplexNdPlan::<f64>::with_order(dim, SpectrumOrder::Natural, ALG, Cpu::Auto).is_err()
        );
        assert!(
            RealNdPlan::<f64>::with_order(dim, SpectrumOrder::Transposed, ALG, Cpu::Auto).is_err()
        );
    }
    assert!(ComplexPlan::<f32>::new(0, ALG, Cpu::Auto).is_err());
    assert!(ConvolutionPlan::<f64>::linear(usize::MAX, &[1., 1.], ALG, Cpu::Auto).is_err());
    assert!(StftPlan::<f32>::new(&[1.], &[], 1, ALG, Cpu::Auto).is_err());
}

#[test]
fn coprime_axes_cover_every_frequency_and_simd_tail() {
    for cpu in [Cpu::Scalar, Cpu::Auto] {
        for n in [3, 5, 6, 10, 12, 20, 24, 40, 48, 80] {
            let m = 11;
            let mut rows = ComplexPlan::new(n, ALG, cpu).unwrap();
            let mut x = vec![C::default(); n * m];
            for c in 0..m {
                x[c * n + (2 * c + 1) % n] = C { re: 0.5, im: 1. };
            }
            let mut y = x.clone();
            for inv in [false, true] {
                if inv {
                    rows.inverse(&x, &mut y);
                } else {
                    rows.forward(&x, &mut y);
                }
                for c in 0..m {
                    for k in 0..n {
                        let w = C::<f64>::cis(
                            (if inv { TAU } else { -TAU }) * (((2 * c + 1) * k) % n) as f64
                                / n as f64,
                        );
                        let norm = if inv { 1. / n as f64 } else { 1. };
                        close(
                            y[c * n + k],
                            C {
                                re: (0.5 * w.re - w.im) * norm,
                                im: (w.re + 0.5 * w.im) * norm,
                            },
                            1e-13,
                        );
                    }
                }
            }
            for order in [SpectrumOrder::Natural, SpectrumOrder::Transposed] {
                let mut plan = ComplexNdPlan::with_order(&[n, m], order, ALG, cpu).unwrap();
                let mut input = vec![C::<f64>::default(); n * m];
                input[2 * m + 3].re = 1.;
                plan.forward(&input, &mut y);
                for k in 0..n * m {
                    let phase = (2 * (k / m)) as f64 / n as f64 + (3 * (k % m)) as f64 / m as f64;
                    close(y[physical(k, &[n, m], order)], C::cis(-TAU * phase), 2e-13);
                }
                let mut out = vec![C::default(); n * m];
                plan.inverse(&y, &mut out);
                for (&got, &want) in out.iter().zip(&input) {
                    close(got, want, 2e-13);
                }
            }
        }
    }
}
