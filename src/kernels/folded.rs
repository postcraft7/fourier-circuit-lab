//! Split time index 4j+r into four real subtransforms. For q=k mod R, the
//! four outer frequencies q+tR form a DFT4 over r after the twiddle W_N^(qr).
//! Hermitian symmetry supplies its upper two inputs for the inverse. Only the
//! final store of the local R-point inverse scales by 1/(4R).
use super::{Complex as C, Real, lanes::Lane, short_real};
// Calling a generic Fn shim here can move the entire codelet outside the
// AVX2/FMA entry point. Static methods inline into its feature context.
trait RealCodelet: Sized {
    fn forward(self) -> Self;
    fn inverse(self) -> Self;
}
macro_rules! codelet {
    ($n:literal, $f:ident, $i:ident) => {
        impl<V: Lane> RealCodelet for [V; $n] {
            #[inline(always)]
            fn forward(self) -> Self {
                short_real::$f(self)
            }
            #[inline(always)]
            fn inverse(self) -> Self {
                short_real::$i(self)
            }
        }
    };
}
codelet!(8, f8, i8);
codelet!(16, f16, i16);
codelet!(32, f32, i32);

#[inline(always)]
fn four<T: Real>(a: C<T>, b: C<T>, c: C<T>, d: C<T>) -> [C<T>; 4] {
    // c and d are read from the reflected half of the spectrum.
    let e = C {
        re: a.re + c.re,
        im: a.im - c.im,
    };
    let f = C {
        re: a.re - c.re,
        im: a.im + c.im,
    };
    let g = C {
        re: b.re + d.re,
        im: b.im - d.im,
    };
    let h = C {
        re: -b.im - d.im,
        im: b.re - d.re,
    };
    [
        C {
            re: e.re + g.re,
            im: e.im + g.im,
        },
        C {
            re: f.re + h.re,
            im: f.im + h.im,
        },
        C {
            re: e.re - g.re,
            im: e.im - g.im,
        },
        C {
            re: f.re - h.re,
            im: f.im - h.im,
        },
    ]
}
#[inline(always)]
fn inverse<V: Lane, const R: usize>(y: &[C<V::S>], x: &mut [V::S], w: &[[C<V::S>; 3]])
where
    [V; R]: RealCodelet,
{
    let mut half = [[V::S::default(); 4]; R];
    // Endpoints at q=0 use only the real fields of DC and Nyquist.
    let (dc, ny, b) = (y[0].re, y[2 * R].re, y[R]);
    let (even, odd) = (dc + ny, dc - ny);
    let (re, im) = (b.re + b.re, b.im + b.im);
    half[0] = [even + re, odd - im, even - re, odd + im];
    for q in 1..=R / 2 {
        let mut u = four(y[q], y[R + q], y[2 * R - q], y[R - q]);
        for (v, &tw) in u[1..].iter_mut().zip(&w[q - 1]) {
            *v = C {
                re: v.re * tw.re - v.im * tw.im,
                im: v.re * tw.im + v.im * tw.re,
            };
        }
        half[q] = u.map(|v| v.re);
        if q != R / 2 {
            half[R - q] = u.map(|v| v.im);
        }
    }
    let norm = V::splat(V::S::from_f64(1. / (4 * R) as f64));
    for base in (0..4).step_by(V::WIDTH) {
        let z = std::array::from_fn::<_, R, _>(|i| V::gather(|j| half[i][base + j])).inverse();
        for (row, v) in x.as_chunks_mut::<4>().0.iter_mut().zip(z) {
            v.mul(norm).scatter(|j, s| row[base + j] = s);
        }
    }
}
#[inline(always)]
pub(super) fn run<V: Lane>(n: usize, y: &[C<V::S>], x: &mut [V::S], w: &[[C<V::S>; 3]]) {
    for (src, dst) in y.chunks_exact(n / 2 + 1).zip(x.chunks_exact_mut(n)) {
        match n {
            32 => inverse::<V, 8>(src, dst, w),
            64 => inverse::<V, 16>(src, dst, w),
            128 => inverse::<V, 32>(src, dst, w),
            _ => unreachable!(),
        }
    }
}

#[inline(always)]
fn forward<V: Lane, const R: usize>(x: &[V::S], y: &mut [C<V::S>], w: &[[C<V::S>; 3]])
where
    [V; R]: RealCodelet,
{
    let mut half = [[V::S::default(); 4]; R];
    for base in (0..4).step_by(V::WIDTH) {
        let z = std::array::from_fn::<_, R, _>(|i| V::gather(|j| x[4 * i + base + j])).forward();
        for (dst, v) in half.iter_mut().zip(z) {
            v.scatter(|j, s| dst[base + j] = s);
        }
    }
    let [a, b, c, d] = half[0];
    let (e, g) = (a + c, b + d);
    y[0] = C {
        re: e + g,
        im: V::S::default(),
    };
    y[2 * R] = C {
        re: e - g,
        im: V::S::default(),
    };
    y[R] = C {
        re: a - c,
        im: d - b,
    };
    for q in 1..=R / 2 {
        let mut u = std::array::from_fn::<_, 4, _>(|r| C {
            re: half[q][r],
            im: if q == R / 2 {
                V::S::default()
            } else {
                half[R - q][r]
            },
        });
        for (z, &tw) in u[1..].iter_mut().zip(&w[q - 1]) {
            *z = C {
                re: z.re * tw.re + z.im * tw.im,
                im: z.im * tw.re - z.re * tw.im,
            };
        }
        let [a, b, c, d] = u;
        let (e, f) = (
            C {
                re: a.re + c.re,
                im: a.im + c.im,
            },
            C {
                re: a.re - c.re,
                im: a.im - c.im,
            },
        );
        let (g, h) = (
            C {
                re: b.re + d.re,
                im: b.im + d.im,
            },
            C {
                re: b.im - d.im,
                im: d.re - b.re,
            },
        );
        y[q] = C {
            re: e.re + g.re,
            im: e.im + g.im,
        };
        y[R + q] = C {
            re: f.re + h.re,
            im: f.im + h.im,
        };
        if q != R / 2 {
            y[2 * R - q] = C {
                re: e.re - g.re,
                im: g.im - e.im,
            };
            y[R - q] = C {
                re: f.re - h.re,
                im: h.im - f.im,
            };
        }
    }
}

#[inline(always)]
pub(super) fn forward_rows<V: Lane>(n: usize, x: &[V::S], y: &mut [C<V::S>], w: &[[C<V::S>; 3]]) {
    for (src, dst) in x.chunks_exact(n).zip(y.chunks_exact_mut(n / 2 + 1)) {
        match n {
            32 => forward::<V, 8>(src, dst, w),
            64 => forward::<V, 16>(src, dst, w),
            128 => forward::<V, 32>(src, dst, w),
            _ => unreachable!(),
        }
    }
}
