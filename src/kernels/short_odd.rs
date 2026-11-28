//! Pair opposite time samples and vectorize over independent positive frequencies.
//! The inverse uses the transpose of the same cosine and sine tables.
use super::{Complex as C, Real, lanes::Lane};

pub(super) fn weights<T: Real>(n: usize, lanes: usize) -> Vec<C<T>> {
    let h = n / 2;
    let width = h.next_multiple_of(lanes);
    // Pad the last output group so every SIMD load stays in its row.
    (1..=h)
        .flat_map(|j| {
            (1..=width)
                .map(move |k| C::cis(-std::f64::consts::TAU * ((j * k) % n) as f64 / n as f64))
        })
        .collect()
}

// Opposite frequencies share their even sum. The odd terms have opposite
// signs. Reading all input pairs first also permits the in-place operation.
#[inline(always)]
fn complex<V: Lane, const H: usize, const INV: bool>(
    src: Option<&[C<V::S>]>,
    out: &mut [C<V::S>],
    roots: &[C<V::S>],
) {
    let n = 2 * H + 1;
    let width = H.next_multiple_of(V::WIDTH);
    let x = src.unwrap_or(out);
    let zero = x[0];
    let mut dc = zero;
    let pairs: [_; H] = std::array::from_fn(|j| {
        let (a, b) = (x[j + 1], x[n - 1 - j]);
        let sum = C {
            re: a.re + b.re,
            im: a.im + b.im,
        };
        dc.re += sum.re;
        dc.im += sum.im;
        (
            sum,
            C {
                re: a.re - b.re,
                im: a.im - b.im,
            },
        )
    });
    let scale = V::S::from_f64(1. / n as f64);
    if INV {
        dc.re = dc.re * scale;
        dc.im = dc.im * scale;
    }
    out[0] = dc;
    for k in (0..width).step_by(V::WIDTH) {
        let (mut er, mut ei) = (V::splat(zero.re), V::splat(zero.im));
        let mut sr = V::splat(V::S::default());
        let mut si = sr;
        for (j, &(sum, diff)) in pairs.iter().enumerate() {
            let w = V::load_complex(&roots[j * width + k..]);
            er = er.plus(V::splat(sum.re), w.re);
            ei = ei.plus(V::splat(sum.im), w.re);
            sr = sr.plus(V::splat(diff.re), w.im);
            si = si.plus(V::splat(diff.im), w.im);
        }
        let pos = C {
            re: er.sub(si),
            im: ei.add(sr),
        };
        let neg = C {
            re: er.add(si),
            im: ei.sub(sr),
        };
        let (pos, neg) = if INV {
            let s = V::splat(scale);
            (
                C {
                    re: neg.re.mul(s),
                    im: neg.im.mul(s),
                },
                C {
                    re: pos.re.mul(s),
                    im: pos.im.mul(s),
                },
            )
        } else {
            (pos, neg)
        };
        if k + V::WIDTH <= H {
            V::store_complex(&mut out[k + 1..], pos);
            let descending = C {
                re: neg.re.reversed(),
                im: neg.im.reversed(),
            };
            V::store_complex(&mut out[n - k - V::WIDTH..], descending);
        } else {
            super::leaf::scatter(pos, |i, z| {
                if k + i < H {
                    out[k + i + 1] = z
                }
            });
            super::leaf::scatter(neg, |i, z| {
                if k + i < H {
                    out[n - 1 - k - i] = z
                }
            });
        }
    }
}

#[inline(always)]
pub(super) fn complex_row<V: Lane>(
    src: Option<&[C<V::S>]>,
    out: &mut [C<V::S>],
    w: &[C<V::S>],
    inv: bool,
) {
    match (out.len(), inv) {
        (11, false) => complex::<V, 5, false>(src, out, w),
        (11, true) => complex::<V, 5, true>(src, out, w),
        (13, false) => complex::<V, 6, false>(src, out, w),
        (13, true) => complex::<V, 6, true>(src, out, w),
        (17, false) => complex::<V, 8, false>(src, out, w),
        (17, true) => complex::<V, 8, true>(src, out, w),
        _ => unreachable!(),
    }
}

#[inline(always)]
fn forward<V: Lane, const H: usize>(x: &[V::S], y: &mut [C<V::S>], roots: &[C<V::S>]) {
    let width = H.next_multiple_of(V::WIDTH);
    for (x, y) in x.chunks_exact(2 * H + 1).zip(y.chunks_exact_mut(H + 1)) {
        let mut dc = x[0];
        let pairs: [_; H] = std::array::from_fn(|j| {
            let (a, b) = (x[j + 1], x[2 * H - j]);
            dc += a + b;
            (a + b, a - b)
        });
        y[0] = C {
            re: dc,
            im: V::S::default(),
        };
        for k in (0..width).step_by(V::WIDTH) {
            let mut re = V::splat(x[0]);
            let mut im = V::splat(V::S::default());
            for (j, &(a, b)) in pairs.iter().enumerate() {
                let w = V::load_complex(&roots[j * width + k..]);
                re = re.plus(V::splat(a), w.re);
                im = im.plus(V::splat(b), w.im);
            }
            if k + V::WIDTH <= H {
                V::store_complex(&mut y[1 + k..], C { re, im });
            } else {
                super::leaf::scatter(C { re, im }, |i, z| {
                    if k + i < H {
                        y[1 + k + i] = z
                    }
                });
            }
        }
    }
}
#[inline(always)]
fn inverse<V: Lane, const H: usize>(y: &[C<V::S>], x: &mut [V::S], roots: &[C<V::S>]) {
    let width = H.next_multiple_of(V::WIDTH);
    let norm = V::S::from_f64(1. / (2 * H + 1) as f64);
    let scale = V::splat(V::S::from_f64(2. / (2 * H + 1) as f64));
    for (y, x) in y.chunks_exact(H + 1).zip(x.chunks_exact_mut(2 * H + 1)) {
        let first = y[0].re;
        let positives = &y[1..];
        let sum = positives.iter().fold(V::S::default(), |s, z| s + z.re);
        x[0] = (first + sum + sum) * norm;
        for k in (0..width).step_by(V::WIDTH) {
            let mut re = V::splat(V::S::default());
            let mut im = re;
            for (j, z) in positives.iter().enumerate() {
                let w = V::load_complex(&roots[j * width + k..]);
                re = re.plus(V::splat(z.re), w.re);
                im = im.plus(V::splat(z.im), w.im);
            }
            let dc = V::splat(first * norm);
            let lo = dc.plus(re.add(im), scale);
            let hi = dc.plus(re.sub(im), scale);
            lo.scatter(|i, s| {
                if k + i < H {
                    x[k + 1 + i] = s;
                }
            });
            hi.scatter(|i, s| {
                if k + i < H {
                    x[2 * H - k - i] = s;
                }
            });
        }
    }
}
macro_rules! odd_sizes {
    ($n:expr,$f:ident,$x:expr,$y:expr,$w:expr) => {
        match $n {
            3 => $f::<V, 1>($x, $y, $w),
            5 => $f::<V, 2>($x, $y, $w),
            7 => $f::<V, 3>($x, $y, $w),
            9 => $f::<V, 4>($x, $y, $w),
            11 => $f::<V, 5>($x, $y, $w),
            13 => $f::<V, 6>($x, $y, $w),
            15 => $f::<V, 7>($x, $y, $w),
            17 => $f::<V, 8>($x, $y, $w),
            _ => unreachable!(),
        }
    };
}
#[inline(always)]
pub(super) fn forward_rows<V: Lane>(n: usize, x: &[V::S], y: &mut [C<V::S>], w: &[C<V::S>]) {
    odd_sizes!(n, forward, x, y, w);
}
#[inline(always)]
pub(super) fn inverse_rows<V: Lane>(n: usize, y: &[C<V::S>], x: &mut [V::S], w: &[C<V::S>]) {
    odd_sizes!(n, inverse, y, x, w);
}
