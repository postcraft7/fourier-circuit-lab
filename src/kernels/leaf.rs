//! Natural-order DFT8. A lane is one independent transform, except in single().
use super::{
    Complex as C, Real,
    lanes::{Lane, Scalar},
};
use std::f64::consts::{FRAC_1_SQRT_2, TAU};

#[inline(always)]
pub(super) fn add<V: Lane>(a: C<V>, b: C<V>) -> C<V> {
    C {
        re: a.re.add(b.re),
        im: a.im.add(b.im),
    }
}
#[inline(always)]
pub(super) fn sub<V: Lane>(a: C<V>, b: C<V>) -> C<V> {
    C {
        re: a.re.sub(b.re),
        im: a.im.sub(b.im),
    }
}
#[inline(always)]
pub(super) fn mul<V: Lane>(a: C<V>, b: C<V>) -> C<V> {
    C {
        re: a.re.mul(b.re).minus(a.im, b.im),
        im: a.im.mul(b.re).plus(a.re, b.im),
    }
}
#[inline(always)]
fn mac<V: Lane>(s: C<V>, a: C<V>, b: C<V>) -> C<V> {
    C {
        re: s.re.plus(a.re, b.re).minus(a.im, b.im),
        im: s.im.plus(a.re, b.im).plus(a.im, b.re),
    }
}
#[inline(always)]
pub(super) fn minus_i<V: Lane>(z: C<V>) -> C<V> {
    C {
        re: z.im,
        im: V::splat(V::S::default()).sub(z.re),
    }
}
#[inline(always)]
pub(super) fn rotate_eighth<V: Lane>(z: C<V>, scale: V) -> C<V> {
    C {
        re: z.re.add(z.im).mul(scale),
        im: z.im.sub(z.re).mul(scale),
    }
}
/// Merge two binary stages without writing the intermediate butterflies.
/// b is the even branch at residue 2, c and d are the odd branches 1 and 3.
#[inline(always)]
pub(super) fn radix4<V: Lane>([a, b, c, d]: [C<V>; 4], [w2, w1, w3]: [C<V>; 3]) -> [C<V>; 4] {
    let b = mul(b, w2);
    let c = mul(c, w1);
    let d = mul(d, w3);
    let (e, f) = (add(a, b), sub(a, b));
    let (g, h) = (add(c, d), sub(c, d));
    [
        add(e, g),
        C {
            re: f.re.add(h.im),
            im: f.im.sub(h.re),
        },
        sub(e, g),
        C {
            re: f.re.sub(h.im),
            im: f.im.add(h.re),
        },
    ]
}
#[inline(always)]
fn fft4<V: Lane>(a: C<V>, b: C<V>, c: C<V>, d: C<V>) -> [C<V>; 4] {
    let (e, f) = (add(a, c), sub(a, c));
    let (g, h) = (add(b, d), minus_i(sub(b, d)));
    [add(e, g), add(f, h), sub(e, g), sub(f, h)]
}
#[inline(always)]
pub(super) fn classical<V: Lane>(x: [C<V>; 8]) -> [C<V>; 8] {
    let e = fft4(x[0], x[2], x[4], x[6]);
    let o = fft4(x[1], x[3], x[5], x[7]);
    let s = V::splat(V::S::from_f64(FRAC_1_SQRT_2));
    let neg = V::splat(V::S::default()).sub(s);
    let w1 = C {
        re: o[1].re.add(o[1].im).mul(s),
        im: o[1].im.sub(o[1].re).mul(s),
    };
    let w3 = C {
        re: o[3].im.sub(o[3].re).mul(s),
        im: o[3].re.add(o[3].im).mul(neg),
    };
    let b = [o[0], w1, minus_i(o[2]), w3];
    [
        add(e[0], b[0]),
        add(e[1], b[1]),
        add(e[2], b[2]),
        add(e[3], b[3]),
        sub(e[0], b[0]),
        sub(e[1], b[1]),
        sub(e[2], b[2]),
        sub(e[3], b[3]),
    ]
}

// Natural DFT8 inputs are branch indices 0,4,2,6,1,5,3,7 in the preceding stage.
#[inline(always)]
pub(super) fn radix8<V: Lane>(
    load: impl Fn(usize) -> C<V>,
    twiddle: impl Fn(usize) -> C<V>,
) -> [C<V>; 8] {
    let rotate = |i| mul(load(i), twiddle(i));
    classical([
        load(0),
        rotate(4),
        rotate(2),
        rotate(6),
        rotate(1),
        rotate(5),
        rotate(3),
        rotate(7),
    ])
}

// Column-major so the within-transform kernel can load adjacent output weights.
#[derive(Default)]
struct Triangle<T> {
    re: [[T; 8]; 8],
    im: [[T; 8]; 8],
}
pub(super) struct Weights<T> {
    upper: Triangle<T>,
    lower: Triangle<T>,
}

fn product(a: C<f64>, b: C<f64>) -> C<f64> {
    C {
        re: a.re * b.re - a.im * b.im,
        im: a.re * b.im + a.im * b.re,
    }
}
fn reciprocal(z: C<f64>) -> C<f64> {
    let m = z.re * z.re + z.im * z.im;
    C {
        re: z.re / m,
        im: -z.im / m,
    }
}
impl<T: Real> Weights<T> {
    pub(super) fn new() -> Self {
        let one = C { re: 1., im: 0. };
        let mut h = [one; 8];
        let mut diagonal = [one; 8];
        let mut c = one;
        for j in 1..8 {
            let q = C::<f64>::cis(-TAU * j as f64 / 8.);
            let prev = C::<f64>::cis(-TAU * (j - 1) as f64 / 8.);
            h[j] = product(
                h[j - 1],
                C {
                    re: 1. - q.re,
                    im: -q.im,
                },
            );
            c = product(
                c,
                C {
                    re: -prev.re,
                    im: -prev.im,
                },
            );
            diagonal[j] = product(c, reciprocal(h[j]));
        }
        let mut s = Self {
            upper: Triangle::default(),
            lower: Triangle::default(),
        };
        for i in 0..8 {
            for j in i..8 {
                let z = if i == 0 {
                    one
                } else {
                    product(diagonal[i], product(h[j], reciprocal(h[j - i])))
                };
                s.upper.re[j][i] = T::from_f64(z.re);
                s.upper.im[j][i] = T::from_f64(z.im);
            }
            for j in 0..=i {
                let z = if j == 0 {
                    one
                } else {
                    product(h[i], reciprocal(h[i - j]))
                };
                s.lower.re[j][i] = T::from_f64(z.re);
                s.lower.im[j][i] = T::from_f64(z.im);
            }
        }
        s
    }
}
#[inline(always)]
fn weight<V: Lane>(t: &Triangle<V::S>, i: usize, j: usize) -> C<V> {
    C {
        re: V::splat(t.re[j][i]),
        im: V::splat(t.im[j][i]),
    }
}
// Constant index lists expand to straight-line complex FMAs with no triangular loop.
#[inline(always)]
pub(super) fn newton<V: Lane>(x: [C<V>; 8], w: &Weights<V::S>) -> [C<V>; 8] {
    macro_rules! upper { ($i:literal $(,$j:literal)*)=>{{
        let s=mul(x[$i],weight(&w.upper,$i,$i));
        $(let s=mac(s,x[$j],weight(&w.upper,$i,$j));)*
        s
    }}; }
    let dc = add(
        add(add(x[0], x[1]), add(x[2], x[3])),
        add(add(x[4], x[5]), add(x[6], x[7])),
    );
    let u = [
        dc,
        upper!(1, 2, 3, 4, 5, 6, 7),
        upper!(2, 3, 4, 5, 6, 7),
        upper!(3, 4, 5, 6, 7),
        upper!(4, 5, 6, 7),
        upper!(5, 6, 7),
        upper!(6, 7),
        upper!(7),
    ];
    macro_rules! lower { ($i:literal $(,$j:literal)+)=>{{
        let s=dc;
        $(let s=mac(s,u[$j],weight(&w.lower,$i,$j));)+
        s
    }}; }
    [
        dc,
        lower!(1, 1),
        lower!(2, 1, 2),
        lower!(3, 1, 2, 3),
        lower!(4, 1, 2, 3, 4),
        lower!(5, 1, 2, 3, 4, 5),
        lower!(6, 1, 2, 3, 4, 5, 6),
        lower!(7, 1, 2, 3, 4, 5, 6, 7),
    ]
}
#[inline(always)]
pub(super) fn gather<V: Lane>(f: impl Fn(usize) -> C<V::S>) -> C<V> {
    C {
        re: V::gather(|j| f(j).re),
        im: V::gather(|j| f(j).im),
    }
}
#[inline(always)]
pub(super) fn scatter<V: Lane>(v: C<V>, mut f: impl FnMut(usize, C<V::S>)) {
    let mut re = [V::S::default(); 8];
    v.re.scatter(|j, x| re[j] = x);
    v.im.scatter(|j, im| f(j, C { re: re[j], im }));
}
#[derive(Clone, Copy)]
pub(super) enum Leaf<'a, T> {
    Classical,
    Triangles(&'a Weights<T>),
    Reduced,
}
#[inline(always)]
pub(super) fn leaf<V: Lane>(x: [C<V>; 8], method: Leaf<'_, V::S>) -> [C<V>; 8] {
    match method {
        Leaf::Classical => classical(x),
        Leaf::Triangles(w) => newton(x, w),
        Leaf::Reduced => fused_leaf(x, true),
    }
}
#[inline(always)]
pub(super) fn fused_leaf<V: Lane>(x: [C<V>; 8], newton: bool) -> [C<V>; 8] {
    if !newton {
        return classical(x);
    }
    let s = V::splat(V::S::from_f64(FRAC_1_SQRT_2));
    let q = |z| rotate_eighth(z, s);
    let even = fft4(
        add(x[0], x[4]),
        add(x[1], x[5]),
        add(x[2], x[6]),
        add(x[3], x[7]),
    );
    let [d0, d1, d2, d3] = std::array::from_fn(|j| sub(x[j], x[j + 4]));
    // At an odd eighth root t, t^4 = -1, so P(t) reduces to D(t) = sum d_j*t^j.
    // U = (D(q)-D(1))/(q-1) = d1+d2+d3 + q*(d2+d3) + q^2*d3.
    let d23 = add(d2, d3);
    let d123 = add(d1, d23);
    let u = add(d123, add(q(d23), minus_i(d3)));
    let y1 = add(add(d0, d123), sub(q(u), u));
    // Bins 1 and 5 have sum 2*(d0 - i*d2). The other odd pair uses q^3.
    let e1 = add(d0, minus_i(d2));
    let y5 = add(e1, sub(e1, y1));
    let e3 = sub(d0, minus_i(d2));
    let t = minus_i(q(sub(d1, minus_i(d3))));
    [
        even[0],
        y1,
        even[1],
        add(e3, t),
        even[2],
        y5,
        even[3],
        sub(e3, t),
    ]
}
/// One FFT per call. Newton lanes hold consecutive output frequencies.
#[inline(always)]
pub(super) fn single<V: Lane>(x: &mut [C<V::S>; 8], method: Leaf<'_, V::S>) {
    if V::WIDTH == 1 || matches!(method, Leaf::Reduced) {
        let result = leaf(
            x.map(|v| C {
                re: Scalar(v.re),
                im: Scalar(v.im),
            }),
            method,
        );
        *x = result.map(|z| C {
            re: z.re.0,
            im: z.im.0,
        });
        return;
    }
    let zero = V::splat(V::S::default());
    if let Leaf::Triangles(w) = method {
        let mut u = [C::default(); 8];
        for i in (0..8).step_by(V::WIDTH) {
            let mut sum = C { re: zero, im: zero };
            for (j, z) in x.iter().enumerate().skip(i) {
                sum = mac(
                    sum,
                    C {
                        re: V::splat(z.re),
                        im: V::splat(z.im),
                    },
                    C {
                        re: V::gather(|k| w.upper.re[j][i + k]),
                        im: V::gather(|k| w.upper.im[j][i + k]),
                    },
                );
            }
            scatter(sum, |k, z| u[i + k] = z);
        }
        for i in (0..8).step_by(V::WIDTH) {
            let mut sum = C { re: zero, im: zero };
            for (j, z) in u[..i + V::WIDTH].iter().enumerate() {
                sum = mac(
                    sum,
                    C {
                        re: V::splat(z.re),
                        im: V::splat(z.im),
                    },
                    C {
                        re: V::gather(|k| w.lower.re[j][i + k]),
                        im: V::gather(|k| w.lower.im[j][i + k]),
                    },
                );
            }
            scatter(sum, |k, z| x[i + k] = z);
        }
    } else {
        let a = x.map(|z| C {
            re: Scalar(z.re),
            im: Scalar(z.im),
        });
        let e = fft4(a[0], a[2], a[4], a[6]);
        let o = fft4(a[1], a[3], a[5], a[7]);
        let s = FRAC_1_SQRT_2;
        let re = [1., s, 0., -s, -1., -s, 0., s];
        let im = [0., -s, -1., -s, 0., s, 1., s];
        for i in (0..8).step_by(V::WIDTH) {
            let even = gather::<V>(|k| {
                let z = e[(i + k) % 4];
                C {
                    re: z.re.0,
                    im: z.im.0,
                }
            });
            let odd = gather::<V>(|k| {
                let z = o[(i + k) % 4];
                C {
                    re: z.re.0,
                    im: z.im.0,
                }
            });
            let w = C {
                re: V::gather(|k| V::S::from_f64(re[i + k])),
                im: V::gather(|k| V::S::from_f64(im[i + k])),
            };
            scatter(mac(even, odd, w), |k, z| x[i + k] = z);
        }
    }
}
