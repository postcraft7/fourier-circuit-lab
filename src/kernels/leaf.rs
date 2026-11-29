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
pub(super) fn fft4<V: Lane>(a: C<V>, b: C<V>, c: C<V>, d: C<V>) -> [C<V>; 4] {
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

// Pair j with 7-j. The two output bins k and 7-k share the cosine sum,
// and use opposite signs of the sine sum. Each lane holds a separate column.
#[cfg(feature = "upstream-experiments")]
#[inline(always)]
fn radix7<V: Lane>(read: impl Fn(usize) -> C<V>, mut write: impl FnMut(usize, C<V>)) {
    // Positive-angle cosines and sines for k = 1, 2, 3.
    let cos = [
        0.623_489_801_858_733_5,
        -0.222_520_933_956_314_4,
        -0.900_968_867_902_419_1,
    ];
    let sin = [
        0.781_831_482_468_029_8,
        0.974_927_912_181_823_6,
        0.433_883_739_117_558_1,
    ];
    let x0 = read(0);
    let mut dc = x0;
    let pairs: [_; 3] = std::array::from_fn(|j| {
        let (x, y) = (read(j + 1), read(6 - j));
        let sum = add(x, y);
        dc = add(dc, sum);
        (sum, minus_i(sub(x, y)))
    });
    write(0, dc);
    let zero = V::splat(V::S::default());
    for k in 1..=3 {
        let mut even = x0;
        let mut odd = C { re: zero, im: zero };
        for (j, &(sum, diff)) in pairs.iter().enumerate() {
            let phase = (k * (j + 1)) % 7;
            let index = phase.min(7 - phase) - 1;
            let c = V::splat(V::S::from_f64(cos[index]));
            let s = V::splat(V::S::from_f64(if phase <= 3 {
                sin[index]
            } else {
                -sin[index]
            }));
            even.re = even.re.plus(sum.re, c);
            even.im = even.im.plus(sum.im, c);
            odd.re = odd.re.plus(diff.re, s);
            odd.im = odd.im.plus(diff.im, s);
        }
        write(k, add(even, odd));
        write(7 - k, sub(even, odd));
    }
}

/// Method zero follows the normal planner. All other methods are bound at plan creation.
#[inline(always)]
pub(super) fn scheduled_odd<V: Lane, const R: usize, const METHOD: u8>(
    term: impl Fn(usize) -> C<V>,
    mut write: impl FnMut(usize, C<V>),
) {
    #[cfg(feature = "upstream-experiments")]
    if R == 7 {
        radix7::<V>(term, write);
        return;
    }
    #[cfg(feature = "upstream-experiments")]
    if R == 5 && METHOD != 0 {
        let x = std::array::from_fn(term);
        let bins = match METHOD {
            1 => super::radix5_generated::cosine_factored(x),
            2 => super::radix5_generated::winograd(x),
            3 => super::radix5_generated::current(x),
            _ => unreachable!(),
        };
        for (k, z) in bins.into_iter().enumerate() {
            write(k, z);
        }
        return;
    }
    short_odd::<V, R>(term, &mut write);
}

#[inline(always)]
pub(super) fn short_odd<V: Lane, const R: usize>(
    term: impl Fn(usize) -> C<V>,
    mut write: impl FnMut(usize, C<V>),
) {
    let (a, b, c) = (term(0), term(1), term(2));
    let scaled = |z: C<V>, w: f64| {
        let w = V::splat(V::S::from_f64(w));
        C {
            re: z.re.mul(w),
            im: z.im.mul(w),
        }
    };
    if R == 3 {
        let p = add(b, c);
        let h = add(a, scaled(p, -0.5));
        let t = scaled(minus_i(sub(b, c)), 0.8660254037844386);
        write(0, add(a, p));
        write(1, add(h, t));
        write(2, sub(h, t));
    } else {
        let (d, e) = (term(3), term(4));
        let (p, q) = (add(b, e), add(c, d));
        let (u, v) = (minus_i(sub(b, e)), minus_i(sub(c, d)));
        // cos(2pi/5), cos(4pi/5), sin(2pi/5), sin(4pi/5).
        let (c1, c2, s1, s2) = (
            0.30901699437494745,
            -0.8090169943749473,
            0.9510565162951535,
            0.5877852522924731,
        );
        let h1 = add(a, add(scaled(p, c1), scaled(q, c2)));
        let h2 = add(a, add(scaled(p, c2), scaled(q, c1)));
        let t1 = add(scaled(u, s1), scaled(v, s2));
        let t2 = sub(scaled(u, s2), scaled(v, s1));
        write(0, add(a, add(p, q)));
        write(1, add(h1, t1));
        write(2, add(h2, t2));
        write(3, sub(h2, t2));
        write(4, sub(h1, t1));
    }
}

#[inline(always)]
pub(super) fn merge16<V: Lane>(a: [C<V>; 8], b: [C<V>; 8], mut store: impl FnMut(usize, C<V>)) {
    let c = V::splat(V::S::from_f64(0.9238795325112867));
    let t = V::splat(V::S::from_f64(0.3826834323650898));
    let z = V::splat(V::S::default());
    let (nc, nt) = (z.sub(c), z.sub(t));
    let rotate = |j: usize, re, im| mul(b[j], C { re, im });
    let s = V::splat(V::S::from_f64(std::f64::consts::FRAC_1_SQRT_2));
    let t = [
        b[0],
        rotate(1, c, nt),
        rotate_eighth(b[2], s),
        rotate(3, t, nc),
        minus_i(b[4]),
        rotate(5, nt, nc),
        minus_i(rotate_eighth(b[6], s)),
        rotate(7, nc, nt),
    ];
    for j in 0..8 {
        store(j, add(a[j], t[j]));
        store(j + 8, sub(a[j], t[j]));
    }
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
    // At odd roots, t^4 = -1 leaves the cubic D(t) = sum d_j*t^j.
    // Expanding the Newton evaluation D(1)+(q-1)*D[1,q] and using q^2=-i
    // gives (d0-i*d2)+q*(d1-i*d3). The opposite root reuses both terms.
    let e1 = add(d0, minus_i(d2));
    let t1 = q(add(d1, minus_i(d3)));
    let e3 = sub(d0, minus_i(d2));
    let t3 = minus_i(q(sub(d1, minus_i(d3))));
    [
        even[0],
        add(e1, t1),
        even[1],
        add(e3, t3),
        even[2],
        sub(e1, t1),
        even[3],
        sub(e3, t3),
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
