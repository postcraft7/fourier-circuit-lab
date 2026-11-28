//! SIMD across adjacent independent columns (or channels) of a row-major plane.
use super::{
    Complex as C, Core, Real,
    lanes::{Lane, Scalar},
    leaf,
};
#[inline(always)]
fn load<V: Lane>(s: &[V::S], k: usize) -> C<V> {
    let off = 2 * k * V::WIDTH;
    C {
        re: V::gather(|j| s[off + j]),
        im: V::gather(|j| s[off + V::WIDTH + j]),
    }
}
#[inline(always)]
fn store<V: Lane>(s: &mut [V::S], k: usize, z: C<V>) {
    let off = 2 * k * V::WIDTH;
    z.re.scatter(|j, a| s[off + j] = a);
    z.im.scatter(|j, a| s[off + V::WIDTH + j] = a);
}
#[inline(always)]
fn group<V: Lane>(
    core: &Core<V::S>,
    plane: &mut [C<V::S>],
    stride: usize,
    col: usize,
    s: &mut [V::S],
    inverse: bool,
) {
    let n = core.n;
    let bases: &[usize] = if n == 8 { &[0] } else { &core.offsets };
    for (g, &base) in bases.iter().enumerate() {
        let x = std::array::from_fn(|j| {
            leaf::gather::<V>(|lane| {
                let mut z = plane[(base + j * (n / 8)) * stride + col + lane];
                if inverse {
                    z.im = -z.im;
                }
                z
            })
        });
        let values = leaf::fused_leaf(x, !inverse && core.algorithm == super::Algorithm::Newton8);
        for (k, z) in values.into_iter().enumerate() {
            store(s, 8 * g + k, z);
        }
    }
    let mut half = 8;
    while half < n {
        if half >= 16 && super::use_radix8(n, half) {
            for block in (0..n).step_by(8 * half) {
                for j in 0..half {
                    let values = leaf::radix8(
                        |i| load::<V>(s, block + i * half + j),
                        |i| {
                            let w = core.roots[i * half + j];
                            C {
                                re: V::splat(w.re),
                                im: V::splat(w.im),
                            }
                        },
                    );
                    for (i, z) in values.into_iter().enumerate() {
                        store(s, block + i * half + j, z);
                    }
                }
            }
            half *= 8;
            continue;
        }
        if half >= 16 && half <= n / 4 {
            for block in (0..n).step_by(4 * half) {
                for j in 0..half {
                    let indices = [0, 1, 2, 3].map(|q| block + j + q * half);
                    let values = indices.map(|i| load::<V>(s, i));
                    let weights = [1, 2, 3].map(|q| {
                        let w = core.roots[q * half + j];
                        C {
                            re: V::splat(w.re),
                            im: V::splat(w.im),
                        }
                    });
                    for (i, z) in indices.into_iter().zip(leaf::radix4(values, weights)) {
                        store(s, i, z);
                    }
                }
            }
            half *= 4;
            continue;
        }
        for block in (0..n).step_by(2 * half) {
            for j in 0..half {
                let i = block + j;
                let a = load::<V>(s, i);
                let b = load::<V>(s, i + half);
                let w = core.roots[half + j];
                let t = leaf::mul(
                    b,
                    C {
                        re: V::splat(w.re),
                        im: V::splat(w.im),
                    },
                );
                store(s, i, leaf::add(a, t));
                store(s, i + half, leaf::sub(a, t));
            }
        }
        half *= 2;
    }
    let scale = V::splat(V::S::from_f64(1. / n as f64));
    let neg = V::splat(V::S::from_f64(-1. / n as f64));
    for i in 0..n {
        let mut v = load::<V>(s, i);
        if inverse {
            v.re = v.re.mul(scale);
            v.im = v.im.mul(neg);
        }
        leaf::scatter(v, |k, z| plane[i * stride + col + k] = z);
    }
}
#[inline(always)]
pub(super) fn transform<V: Lane>(
    core: &Core<V::S>,
    plane: &mut [C<V::S>],
    stride: usize,
    s: &mut [V::S],
    inverse: bool,
) {
    let end = stride / V::WIDTH * V::WIDTH;
    for col in (0..end).step_by(V::WIDTH) {
        group::<V>(core, plane, stride, col, s, inverse);
    }
    for col in end..stride {
        group::<Scalar<V::S>>(core, plane, stride, col, s, inverse);
    }
}
