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
// The layout mapping is specialized outside the butterfly loops. A column can
// end directly in a contiguous output row, or start from one for the inverse.
trait Plane<T: Copy> {
    fn get(&self, row: usize, col: usize) -> C<T>;
    fn set(&mut self, row: usize, col: usize, z: C<T>);
}

struct InPlace<'a, T>(&'a mut [C<T>], usize);
impl<T: Copy> Plane<T> for InPlace<'_, T> {
    #[inline(always)]
    fn get(&self, r: usize, c: usize) -> C<T> {
        self.0[r * self.1 + c]
    }
    #[inline(always)]
    fn set(&mut self, r: usize, c: usize, z: C<T>) {
        self.0[r * self.1 + c] = z;
    }
}

struct Exchange<'a, T, const FROM_ROWS: bool> {
    src: &'a [C<T>],
    dst: &'a mut [C<T>],
    rows: usize,
    cols: usize,
}
impl<T: Copy, const FROM_ROWS: bool> Plane<T> for Exchange<'_, T, FROM_ROWS> {
    #[inline(always)]
    fn get(&self, r: usize, c: usize) -> C<T> {
        self.src[if FROM_ROWS {
            c * self.rows + r
        } else {
            r * self.cols + c
        }]
    }
    #[inline(always)]
    fn set(&mut self, r: usize, c: usize, z: C<T>) {
        self.dst[if FROM_ROWS {
            r * self.cols + c
        } else {
            c * self.rows + r
        }] = z;
    }
}
#[inline(always)]
fn group<V: Lane>(
    core: &Core<V::S>,
    plane: &mut impl Plane<V::S>,
    col: usize,
    s: &mut [V::S],
    inverse: bool,
) {
    let n = core.n;
    let bases: &[usize] = if n == 8 { &[0] } else { &core.offsets };
    for (g, &base) in bases.iter().enumerate() {
        let x = std::array::from_fn(|j| {
            leaf::gather::<V>(|lane| {
                let mut z = plane.get(base + j * (n / 8), col + lane);
                if inverse {
                    std::mem::swap(&mut z.re, &mut z.im);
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
    for i in 0..n {
        let mut v = load::<V>(s, i);
        if inverse {
            v = C {
                re: v.im.mul(scale),
                im: v.re.mul(scale),
            };
        }
        leaf::scatter(v, |k, z| plane.set(i, col + k, z));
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
    columns::<V>(core, &mut InPlace(plane, stride), stride, s, inverse);
}

#[inline(always)]
pub(super) fn exchange<V: Lane>(
    core: &Core<V::S>,
    src: &[C<V::S>],
    dst: &mut [C<V::S>],
    cols: usize,
    s: &mut [V::S],
    inverse: bool,
) {
    if inverse {
        columns::<V>(
            core,
            &mut Exchange::<_, true> {
                src,
                dst,
                rows: core.n,
                cols,
            },
            cols,
            s,
            true,
        );
    } else {
        columns::<V>(
            core,
            &mut Exchange::<_, false> {
                src,
                dst,
                rows: core.n,
                cols,
            },
            cols,
            s,
            false,
        );
    }
}

#[inline(always)]
fn columns<V: Lane>(
    core: &Core<V::S>,
    plane: &mut impl Plane<V::S>,
    stride: usize,
    s: &mut [V::S],
    inverse: bool,
) {
    let end = stride / V::WIDTH * V::WIDTH;
    for col in (0..end).step_by(V::WIDTH) {
        group::<V>(core, plane, col, s, inverse);
    }
    for col in end..stride {
        group::<Scalar<V::S>>(core, plane, col, s, inverse);
    }
}

// Good–Thomas: j = p*Q + q*P (mod P*Q), with coprime P,Q.
// Frequency k reads residues k mod P and k mod Q, with no inter-factor twiddle.
#[inline(always)]
fn good_group<V: Lane, const P: usize, const Q: usize, const METHOD: u8>(
    plane: &mut impl Plane<V::S>,
    col: usize,
    inverse: bool,
) {
    let read = |p: usize, q: usize| {
        let mut z = leaf::gather::<V>(|lane| plane.get((p * Q + q * P) % (P * Q), col + lane));
        if inverse {
            std::mem::swap(&mut z.re, &mut z.im);
        }
        z
    };
    let a: [[C<V>; Q]; P] = std::array::from_fn(|p| {
        if Q == 16 {
            let a = leaf::classical(std::array::from_fn(|i| read(p, 2 * i)));
            let b = leaf::classical(std::array::from_fn(|i| read(p, 2 * i + 1)));
            let mut out = [a[0]; Q];
            leaf::merge16(a, b, |k, v| out[k] = v);
            out
        } else if Q == 8 {
            let z = leaf::classical(std::array::from_fn(|q| read(p, q)));
            std::array::from_fn(|q| z[q])
        } else if Q == 4 {
            let z = leaf::fft4(read(p, 0), read(p, 1), read(p, 2), read(p, 3));
            std::array::from_fn(|q| z[q])
        } else if Q == 2 {
            let (a, b) = (read(p, 0), read(p, 1));
            std::array::from_fn(|q| {
                if q == 0 {
                    leaf::add(a, b)
                } else {
                    leaf::sub(a, b)
                }
            })
        } else {
            std::array::from_fn(|q| read(p, q))
        }
    });
    let norm = V::splat(V::S::from_f64(1. / (P * Q) as f64));
    for q in 0..Q {
        let mut z = [a[0][q]; P];
        leaf::scheduled_odd::<V, P, METHOD>(|p| a[p][q], |p, v| z[p] = v);
        for j in 0..P {
            let k = q + Q * j;
            let mut v = z[k % P];
            if inverse {
                v = C {
                    re: v.im.mul(norm),
                    im: v.re.mul(norm),
                };
            }
            leaf::scatter(v, |lane, u| plane.set(k, col + lane, u));
        }
    }
}
#[inline(always)]
fn good_columns<V: Lane, const P: usize, const Q: usize, const METHOD: u8>(
    plane: &mut impl Plane<V::S>,
    cols: usize,
    inverse: bool,
) {
    let end = cols / V::WIDTH * V::WIDTH;
    for c in (0..end).step_by(V::WIDTH) {
        good_group::<V, P, Q, METHOD>(plane, c, inverse);
    }
    for c in end..cols {
        good_group::<Scalar<V::S>, P, Q, METHOD>(plane, c, inverse);
    }
}
pub(super) fn coprime_length(n: usize) -> bool {
    matches!(n, 3 | 5 | 6 | 10 | 12 | 20 | 24 | 40 | 48 | 80)
}
#[inline(always)]
pub(super) fn coprime<V: Lane>(
    len: usize,
    cols: usize,
    src: Option<&[C<V::S>]>,
    dst: &mut [C<V::S>],
    inv: bool,
) {
    match src {
        None => coprime_plane::<V, 0>(len, cols, &mut InPlace(dst, cols), inv),
        Some(src) if inv => coprime_plane::<V, 0>(
            len,
            cols,
            &mut Exchange::<_, true> {
                src,
                dst,
                rows: len,
                cols,
            },
            inv,
        ),
        Some(src) => coprime_plane::<V, 0>(
            len,
            cols,
            &mut Exchange::<_, false> {
                src,
                dst,
                rows: len,
                cols,
            },
            inv,
        ),
    }
}

#[inline(always)]
fn coprime_plane<V: Lane, const METHOD: u8>(
    len: usize,
    cols: usize,
    plane: &mut impl Plane<V::S>,
    inv: bool,
) {
    match len {
        3 => good_columns::<V, 3, 1, METHOD>(plane, cols, inv),
        5 => good_columns::<V, 5, 1, METHOD>(plane, cols, inv),
        6 => good_columns::<V, 3, 2, METHOD>(plane, cols, inv),
        #[cfg(feature = "upstream-experiments")]
        7 => good_columns::<V, 7, 1, METHOD>(plane, cols, inv),
        10 => good_columns::<V, 5, 2, METHOD>(plane, cols, inv),
        12 => good_columns::<V, 3, 4, METHOD>(plane, cols, inv),
        20 => good_columns::<V, 5, 4, METHOD>(plane, cols, inv),
        24 => good_columns::<V, 3, 8, METHOD>(plane, cols, inv),
        40 => good_columns::<V, 5, 8, METHOD>(plane, cols, inv),
        48 => good_columns::<V, 3, 16, METHOD>(plane, cols, inv),
        80 => good_columns::<V, 5, 16, METHOD>(plane, cols, inv),
        _ => unreachable!(),
    }
}

struct Rows<'a, T> {
    src: Option<&'a [C<T>]>,
    dst: &'a mut [C<T>],
    len: usize,
}
impl<T: Copy> Plane<T> for Rows<'_, T> {
    #[inline(always)]
    fn get(&self, r: usize, c: usize) -> C<T> {
        self.src.unwrap_or(self.dst)[c * self.len + r]
    }
    #[inline(always)]
    fn set(&mut self, r: usize, c: usize, z: C<T>) {
        self.dst[c * self.len + r] = z;
    }
}
#[inline(always)]
pub(super) fn coprime_rows<V: Lane>(
    len: usize,
    src: Option<&[C<V::S>]>,
    dst: &mut [C<V::S>],
    inv: bool,
) {
    coprime_rows_method::<V, 0>(len, src, dst, inv);
}

#[inline(always)]
pub(super) fn coprime_rows_method<V: Lane, const METHOD: u8>(
    len: usize,
    src: Option<&[C<V::S>]>,
    dst: &mut [C<V::S>],
    inv: bool,
) {
    coprime_plane::<V, METHOD>(len, dst.len() / len, &mut Rows { src, dst, len }, inv);
}
