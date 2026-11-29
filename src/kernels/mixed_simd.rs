//! Independent mixed-radix butterflies across adjacent frequency bins.
use super::{
    Complex as C, Real,
    lanes::{Lane, Scalar},
    leaf,
};

#[inline(always)]
fn block<V: Lane, const R: usize, const INV: bool, const METHOD: u8>(
    src: &[&[C<V::S>]; R],
    roots: &[&[C<V::S>]],
    dst: &mut [&mut [C<V::S>]; R],
    k: usize,
    scale: V,
) {
    let term = |r: usize| {
        leaf::mul(
            V::load_complex(&src[r][k..]),
            V::load_complex(&roots[r - 1][k..]),
        )
    };
    let mut write = |r: usize, mut z: C<V>| {
        if INV {
            z = C {
                re: z.re.mul(scale),
                im: z.im.mul(V::splat(V::S::default()).sub(scale)),
            };
        }
        V::store_complex(&mut dst[r][k..], z);
    };
    leaf::scheduled_odd::<V, R, METHOD>(
        |r| {
            if r == 0 {
                V::load_complex(&src[0][k..])
            } else {
                term(r)
            }
        },
        &mut write,
    );
}

#[inline(always)]
fn pass<V: Lane, const R: usize, const INV: bool, const METHOD: u8>(
    x: &[C<V::S>],
    roots: &[C<V::S>],
    out: &mut [C<V::S>],
) {
    let n = out.len();
    let m = n / R;
    let mut x = x.chunks_exact(m);
    let mut w = roots.chunks_exact(m);
    let mut y = out.chunks_exact_mut(m);
    let src = std::array::from_fn(|_| x.next().unwrap());
    let roots: [_; R] = std::array::from_fn(|_| w.next().unwrap_or(&[]));
    let mut dst = std::array::from_fn(|_| y.next().unwrap());
    let norm = V::S::from_f64(1. / n as f64);
    let end = m / V::WIDTH * V::WIDTH;
    for k in (0..end).step_by(V::WIDTH) {
        block::<V, R, INV, METHOD>(&src, &roots, &mut dst, k, V::splat(norm));
    }
    for k in end..m {
        block::<Scalar<V::S>, R, INV, METHOD>(&src, &roots, &mut dst, k, Scalar(norm));
    }
}

#[inline(always)]
pub(super) fn merge<V: Lane>(
    r: usize,
    x: &[C<V::S>],
    roots: &[C<V::S>],
    out: &mut [C<V::S>],
    inverse: bool,
) {
    match (r, inverse) {
        (3, false) => pass::<V, 3, false, 0>(x, roots, out),
        (3, true) => pass::<V, 3, true, 0>(x, roots, out),
        (5, false) => pass::<V, 5, false, 0>(x, roots, out),
        (5, true) => pass::<V, 5, true, 0>(x, roots, out),
        _ => unreachable!(),
    }
}

#[cfg(feature = "upstream-experiments")]
#[inline(always)]
pub(super) fn merge_five<V: Lane, const METHOD: u8>(
    radix: usize,
    x: &[C<V::S>],
    roots: &[C<V::S>],
    out: &mut [C<V::S>],
    inverse: bool,
) {
    debug_assert_eq!(radix, 5);
    if inverse {
        pass::<V, 5, true, METHOD>(x, roots, out);
    } else {
        pass::<V, 5, false, METHOD>(x, roots, out);
    }
}
