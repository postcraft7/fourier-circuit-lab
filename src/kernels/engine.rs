use super::{
    Complex as C, Core, Real, Variant,
    lanes::{Lane, Scalar},
    leaf::{self, Weights},
};
const REVERSE8: [usize; 8] = [0, 4, 2, 6, 1, 5, 3, 7];

#[inline(always)]
fn split_group<V: Lane>(
    core: &Core<V::S>,
    re: &mut [V::S],
    im: &mut [V::S],
    rows: usize,
    base: usize,
) {
    let x = std::array::from_fn(|j| C {
        re: V::gather(|k| re[j * rows + base + k]),
        im: V::gather(|k| im[j * rows + base + k]),
    });
    for (j, z) in leaf::leaf(x, core.weights.as_deref())
        .into_iter()
        .enumerate()
    {
        z.re.scatter(|k, v| re[j * rows + base + k] = v);
        z.im.scatter(|k, v| im[j * rows + base + k] = v);
    }
}
#[inline(always)]
pub(super) fn packed<V: Lane>(core: &Core<V::S>, x: &mut [V::S], split_planes: bool) {
    let w = V::WIDTH;
    if split_planes {
        let rows = x.len() / 16;
        let (re, im) = x.split_at_mut(8 * rows);
        let end = rows / w * w;
        for base in (0..end).step_by(w) {
            split_group::<V>(core, re, im, rows, base);
        }
        for base in end..rows {
            split_group::<Scalar<V::S>>(core, re, im, rows, base);
        }
        return;
    }
    for tile in x.chunks_exact_mut(16 * w) {
        let a = std::array::from_fn(|j| C {
            re: V::gather(|k| tile[2 * j * w + k]),
            im: V::gather(|k| tile[(2 * j + 1) * w + k]),
        });
        let z = leaf::leaf(a, core.weights.as_deref());
        for (j, z) in z.into_iter().enumerate() {
            z.re.scatter(|k, v| tile[2 * j * w + k] = v);
            z.im.scatter(|k, v| tile[(2 * j + 1) * w + k] = v);
        }
    }
}

#[inline(always)]
fn leaves<V: Lane>(
    rows: &mut [C<V::S>],
    weights: Option<&Weights<V::S>>,
    natural: bool,
    across: bool,
) {
    let width = V::WIDTH;
    let mut start = 0;
    if across {
        for group in rows.chunks_exact_mut(8 * width) {
            let input = std::array::from_fn(|j| {
                leaf::gather::<V>(|k| group[k * 8 + if natural { j } else { REVERSE8[j] }])
            });
            let z = leaf::leaf(input, weights);
            for (j, v) in z.into_iter().enumerate() {
                leaf::scatter(v, |k, t| group[k * 8 + j] = t);
            }
            start += 8 * width;
        }
    }
    for row in rows[start..].as_chunks_mut::<8>().0 {
        if !natural {
            row.swap(1, 4);
            row.swap(3, 6);
        }
        leaf::single::<V>(row, weights);
    }
}

#[inline(always)]
fn stages<V: Lane>(x: &mut [C<V::S>], roots: &[C<V::S>], mut half: usize, stage_major: bool) {
    let n = x.len();
    while half < n {
        let step = n / (2 * half);
        for block in x.chunks_exact_mut(half * 2) {
            let (lo, hi) = block.split_at_mut(half);
            for k in (0..half).step_by(V::WIDTH) {
                let u = leaf::gather::<V>(|j| lo[k + j]);
                let v = leaf::gather::<V>(|j| hi[k + j]);
                let w = leaf::gather::<V>(|j| {
                    roots[if stage_major {
                        half + k + j
                    } else {
                        (k + j) * step
                    }]
                });
                let t = leaf::mul(v, w);
                leaf::scatter(leaf::add(u, t), |j, z| lo[k + j] = z);
                leaf::scatter(leaf::sub(u, t), |j, z| hi[k + j] = z);
            }
        }
        half *= 2;
    }
}

/// Gather natural-order leaves directly and join a pair before its first store.
#[inline(always)]
pub(super) fn sixteen<V: Lane>(
    input: &[C<V::S>],
    out: &mut [C<V::S>],
    base: &[usize],
    roots: &[C<V::S>],
    weights: Option<&Weights<V::S>>,
    inverse: bool,
) {
    let stride = input.len() / 8;
    let read = |side: usize| {
        std::array::from_fn(|j| {
            leaf::gather::<V>(|k| {
                let mut z = input[base[2 * k + side] + j * stride];
                if inverse {
                    z.im = -z.im;
                }
                z
            })
        })
    };
    let a = leaf::leaf(read(0), weights);
    let b = leaf::leaf(read(1), weights);
    for j in 0..8 {
        let w = roots[8 + j];
        let t = leaf::mul(
            b[j],
            C {
                re: V::splat(w.re),
                im: V::splat(w.im),
            },
        );
        leaf::scatter(leaf::add(a[j], t), |k, z| out[16 * k + j] = z);
        leaf::scatter(leaf::sub(a[j], t), |k, z| out[16 * k + j + 8] = z);
    }
}

#[inline(always)]
pub(super) fn run<V: Lane>(core: &mut Core<V::S>, rows: &mut [C<V::S>], inverse: bool) {
    let n = core.n;
    let across = matches!(core.variant, Variant::Across | Variant::Fused);
    let weights = if inverse {
        None
    } else {
        core.weights.as_deref()
    };
    if n == 8 {
        if inverse {
            for z in &mut *rows {
                z.im = -z.im;
            }
        }
        leaves::<V>(rows, weights, true, across);
        if inverse {
            scale_inverse(rows, n);
        }
        return;
    }
    for x in rows.chunks_exact_mut(n) {
        if core.variant == Variant::Fused {
            let w = V::WIDTH;
            let full = (n / 16 / w) * w;
            for pair in (0..full).step_by(w) {
                sixteen::<V>(
                    x,
                    &mut core.work[16 * pair..],
                    &core.offsets[2 * pair..],
                    &core.roots,
                    weights,
                    inverse,
                );
            }
            for pair in full..n / 16 {
                sixteen::<Scalar<V::S>>(
                    x,
                    &mut core.work[16 * pair..],
                    &core.offsets[2 * pair..],
                    &core.roots,
                    weights,
                    inverse,
                );
            }
            stages::<V>(&mut core.work, &core.roots, 16, true);
            if inverse {
                let r = V::S::from_f64(1. / n as f64);
                for (d, z) in x.iter_mut().zip(&core.work) {
                    *d = C {
                        re: z.re * r,
                        im: -z.im * r,
                    };
                }
            } else {
                x.copy_from_slice(&core.work);
            }
        } else {
            if inverse {
                for z in &mut *x {
                    z.im = -z.im;
                }
            }
            for i in 0..n {
                let j = i.reverse_bits() >> (usize::BITS - n.ilog2());
                if i < j {
                    x.swap(i, j);
                }
            }
            leaves::<V>(x, weights, false, across);
            stages::<V>(x, &core.roots, 8, across);
            if inverse {
                scale_inverse(x, n);
            }
        }
    }
}

#[inline(always)]
fn scale_inverse<T: Real>(x: &mut [C<T>], n: usize) {
    let r = T::from_f64(1. / n as f64);
    for z in x {
        z.re = z.re * r;
        z.im = -z.im * r;
    }
}
