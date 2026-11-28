use super::{
    Complex as C, Core, Real, Variant,
    lanes::{Lane, Scalar},
    leaf::{self, Leaf},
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
    for (j, z) in leaf::leaf(x, core.leaf(false)).into_iter().enumerate() {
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
        let z = leaf::leaf(a, core.leaf(false));
        for (j, z) in z.into_iter().enumerate() {
            z.re.scatter(|k, v| tile[2 * j * w + k] = v);
            z.im.scatter(|k, v| tile[(2 * j + 1) * w + k] = v);
        }
    }
}

#[inline(always)]
fn leaves<V: Lane>(rows: &mut [C<V::S>], method: Leaf<'_, V::S>, natural: bool, across: bool) {
    let width = V::WIDTH;
    let mut start = 0;
    if across {
        for group in rows.chunks_exact_mut(8 * width) {
            let input = std::array::from_fn(|j| {
                leaf::gather::<V>(|k| group[k * 8 + if natural { j } else { REVERSE8[j] }])
            });
            let z = leaf::leaf(input, method);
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
        leaf::single::<V>(row, method);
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
    newton: bool,
    inverse: bool,
) {
    let stride = input.len() / 16;
    let mut indices = [0; 8];
    for (k, i) in indices[..V::WIDTH].iter_mut().enumerate() {
        *i = base[2 * k];
        assert!(*i < stride);
    }
    let read = |side: usize| {
        let at = |j: usize| {
            leaf::gather::<V>(|k| {
                // 2*j+side is in 0..16 and every lane offset was checked against stride.
                let mut z = unsafe { *input.get_unchecked((2 * j + side) * stride + indices[k]) };
                if inverse {
                    std::mem::swap(&mut z.re, &mut z.im);
                }
                z
            })
        };
        [at(0), at(1), at(2), at(3), at(4), at(5), at(6), at(7)]
    };
    let a = leaf::fused_leaf(read(0), newton);
    let b = leaf::fused_leaf(read(1), newton);
    let out = &mut out[..16 * V::WIDTH];
    leaf::merge16::<V>(a, b, |j, v| {
        leaf::scatter(v, |k, z| out[16 * k + j] = z);
    });
}

// Adjacent SIMD lanes read adjacent residues. Reverse only the small row
// index when choosing output streams, outside the sixteen butterflies.
#[inline(always)]
fn adjacent16<V: Lane, const LANES: usize>(
    input: &[C<V::S>],
    out: &mut [C<V::S>],
    newton: bool,
    inverse: bool,
) {
    let stride = input.len() / 16;
    let rows = out.as_chunks_mut::<16>().0;
    for r in (0..stride).step_by(LANES) {
        let index = if stride == 1 {
            0
        } else {
            r.reverse_bits() >> (usize::BITS - stride.ilog2())
        };
        let mut streams = rows.chunks_exact_mut(stride / LANES);
        let dst: [_; LANES] = std::array::from_fn(|_| &mut streams.next().unwrap()[index]);
        let read = |j: usize| {
            let mut v = V::load_complex(&input[j * stride + r..]);
            if inverse {
                std::mem::swap(&mut v.re, &mut v.im);
            }
            v
        };
        let a = leaf::fused_leaf(std::array::from_fn(|j| read(2 * j)), newton);
        let b = leaf::fused_leaf(std::array::from_fn(|j| read(2 * j + 1)), newton);
        leaf::merge16::<V>(a, b, |j, v| {
            leaf::scatter(v, |lane, z| dst[REVERSE8[lane] / (8 / LANES)][j] = z)
        });
    }
}

// Each SIMD lane computes an independent 128-point DIT subtransform.
// Adjacent input residues share cache lines; each output row is contiguous.
#[inline(always)]
fn tiled_leaves<V: Lane, const LANES: usize>(
    input: &[C<V::S>],
    out: &mut [C<V::S>],
    roots: &[C<V::S>],
    newton: bool,
    inverse: bool,
) {
    let stride = input.len() / 128;
    let mut parts = [C {
        re: V::splat(V::S::default()),
        im: V::splat(V::S::default()),
    }; 128];
    let (rows, _) = out.as_chunks_mut::<128>();
    for r in (0..stride).step_by(V::WIDTH) {
        for (g, &base) in REVERSE8.iter().enumerate() {
            let read = |j: usize| {
                let pos = (8 * j + base) * stride + r;
                let mut z = V::load_complex(&input[pos..pos + V::WIDTH]);
                if inverse {
                    std::mem::swap(&mut z.re, &mut z.im);
                }
                z
            };
            let a = leaf::fused_leaf(std::array::from_fn(|j| read(2 * j)), newton);
            let b = leaf::fused_leaf(std::array::from_fn(|j| read(2 * j + 1)), newton);
            leaf::merge16::<V>(a, b, |j, v| parts[g * 16 + j] = v);
        }
        // Reversing the low lane bits selects distinct output streams. The
        // other bits address the same 128-point row within each stream.
        let index = r.reverse_bits() >> (usize::BITS - stride.ilog2());
        let mut streams = rows.chunks_exact_mut(stride / LANES);
        let dst: [_; LANES] = std::array::from_fn(|_| &mut streams.next().unwrap()[index]);
        for j in 0..16 {
            let z = leaf::radix8(
                |i| parts[16 * i + j],
                |i| {
                    let w = roots[16 * i + j];
                    C {
                        re: V::splat(w.re),
                        im: V::splat(w.im),
                    }
                },
            );
            for (i, v) in z.into_iter().enumerate() {
                leaf::scatter(v, |k, value| {
                    dst[REVERSE8[k] / (8 / LANES)][16 * i + j] = value
                });
            }
        }
    }
}

// Write the final stage straight back to an in-place caller. Normalize and
// restore the component order on the final store: S(z) = i*conj(z), so
// S(FFT(S(x)))/N is the inverse. A register swap needs no arithmetic.
#[inline(always)]
fn finish<V: Lane, const R: usize>(
    src: &[C<V::S>],
    dst: &mut [C<V::S>],
    roots: &[C<V::S>],
    inverse: bool,
) {
    let h = src.len() / R;
    let mut src_rows = src.chunks_exact(h);
    let rows: [_; R] = std::array::from_fn(|_| src_rows.next().unwrap());
    let mut dst_rows = dst.chunks_exact_mut(h);
    let mut rows_out: [_; R] = std::array::from_fn(|_| dst_rows.next().unwrap());
    let scale = V::splat(V::S::from_f64(1. / src.len() as f64));
    for j in (0..h).step_by(V::WIDTH) {
        let load = |i: usize| V::load_complex(&rows[i][j..j + V::WIDTH]);
        let root = |i: usize| V::load_complex(&roots[i * h + j..i * h + j + V::WIDTH]);
        let mut write = |values: &[C<V>]| {
            for (row, &z) in rows_out.iter_mut().zip(values) {
                let result = if inverse {
                    C {
                        re: z.im.mul(scale),
                        im: z.re.mul(scale),
                    }
                } else {
                    z
                };
                V::store_complex(&mut row[j..j + V::WIDTH], result);
            }
        };
        match R {
            8 => write(&leaf::radix8(load, root)),
            4 => write(&leaf::radix4(
                [load(0), load(1), load(2), load(3)],
                [root(1), root(2), root(3)],
            )),
            2 => {
                let a = load(0);
                let b = leaf::mul(load(1), root(1));
                write(&[leaf::add(a, b), leaf::sub(a, b)]);
            }
            _ => unreachable!(),
        }
    }
}

#[inline(always)]
fn radix8_blocks<V: Lane>(x: &mut [C<V::S>], roots: &[C<V::S>], h: usize) {
    for block in x.chunks_exact_mut(8 * h) {
        let mut rows = block.chunks_exact_mut(h);
        let mut rows: [_; 8] = std::array::from_fn(|_| rows.next().unwrap());
        for j in (0..h).step_by(V::WIDTH) {
            let load = |i: usize| V::load_complex(&rows[i][j..j + V::WIDTH]);
            let z = leaf::radix8(load, |i| {
                V::load_complex(&roots[i * h + j..i * h + j + V::WIDTH])
            });
            for (r, v) in rows.iter_mut().zip(z) {
                V::store_complex(&mut r[j..j + V::WIDTH], v);
            }
        }
    }
}

#[inline(always)]
fn merge_stages<V: Lane>(
    x: &mut [C<V::S>],
    roots: &[C<V::S>],
    mut h: usize,
    last: Option<(&mut [C<V::S>], bool)>,
) {
    let n = x.len();
    if n == 16 {
        if let Some((dst, inverse)) = last {
            if inverse {
                let scale = V::S::from_f64(1. / n as f64);
                for (y, z) in dst.iter_mut().zip(x) {
                    *y = C {
                        re: z.im * scale,
                        im: z.re * scale,
                    };
                }
            } else {
                dst.copy_from_slice(x);
            }
        }
        return;
    }
    // Finish two consecutive radix-8 levels while each 8,192-point block is
    // resident in cache. Keep the final normalized write in its existing path.
    if h == 128 && n > 8192 && super::use_radix8(n, h) && super::use_radix8(n, 8 * h) {
        for tile in x.chunks_exact_mut(64 * h) {
            radix8_blocks::<V>(tile, roots, h);
            radix8_blocks::<V>(tile, roots, 8 * h);
        }
        h *= 64;
    }
    while super::use_radix8(x.len(), h) {
        if h * 8 == n
            && let Some((dst, inv)) = last
        {
            finish::<V, 8>(x, dst, roots, inv);
            return;
        }
        radix8_blocks::<V>(x, roots, h);
        h *= 8;
    }
    while h <= x.len() / 4 {
        if h * 4 == n
            && let Some((dst, inv)) = last
        {
            finish::<V, 4>(x, dst, roots, inv);
            return;
        }
        let (w2, rest) = roots[h..4 * h].split_at(h);
        let (w1, w3) = rest.split_at(h);
        for block in x.chunks_exact_mut(4 * h) {
            let (ab, cd) = block.split_at_mut(2 * h);
            let (a, b) = ab.split_at_mut(h);
            let (c, d) = cd.split_at_mut(h);
            let w = V::WIDTH;
            for (j, (((a, b), c), d)) in a
                .chunks_exact_mut(w)
                .zip(b.chunks_exact_mut(w))
                .zip(c.chunks_exact_mut(w))
                .zip(d.chunks_exact_mut(w))
                .enumerate()
            {
                let offset = j * w;
                let weights = [w2, w1, w3].map(|s| V::load_complex(&s[offset..offset + w]));
                let result = leaf::radix4(
                    [
                        V::load_complex(a),
                        V::load_complex(b),
                        V::load_complex(c),
                        V::load_complex(d),
                    ],
                    weights,
                );
                for (dst, z) in [a, b, c, d].into_iter().zip(result) {
                    V::store_complex(dst, z);
                }
            }
        }
        h *= 4;
    }
    if h < x.len() {
        if let Some((dst, inv)) = last {
            finish::<V, 2>(x, dst, roots, inv);
            return;
        }
        stages::<V>(x, roots, h, true);
    }
}

#[inline(always)]
fn gather_leaves16<V: Lane>(
    input: &[C<V::S>],
    out: &mut [C<V::S>],
    offsets: &[usize],
    newton: bool,
    inverse: bool,
) {
    let pairs = input.len() / 16;
    let full = pairs / V::WIDTH * V::WIDTH;
    for pair in (0..full).step_by(V::WIDTH) {
        sixteen::<V>(
            input,
            &mut out[16 * pair..],
            &offsets[2 * pair..],
            newton,
            inverse,
        );
    }
    for pair in full..pairs {
        sixteen::<Scalar<V::S>>(
            input,
            &mut out[16 * pair..],
            &offsets[2 * pair..],
            newton,
            inverse,
        );
    }
}

#[inline(always)]
pub(super) fn run_tiled<V: Lane, const LANES: usize>(
    core: &mut Core<V::S>,
    rows: &mut [C<V::S>],
    inverse: bool,
    source: Option<&[C<V::S>]>,
) {
    if core.n == 128 {
        let roots = &core.roots[..128];
        let work = &mut core.work[..128];
        // Eight independent length-16 rows and their one radix-8 merge.
        // Selecting the direction here keeps both index bounds and lane swaps constant.
        for dst in rows.as_chunks_mut::<128>().0 {
            let src = source.map(|x| &x[..128]).unwrap_or(dst);
            if inverse {
                adjacent16::<V, LANES>(src, work, false, true);
                finish::<V, 8>(work, dst, roots, true);
            } else {
                adjacent16::<V, LANES>(
                    src,
                    work,
                    core.algorithm == super::Algorithm::Newton8,
                    false,
                );
                finish::<V, 8>(work, dst, roots, false);
            }
        }
        return;
    }
    let tile = if core.n >= 1024 { 128 } else { 16 };
    let prepare =
        |src: &[C<V::S>], dst: &mut [C<V::S>], roots: &[C<V::S>], newton: bool, inv: bool| {
            if tile == 128 {
                tiled_leaves::<V, LANES>(src, dst, roots, newton, inv);
            } else {
                adjacent16::<V, LANES>(src, dst, newton, inv);
            }
        };
    let newton = !inverse && core.algorithm == super::Algorithm::Newton8;
    if let Some(source) = source {
        if inverse {
            prepare(source, &mut core.work, &core.roots, false, true);
            merge_stages::<V>(&mut core.work, &core.roots, tile, Some((rows, true)));
        } else {
            prepare(source, rows, &core.roots, newton, false);
            merge_stages::<V>(rows, &core.roots, tile, None);
        }
    } else {
        for row in rows.chunks_exact_mut(core.n) {
            prepare(row, &mut core.work, &core.roots, newton, inverse);
            merge_stages::<V>(&mut core.work, &core.roots, tile, Some((row, inverse)));
        }
    }
}

#[inline(always)]
pub(super) fn run<V: Lane>(
    core: &mut Core<V::S>,
    rows: &mut [C<V::S>],
    inverse: bool,
    source: Option<&[C<V::S>]>,
) {
    let n = core.n;
    let across = matches!(core.variant, Variant::Across | Variant::Fused);
    if n == 8 {
        if let Some(source) = source {
            rows.copy_from_slice(source);
        }
        if inverse {
            for z in &mut *rows {
                z.im = -z.im;
            }
        }
        leaves::<V>(rows, core.leaf(inverse), true, across);
        if inverse {
            scale_inverse(rows, n);
        }
        return;
    }
    if let Some(source) = source {
        if inverse {
            gather_leaves16::<V>(source, &mut core.work, &core.offsets, false, true);
            merge_stages::<V>(&mut core.work, &core.roots, 16, Some((rows, true)));
            return;
        }
        gather_leaves16::<V>(
            source,
            rows,
            &core.offsets,
            core.algorithm == super::Algorithm::Newton8,
            false,
        );
        merge_stages::<V>(rows, &core.roots, 16, None);
        return;
    }
    for x in rows.chunks_exact_mut(n) {
        if core.variant == Variant::Fused {
            gather_leaves16::<V>(
                x,
                &mut core.work,
                &core.offsets,
                !inverse && core.algorithm == super::Algorithm::Newton8,
                inverse,
            );
            merge_stages::<V>(&mut core.work, &core.roots, 16, Some((x, inverse)));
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
            leaves::<V>(x, core.leaf(inverse), false, across);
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
