//! Interleaved AVX2 butterflies. Each vector holds four complex f32 values or
//! two complex f64 values. A register transpose sends complete complex pairs
//! to their length-16 rows, and subsequent stages keep this layout.
use super::{Algorithm, Complex, Core, Real, use_radix8};
use super::{
    lanes::arch::{F32, F64, MergeLane},
    leaf,
};
use std::arch::x86_64::*;
use std::f64::consts::FRAC_1_SQRT_2;

trait Packed: Copy {
    type S: Real;
    type Stage: MergeLane<S = Self::S>;
    const WIDTH: usize;
    unsafe fn load(p: *const Complex<Self::S>) -> Self;
    unsafe fn store(self, p: *mut Complex<Self::S>);
    fn add(self, b: Self) -> Self;
    fn sub(self, b: Self) -> Self;
    fn mul(self, w: Self) -> Self;
    fn rotate(self, re: f64, im: f64) -> Self;
    fn scale(self, n: f64) -> Self;
    fn swap(self) -> Self;
    fn minus_i(self) -> Self;
    fn conjugate(self) -> Self;
    fn reverse(self) -> Self;
    unsafe fn transpose(rows: &[*mut Complex<Self::S>; 4], j: usize, v: [Self; 4]);
}

macro_rules! arithmetic {
    ($t:ty,$w:literal,$load:ident,$store:ident,$add:ident,$sub:ident,$mul:ident,$splat:ident,
     $fma:ident,$xor:ident,$real:expr,$imag:expr,$swap:expr,$sign:expr) => {
        type S = $t;
        const WIDTH: usize = $w;
        #[inline(always)]
        unsafe fn load(p: *const Complex<$t>) -> Self {
            unsafe { $load(p.cast()) }
        }
        #[inline(always)]
        unsafe fn store(self, p: *mut Complex<$t>) {
            unsafe { $store(p.cast(), self) }
        }
        #[inline(always)]
        fn add(self, b: Self) -> Self {
            unsafe { $add(self, b) }
        }
        #[inline(always)]
        fn sub(self, b: Self) -> Self {
            unsafe { $sub(self, b) }
        }
        #[inline(always)]
        fn mul(self, w: Self) -> Self {
            // fmaddsub subtracts on real lanes and adds on imaginary lanes.
            unsafe { $fma(self, ($real)(w), $mul(self.swap(), ($imag)(w))) }
        }
        #[inline(always)]
        fn rotate(self, re: f64, im: f64) -> Self {
            unsafe { $fma(self, $splat(re as $t), $mul(self.swap(), $splat(im as $t))) }
        }
        #[inline(always)]
        fn scale(self, n: f64) -> Self {
            unsafe { $mul(self, $splat(n as $t)) }
        }
        #[inline(always)]
        fn swap(self) -> Self {
            unsafe { ($swap)(self) }
        }
        #[inline(always)]
        fn minus_i(self) -> Self {
            self.swap().conjugate()
        }
        #[inline(always)]
        fn conjugate(self) -> Self {
            unsafe { $xor(self, $sign) }
        }
    };
}

impl Packed for __m256 {
    type Stage = F32;
    arithmetic!(
        f32,
        4,
        _mm256_loadu_ps,
        _mm256_storeu_ps,
        _mm256_add_ps,
        _mm256_sub_ps,
        _mm256_mul_ps,
        _mm256_set1_ps,
        _mm256_fmaddsub_ps,
        _mm256_xor_ps,
        _mm256_moveldup_ps,
        _mm256_movehdup_ps,
        _mm256_permute_ps::<0xb1>,
        _mm256_setr_ps(0., -0., 0., -0., 0., -0., 0., -0.)
    );
    #[inline(always)]
    fn reverse(self) -> Self {
        unsafe { _mm256_castpd_ps(_mm256_permute4x64_pd::<0x1b>(_mm256_castps_pd(self))) }
    }
    #[inline(always)]
    unsafe fn transpose(rows: &[*mut Complex<f32>; 4], j: usize, [a, b, c, d]: [Self; 4]) {
        // Unpack 64-bit complex pairs, then exchange the 128-bit halves.
        unsafe {
            let (a, b, c, d) = (
                _mm256_castps_pd(a),
                _mm256_castps_pd(b),
                _mm256_castps_pd(c),
                _mm256_castps_pd(d),
            );
            let (ab0, ab1) = (_mm256_unpacklo_pd(a, b), _mm256_unpackhi_pd(a, b));
            let (cd0, cd1) = (_mm256_unpacklo_pd(c, d), _mm256_unpackhi_pd(c, d));
            _mm256_castpd_ps(_mm256_permute2f128_pd::<0x20>(ab0, cd0)).store(rows[0].add(j));
            _mm256_castpd_ps(_mm256_permute2f128_pd::<0x20>(ab1, cd1)).store(rows[1].add(j));
            _mm256_castpd_ps(_mm256_permute2f128_pd::<0x31>(ab0, cd0)).store(rows[2].add(j));
            _mm256_castpd_ps(_mm256_permute2f128_pd::<0x31>(ab1, cd1)).store(rows[3].add(j));
        }
    }
}
impl Packed for __m256d {
    type Stage = F64;
    arithmetic!(
        f64,
        2,
        _mm256_loadu_pd,
        _mm256_storeu_pd,
        _mm256_add_pd,
        _mm256_sub_pd,
        _mm256_mul_pd,
        _mm256_set1_pd,
        _mm256_fmaddsub_pd,
        _mm256_xor_pd,
        _mm256_movedup_pd,
        _mm256_permute_pd::<15>,
        _mm256_permute_pd::<5>,
        _mm256_setr_pd(0., -0., 0., -0.)
    );
    #[inline(always)]
    fn reverse(self) -> Self {
        unsafe { _mm256_permute4x64_pd::<0x4e>(self) }
    }
    #[inline(always)]
    unsafe fn transpose(rows: &[*mut Complex<f64>; 4], j: usize, [a, b, c, d]: [Self; 4]) {
        unsafe {
            _mm256_permute2f128_pd::<0x20>(a, b).store(rows[0].add(j));
            _mm256_permute2f128_pd::<0x31>(a, b).store(rows[1].add(j));
            _mm256_permute2f128_pd::<0x20>(c, d).store(rows[0].add(j + 2));
            _mm256_permute2f128_pd::<0x31>(c, d).store(rows[1].add(j + 2));
        }
    }
}

#[inline(always)]
fn four<V: Packed>(a: V, b: V, c: V, d: V) -> [V; 4] {
    let (e, f) = (a.add(c), a.sub(c));
    let (g, h) = (b.add(d), b.sub(d).minus_i());
    [e.add(g), f.add(h), e.sub(g), f.sub(h)]
}

#[inline(always)]
fn eighth<V: Packed>(z: V) -> V {
    z.add(z.minus_i()).scale(FRAC_1_SQRT_2)
}

#[inline(always)]
fn eight<V: Packed, const NEWTON: bool>([a, b, c, d, e, f, g, h]: [V; 8]) -> [V; 8] {
    if NEWTON {
        // Reduced Newton cubic at the four odd eighth roots (see leaf::fused_leaf).
        let ev = four(a.add(e), b.add(f), c.add(g), d.add(h));
        let (u, v, w, t) = (a.sub(e), b.sub(f), c.sub(g).minus_i(), d.sub(h).minus_i());
        let (u1, u3) = (u.add(w), u.sub(w));
        let (v1, v3) = (eighth(v.add(t)), eighth(v.sub(t)).minus_i());
        [
            ev[0],
            u1.add(v1),
            ev[1],
            u3.add(v3),
            ev[2],
            u1.sub(v1),
            ev[3],
            u3.sub(v3),
        ]
    } else {
        let ev = four(a, c, e, g);
        let [o0, o1, o2, o3] = four(b, d, f, h);
        let (o1, o2, o3) = (eighth(o1), o2.minus_i(), eighth(o3).minus_i());
        [
            ev[0].add(o0),
            ev[1].add(o1),
            ev[2].add(o2),
            ev[3].add(o3),
            ev[0].sub(o0),
            ev[1].sub(o1),
            ev[2].sub(o2),
            ev[3].sub(o3),
        ]
    }
}

#[inline(always)]
fn leaf_group<V: Packed, const NEWTON: bool, const INVERSE: bool>(
    input: &[Complex<V::S>],
    work: &mut [Complex<V::S>],
    offsets: &[usize],
    r: usize,
) {
    let stride = input.len() / 16;
    // The planner selects powers of two with stride >= WIDTH. Every read
    // covers adjacent residues of one of the 16 input blocks. offsets[2*r]
    // bit-reverses a residue into a distinct, complete 16-value output row.
    let read = |j: usize| unsafe {
        let z = V::load(input.as_ptr().add(j * stride + r));
        if INVERSE { z.swap() } else { z }
    };
    let a = eight::<V, NEWTON>([
        read(0),
        read(2),
        read(4),
        read(6),
        read(8),
        read(10),
        read(12),
        read(14),
    ]);
    let [b0, b1, b2, b3, b4, b5, b6, b7] = eight::<V, NEWTON>([
        read(1),
        read(3),
        read(5),
        read(7),
        read(9),
        read(11),
        read(13),
        read(15),
    ]);
    const C: f64 = 0.9238795325112867;
    const S: f64 = 0.3826834323650898;
    let b = [
        b0,
        b1.rotate(C, -S),
        eighth(b2),
        b3.rotate(S, -C),
        b4.minus_i(),
        b5.rotate(-S, -C),
        eighth(b6).minus_i(),
        b7.rotate(-C, -S),
    ];
    let work_ptr = work.as_mut_ptr();
    let mut dst = [work_ptr; 4];
    for lane in 0..V::WIDTH {
        let row = offsets[2 * (r + lane)];
        debug_assert!(row < stride);
        dst[lane] = unsafe { work_ptr.add(16 * row) };
    }
    for j in [0, 4] {
        unsafe {
            V::transpose(
                &dst,
                j,
                [
                    a[j].add(b[j]),
                    a[j + 1].add(b[j + 1]),
                    a[j + 2].add(b[j + 2]),
                    a[j + 3].add(b[j + 3]),
                ],
            );
            V::transpose(
                &dst,
                j + 8,
                [
                    a[j].sub(b[j]),
                    a[j + 1].sub(b[j + 1]),
                    a[j + 2].sub(b[j + 2]),
                    a[j + 3].sub(b[j + 3]),
                ],
            );
        }
    }
}

#[inline]
#[target_feature(enable = "avx2,fma")]
unsafe fn stage<V: MergeLane, const R: usize, const INVERSE: bool>(
    src: *const Complex<V::S>,
    dst: *mut Complex<V::S>,
    roots: &[Complex<V::S>],
    n: usize,
    h: usize,
) {
    // Each radix-R block spans R*h elements. h is a multiple of WIDTH.
    // Read all branches of a butterfly before the first potentially aliasing store.
    let scale = V::splat(V::S::from_f64(1. / n as f64));
    for base in (0..n).step_by(R * h) {
        for j in (0..h).step_by(V::WIDTH) {
            macro_rules! read {
                ($i:literal) => {
                    unsafe { V::read(src.add(base + $i * h + j)) }
                };
            }
            macro_rules! term {
                ($i:literal) => {
                    leaf::mul(read!($i), unsafe {
                        V::read(roots.as_ptr().add($i * h + j))
                    })
                };
            }
            let write = |i: usize, z: Complex<V>| unsafe {
                let z = if INVERSE {
                    Complex {
                        re: z.im.mul(scale),
                        im: z.re.mul(scale),
                    }
                } else {
                    z
                };
                V::write(z, dst.add(base + i * h + j));
            };
            if R == 8 {
                let z = leaf::classical([
                    read!(0),
                    term!(4),
                    term!(2),
                    term!(6),
                    term!(1),
                    term!(5),
                    term!(3),
                    term!(7),
                ]);
                for (i, v) in z.into_iter().enumerate() {
                    write(i, v);
                }
            } else if R == 4 {
                let z = leaf::fft4(read!(0), term!(2), term!(1), term!(3));
                for (i, v) in z.into_iter().enumerate() {
                    write(i, v);
                }
            } else {
                let (a, b) = (read!(0), term!(1));
                write(0, leaf::add(a, b));
                write(1, leaf::sub(a, b));
            }
        }
    }
}
#[inline(always)]
fn prepare<V: Packed, const NEWTON: bool, const INVERSE: bool>(
    work: &mut [Complex<V::S>],
    offsets: &[usize],
    roots: &[Complex<V::S>],
    src: &[Complex<V::S>],
) -> usize {
    let n = work.len();
    // Finish the first merge while each group of bit-reversed destination
    // rows is still hot. Adjacent lanes read adjacent complex input values.
    let radix = if use_radix8(n, 16) { 8 } else { 4 };
    let tile = 16 * radix;
    if n / tile < V::WIDTH {
        for r in (0..n / 16).step_by(V::WIDTH) {
            leaf_group::<V, NEWTON, INVERSE>(src, work, offsets, r);
        }
        return 16;
    }
    let stride = n / tile;
    for r in (0..stride).step_by(V::WIDTH) {
        for group in 0..radix {
            leaf_group::<V, NEWTON, INVERSE>(src, work, offsets, r + group * stride);
        }
        let ptr = work.as_mut_ptr();
        for lane in 0..V::WIDTH {
            // The reversed indices of r+lane end in log2(radix) zero bits.
            let start = 16 * offsets[2 * (r + lane)];
            debug_assert!(start + tile <= n);
            unsafe {
                let p = ptr.add(start);
                if radix == 8 {
                    stage::<V::Stage, 8, false>(p, p, roots, tile, 16);
                } else {
                    stage::<V::Stage, 4, false>(p, p, roots, tile, 16);
                }
            }
        }
    }
    tile
}
#[inline(always)]
fn rows<V: Packed>(
    core: &mut Core<V::S>,
    rows: &mut [Complex<V::S>],
    inverse: bool,
    source: Option<&[Complex<V::S>]>,
) {
    let n = core.n;
    debug_assert!(
        n.is_power_of_two() && n >= 16 * V::WIDTH && core.roots.len() == n && core.work.len() == n
    );
    for dst in rows.chunks_exact_mut(n) {
        // An immutable source is already disjoint from dst. Build the
        // bit-reversed leaves in dst and complete every merge there.
        // In-place callers need scratch until their input has been consumed.
        let mut h = {
            let (src, work) = match source {
                Some(src) => (src, &mut *dst),
                None => (&*dst, core.work.as_mut_slice()),
            };
            if inverse {
                prepare::<V, false, true>(work, &core.offsets, &core.roots, src)
            } else if core.algorithm == Algorithm::Newton8 {
                prepare::<V, true, false>(work, &core.offsets, &core.roots, src)
            } else {
                prepare::<V, false, false>(work, &core.offsets, &core.roots, src)
            }
        };
        let output = dst.as_mut_ptr();
        let buf = if source.is_some() {
            output
        } else {
            core.work.as_mut_ptr()
        };
        loop {
            let r = if use_radix8(n, h) {
                8
            } else if h <= n / 4 {
                4
            } else {
                2
            };
            let last = h * r == n;
            let out = if last { output } else { buf };
            // Each buffer covers n values. stage loads all branches of a
            // butterfly before storing, so buf and out may coincide.
            unsafe {
                match (r, last && inverse) {
                    (8, false) => stage::<V::Stage, 8, false>(buf, out, &core.roots, n, h),
                    (8, true) => stage::<V::Stage, 8, true>(buf, out, &core.roots, n, h),
                    (4, false) => stage::<V::Stage, 4, false>(buf, out, &core.roots, n, h),
                    (4, true) => stage::<V::Stage, 4, true>(buf, out, &core.roots, n, h),
                    (_, false) => stage::<V::Stage, 2, false>(buf, out, &core.roots, n, h),
                    (_, true) => stage::<V::Stage, 2, true>(buf, out, &core.roots, n, h),
                }
            }
            if last {
                break;
            }
            h *= r;
        }
    }
}

// B = conj(high), t = (low - B) * root. The two outputs reuse t, with a
// conjugated root for the inverse. DC, Nyquist and the midpoint are separate.
#[inline(always)]
fn pairs<V: Packed, const INVERSE: bool>(
    z: &mut [Complex<V::S>],
    roots: &[Complex<V::S>],
    source: Option<&[Complex<V::S>]>,
) {
    let n = z.len();
    debug_assert_eq!(roots.len(), (n - 1) / 2);
    let dst = z.as_mut_ptr();
    let input = source.map_or(dst.cast_const(), |s| s.as_ptr());
    let whole = roots.len() / V::WIDTH * V::WIDTH;
    for j in (0..whole).step_by(V::WIDTH) {
        let lo = j + 1;
        let hi = n - j - V::WIDTH;
        // The lower and upper width-sized blocks are disjoint within the row.
        unsafe {
            let a = V::load(input.add(lo));
            let b = V::load(input.add(hi)).reverse().conjugate();
            let w = V::load(roots.as_ptr().add(j));
            let t = a.sub(b).mul(if INVERSE { w.conjugate() } else { w });
            b.add(t).store(dst.add(lo));
            a.sub(t).conjugate().reverse().store(dst.add(hi));
        }
    }
    for (j, &w) in roots.iter().enumerate().skip(whole) {
        let (lo, hi) = (j + 1, n - 1 - j);
        let (a, b) = unsafe { (*input.add(lo), *input.add(hi)) };
        let (dr, di) = (a.re - b.re, a.im + b.im);
        let wi = if INVERSE { -w.im } else { w.im };
        let (tr, ti) = (dr * w.re - di * wi, di * w.re + dr * wi);
        // Use the same raw reborrow as input when this operation is in-place.
        unsafe {
            dst.add(lo).write(Complex {
                re: b.re + tr,
                im: ti - b.im,
            });
            dst.add(hi).write(Complex {
                re: a.re - tr,
                im: ti - a.im,
            });
        }
    }
}
#[inline(always)]
fn transpose<V: Packed, const ROTATE: bool, const INVERSE: bool>(
    src: &[Complex<V::S>],
    dst: &mut [Complex<V::S>],
    m: super::blocked::Matrix,
    phase: Option<super::blocked::Phases<'_, V::S>>,
) {
    // The planner supplies complete four-row tiles, columns in multiples of
    // PANEL, and disjoint slices. Each packed load/store fits one matrix row.
    // The rotated pass uses W^(q*c) = W^(q*(c/16)*16) * W^(q*(c%16)).
    let (hi, lo) = phase.unwrap_or((&[], &[]));
    debug_assert!((m.rows - 1) * m.src_stride + m.cols <= src.len());
    debug_assert!((m.cols - 1) * m.dst_stride + m.rows <= dst.len());
    let dest = dst.as_mut_ptr();
    for col in (0..m.cols).step_by(16) {
        for row in (0..m.rows).step_by(4) {
            for j in (col..col + 16).step_by(V::WIDTH) {
                let ptrs = std::array::from_fn(|k| {
                    if k < V::WIDTH {
                        unsafe { dest.add((j + k) * m.dst_stride) }
                    } else {
                        dest
                    }
                });
                macro_rules! element {
                    ($r:literal) => {{
                        let off = (row + $r) * m.src_stride + j;
                        let value = unsafe { V::load(src.as_ptr().add(off)) };
                        if ROTATE {
                            let tw = unsafe {
                                V::load(hi.as_ptr().add((row / 16) * m.src_stride + j)).mul(
                                    V::load(lo.as_ptr().add(((row + $r) % 16) * m.src_stride + j)),
                                )
                            };
                            value.mul(if INVERSE { tw.conjugate() } else { tw })
                        } else {
                            value
                        }
                    }};
                }
                let values = [element!(0), element!(1), element!(2), element!(3)];
                unsafe {
                    V::transpose(&ptrs, row, values);
                }
            }
        }
    }
}
macro_rules! entry {
    ($name:ident,$pair:ident,$t:ty,$v:ty) => {
        #[target_feature(enable = "avx2,fma")]
        pub(super) unsafe fn $name(
            core: &mut Core<$t>,
            dst: &mut [Complex<$t>],
            inverse: bool,
            src: Option<&[Complex<$t>]>,
        ) {
            rows::<$v>(core, dst, inverse, src);
        }
        #[target_feature(enable = "avx2,fma")]
        pub(super) unsafe fn $pair(
            z: &mut [Complex<$t>],
            roots: &[Complex<$t>],
            src: Option<&[Complex<$t>]>,
        ) {
            if src.is_some() {
                pairs::<$v, true>(z, roots, src)
            } else {
                pairs::<$v, false>(z, roots, None)
            }
        }
    };
}
entry!(single, pairs32, f32, __m256);
entry!(double, pairs64, f64, __m256d);

#[target_feature(enable = "avx2,fma")]
pub(super) unsafe fn transpose64(
    src: &[Complex<f64>],
    dst: &mut [Complex<f64>],
    m: super::blocked::Matrix,
    w: Option<super::blocked::Phases<'_, f64>>,
    inv: bool,
) {
    if w.is_none() {
        transpose::<__m256d, false, false>(src, dst, m, None)
    } else if inv {
        transpose::<__m256d, true, true>(src, dst, m, w)
    } else {
        transpose::<__m256d, true, false>(src, dst, m, w)
    }
}
