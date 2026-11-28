//! Short real DFTs. A row of N scalars holds Re X[k] at k and Im X[k] at N-k.
//! Even/odd Hermitian subtransforms share a single complex rotation per bin pair.
use super::{
    Complex as C, Real,
    lanes::{Lane, Scalar},
};
use std::f64::consts::FRAC_1_SQRT_2;

// sin(pi*j/16), shared by all short dyadic codelets.
const SINE: [f64; 9] = [
    0.0,
    0.19509032201612825,
    0.3826834323650898,
    0.5555702330196022,
    FRAC_1_SQRT_2,
    0.8314696123025452,
    0.9238795325112867,
    0.9807852804032304,
    1.0,
];

#[inline(always)]
fn pair<V: Lane>(x: [V; 2]) -> [V; 2] {
    [x[0].add(x[1]), x[0].sub(x[1])]
}

macro_rules! real_radix2 {
    ($forward:ident, $inverse:ident, $half_forward:ident, $half_inverse:ident, $n:literal) => {
        #[inline(always)]
        pub(super) fn $forward<V: Lane>(x: [V; $n]) -> [V; $n] {
            const H: usize = $n / 2;
            let even = $half_forward(std::array::from_fn(|i| x[2 * i]));
            let odd = $half_forward(std::array::from_fn(|i| x[2 * i + 1]));
            let zero = V::splat(V::S::default());
            let mut y = [zero; $n];
            y[0] = even[0].add(odd[0]);
            y[H] = even[0].sub(odd[0]);
            y[H / 2] = even[H / 2];
            y[$n - H / 2] = zero.sub(odd[H / 2]);
            for k in 1..H / 2 {
                let s = V::splat(V::S::from_f64(SINE[k * (32 / $n)]));
                let c = V::splat(V::S::from_f64(SINE[8 - k * (32 / $n)]));
                let re = odd[k].mul(c).plus(odd[H - k], s);
                let im = odd[H - k].mul(c).minus(odd[k], s);
                y[k] = even[k].add(re);
                y[$n - k] = even[H - k].add(im);
                y[H - k] = even[k].sub(re);
                y[H + k] = im.sub(even[H - k]);
            }
            y
        }
        #[inline(always)]
        pub(super) fn $inverse<V: Lane>(y: [V; $n]) -> [V; $n] {
            const H: usize = $n / 2;
            let zero = V::splat(V::S::default());
            let mut even = [zero; H];
            let mut odd = even;
            even[0] = y[0].add(y[H]);
            odd[0] = y[0].sub(y[H]);
            even[H / 2] = y[H / 2].add(y[H / 2]);
            odd[H / 2] = zero.sub(y[$n - H / 2].add(y[$n - H / 2]));
            for k in 1..H / 2 {
                let s = V::splat(V::S::from_f64(SINE[k * (32 / $n)]));
                let c = V::splat(V::S::from_f64(SINE[8 - k * (32 / $n)]));
                even[k] = y[k].add(y[H - k]);
                even[H - k] = y[$n - k].sub(y[H + k]);
                let re = y[k].sub(y[H - k]);
                let im = y[$n - k].add(y[H + k]);
                odd[k] = re.mul(c).minus(im, s);
                odd[H - k] = im.mul(c).plus(re, s);
            }
            let a = $half_inverse(even);
            let b = $half_inverse(odd);
            std::array::from_fn(|j| if j % 2 == 0 { a[j / 2] } else { b[j / 2] })
        }
    };
}
#[inline(always)]
fn f4<V: Lane>([a, b, c, d]: [V; 4]) -> [V; 4] {
    let e = a.add(c);
    let o = b.add(d);
    [e.add(o), a.sub(c), e.sub(o), d.sub(b)]
}
#[inline(always)]
fn i4<V: Lane>([dc, re, ny, im]: [V; 4]) -> [V; 4] {
    let e = dc.add(ny);
    let o = dc.sub(ny);
    let r = re.add(re);
    let i = im.add(im);
    [e.add(r), o.sub(i), e.sub(r), o.add(i)]
}
real_radix2!(f8, i8, f4, i4, 8);
real_radix2!(f16, i16, f8, i8, 16);
real_radix2!(f32, i32, f16, i16, 32);

#[inline(always)]
fn forward_group<V: Lane, const N: usize>(
    x: &[V::S],
    y: &mut [C<V::S>],
    dft: impl Fn([V; N]) -> [V; N],
) {
    let h = N / 2;
    let z = dft(std::array::from_fn(|i| V::gather(|r| x[r * N + i])));
    let zero = V::S::default();
    for k in 0..=h {
        z[k].scatter(|r, v| y[r * (h + 1) + k] = C { re: v, im: zero });
        if k != 0 && k != h {
            z[N - k].scatter(|r, v| y[r * (h + 1) + k].im = v);
        }
    }
}

#[inline(always)]
fn inverse_group<V: Lane, const N: usize>(
    y: &[C<V::S>],
    x: &mut [V::S],
    dft: impl Fn([V; N]) -> [V; N],
) {
    let h = N / 2;
    let z = dft(std::array::from_fn(|k| {
        V::gather(|r| {
            let row = &y[r * (h + 1)..];
            if k <= h { row[k].re } else { row[N - k].im }
        })
    }));
    let norm = V::splat(V::S::from_f64(1.0 / N as f64));
    for (i, v) in z.into_iter().enumerate() {
        v.mul(norm).scatter(|r, s| x[r * N + i] = s);
    }
}

macro_rules! run_rows {
    ($n:expr, $a:expr, $b:expr, $in_width:expr, $out_width:expr, $group:ident, $($len:literal => $kernel:ident),+) => {
        match $n { $(
            $len => {
                let mut src = $a.chunks_exact($in_width * V::WIDTH);
                let mut dst = $b.chunks_exact_mut($out_width * V::WIDTH);
                for (a,b) in (&mut src).zip(&mut dst) {
                    $group::<V,$len>(a,b,$kernel);
                }
                for (a,b) in src.remainder().chunks_exact($in_width).zip(dst.into_remainder().chunks_exact_mut($out_width)) {
                    $group::<Scalar<V::S>,$len>(a,b,$kernel);
                }
            }
        )+ _ => unreachable!() }
    }
}

#[inline(always)]
pub(super) fn forward<V: Lane>(n: usize, x: &[V::S], y: &mut [C<V::S>]) {
    run_rows!(n, x, y, n, n/2+1, forward_group, 2=>pair,4=>f4,8=>f8,16=>f16,32=>f32);
}
#[inline(always)]
pub(super) fn inverse<V: Lane>(n: usize, y: &[C<V::S>], x: &mut [V::S]) {
    run_rows!(n, y, x, n/2+1, n, inverse_group, 2=>pair,4=>i4,8=>i8,16=>i16,32=>i32);
}
