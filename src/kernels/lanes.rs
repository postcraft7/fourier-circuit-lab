//! Only the selected entry point may instantiate a hardware lane type.
use super::{Complex, Real};
pub(super) trait Lane: Copy {
    type S: Real;
    const WIDTH: usize;
    fn splat(x: Self::S) -> Self;
    fn gather(f: impl FnMut(usize) -> Self::S) -> Self;
    fn scatter(self, f: impl FnMut(usize, Self::S));
    #[inline(always)]
    fn load_complex(x: &[Complex<Self::S>]) -> Complex<Self> {
        Complex {
            re: Self::gather(|i| x[i].re),
            im: Self::gather(|i| x[i].im),
        }
    }
    #[inline(always)]
    fn store_complex(x: &mut [Complex<Self::S>], z: Complex<Self>) {
        z.re.scatter(|i, v| x[i].re = v);
        z.im.scatter(|i, v| x[i].im = v);
    }
    #[inline(always)]
    fn reversed(self) -> Self {
        let mut a = [Self::S::default(); 8];
        self.scatter(|i, v| a[i] = v);
        Self::gather(|i| a[Self::WIDTH - 1 - i])
    }
    fn add(self, x: Self) -> Self;
    fn sub(self, x: Self) -> Self;
    fn mul(self, x: Self) -> Self;
    /// self + a*b and self - a*b.
    fn plus(self, a: Self, b: Self) -> Self;
    fn minus(self, a: Self, b: Self) -> Self;
}
#[derive(Clone, Copy)]
pub(super) struct Scalar<T>(pub T);
impl<T: Real> Lane for Scalar<T> {
    type S = T;
    const WIDTH: usize = 1;
    #[inline(always)]
    fn splat(x: T) -> Self {
        Self(x)
    }
    #[inline(always)]
    fn gather(mut f: impl FnMut(usize) -> T) -> Self {
        Self(f(0))
    }
    #[inline(always)]
    fn scatter(self, mut f: impl FnMut(usize, T)) {
        f(0, self.0)
    }
    #[inline(always)]
    fn add(self, b: Self) -> Self {
        Self(self.0 + b.0)
    }
    #[inline(always)]
    fn sub(self, b: Self) -> Self {
        Self(self.0 - b.0)
    }
    #[inline(always)]
    fn mul(self, b: Self) -> Self {
        Self(self.0 * b.0)
    }
    #[inline(always)]
    fn plus(self, a: Self, b: Self) -> Self {
        Self(self.0 + a.0 * b.0)
    }
    #[inline(always)]
    fn minus(self, a: Self, b: Self) -> Self {
        Self(self.0 - a.0 * b.0)
    }
}

#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
macro_rules! vector {
    ($name:ident,$raw:ty,$t:ty,$n:literal,$dup:ident,$load:ident,$store:ident,
     $add:ident,$sub:ident,$mul:ident,$plus:expr,$minus:expr $(,$load2:ident,$store2:ident,$pair:ident)?) => {
        #[derive(Clone, Copy)]
        pub(in crate::kernels) struct $name($raw);
        impl Lane for $name {
            type S = $t;
            const WIDTH: usize = $n;
            $(
            #[inline(always)]
            fn load_complex(x: &[super::Complex<$t>]) -> super::Complex<Self> {
                assert!(x.len() >= $n);
                // repr(C) interleaved pairs, at least two full vector registers.
                let v = unsafe { $load2(x.as_ptr().cast()) };
                super::Complex { re: Self(v.0), im: Self(v.1) }
            }
            #[inline(always)]
            fn store_complex(x: &mut [super::Complex<$t>], v: super::Complex<Self>) {
                assert!(x.len() >= $n);
                unsafe { $store2(x.as_mut_ptr().cast(), $pair(v.re.0, v.im.0)) };
            }
            )?
            #[inline(always)]
            fn splat(x: $t) -> Self {
                Self(unsafe { $dup(x) })
            }
            #[inline(always)]
            fn gather(f: impl FnMut(usize) -> $t) -> Self {
                let a: [$t; $n] = std::array::from_fn(f);
                Self(unsafe { $load(a.as_ptr()) })
            }
            #[inline(always)]
            fn scatter(self, mut f: impl FnMut(usize, $t)) {
                let mut a = [0.0; $n];
                unsafe { $store(a.as_mut_ptr(), self.0) };
                for (i, x) in a.into_iter().enumerate() {
                    f(i, x);
                }
            }
            #[inline(always)]
            fn add(self, b: Self) -> Self {
                Self(unsafe { $add(self.0, b.0) })
            }
            #[inline(always)]
            fn sub(self, b: Self) -> Self {
                Self(unsafe { $sub(self.0, b.0) })
            }
            #[inline(always)]
            fn mul(self, b: Self) -> Self {
                Self(unsafe { $mul(self.0, b.0) })
            }
            #[inline(always)]
            fn plus(self, a: Self, b: Self) -> Self {
                Self(unsafe { ($plus)(self.0, a.0, b.0) })
            }
            #[inline(always)]
            fn minus(self, a: Self, b: Self) -> Self {
                Self(unsafe { ($minus)(self.0, a.0, b.0) })
            }
        }
    };
}
#[cfg(target_arch = "aarch64")]
pub(super) mod arch {
    use super::Lane;
    use std::arch::aarch64::*;
    vector!(
        F32,
        float32x4_t,
        f32,
        4,
        vdupq_n_f32,
        vld1q_f32,
        vst1q_f32,
        vaddq_f32,
        vsubq_f32,
        vmulq_f32,
        vfmaq_f32,
        vfmsq_f32,
        vld2q_f32,
        vst2q_f32,
        float32x4x2_t
    );
    vector!(
        F64,
        float64x2_t,
        f64,
        2,
        vdupq_n_f64,
        vld1q_f64,
        vst1q_f64,
        vaddq_f64,
        vsubq_f64,
        vmulq_f64,
        vfmaq_f64,
        vfmsq_f64,
        vld2q_f64,
        vst2q_f64,
        float64x2x2_t
    );
}
#[cfg(target_arch = "x86_64")]
pub(super) mod arch {
    use super::Lane;
    use std::arch::x86_64::*;
    struct Pair<V>(V, V);

    // Group the 128-bit halves so each lane-local shuffle sees consecutive
    // complex samples. Two unaligned vector loads cover the whole input.
    #[inline]
    #[target_feature(enable = "avx2")]
    unsafe fn load_pairs32(p: *const f32) -> Pair<__m256> {
        let (a, b) = unsafe { (_mm256_loadu_ps(p), _mm256_loadu_ps(p.add(8))) };
        let lo = _mm256_permute2f128_ps::<0x20>(a, b);
        let hi = _mm256_permute2f128_ps::<0x31>(a, b);
        Pair(
            _mm256_shuffle_ps::<0x88>(lo, hi),
            _mm256_shuffle_ps::<0xdd>(lo, hi),
        )
    }
    #[inline]
    #[target_feature(enable = "avx2")]
    unsafe fn store_pairs32(p: *mut f32, Pair(re, im): Pair<__m256>) {
        let lo = _mm256_unpacklo_ps(re, im);
        let hi = _mm256_unpackhi_ps(re, im);
        unsafe {
            _mm256_storeu_ps(p, _mm256_permute2f128_ps::<0x20>(lo, hi));
            _mm256_storeu_ps(p.add(8), _mm256_permute2f128_ps::<0x31>(lo, hi));
        }
    }
    #[inline]
    #[target_feature(enable = "avx2")]
    unsafe fn load_pairs64(p: *const f64) -> Pair<__m256d> {
        let (a, b) = unsafe { (_mm256_loadu_pd(p), _mm256_loadu_pd(p.add(4))) };
        let lo = _mm256_permute2f128_pd::<0x20>(a, b);
        let hi = _mm256_permute2f128_pd::<0x31>(a, b);
        Pair(_mm256_unpacklo_pd(lo, hi), _mm256_unpackhi_pd(lo, hi))
    }
    #[inline]
    #[target_feature(enable = "avx2")]
    unsafe fn store_pairs64(p: *mut f64, Pair(re, im): Pair<__m256d>) {
        let lo = _mm256_unpacklo_pd(re, im);
        let hi = _mm256_unpackhi_pd(re, im);
        unsafe {
            _mm256_storeu_pd(p, _mm256_permute2f128_pd::<0x20>(lo, hi));
            _mm256_storeu_pd(p.add(4), _mm256_permute2f128_pd::<0x31>(lo, hi));
        }
    }

    #[cfg(windows)]
    pub(in crate::kernels) use windows::{F32x4, MergeLane};
    #[cfg(windows)]
    mod windows {
        use super::*;
        use crate::kernels::Complex;
        // Every operand of a merge uses the same lane permutation. Unpacking
        // inside each 128-bit half is sufficient, including for twiddles.
        pub(in crate::kernels) trait MergeLane: Lane {
            unsafe fn read(p: *const Complex<Self::S>) -> Complex<Self>;
            unsafe fn write(z: Complex<Self>, p: *mut Complex<Self::S>);
        }
        macro_rules! merge_lane {
            ($lane:ident,$t:ty,$w:literal,$load:ident,$store:ident,$lo:expr,$hi:expr,$packlo:ident,$packhi:ident) => {
                impl MergeLane for $lane {
                    #[inline(always)]
                    unsafe fn read(p: *const Complex<$t>) -> Complex<Self> {
                        unsafe {
                            let p = p.cast::<$t>();
                            let (a, b) = ($load(p), $load(p.add($w)));
                            Complex {
                                re: Self(($lo)(a, b)),
                                im: Self(($hi)(a, b)),
                            }
                        }
                    }
                    #[inline(always)]
                    unsafe fn write(z: Complex<Self>, p: *mut Complex<$t>) {
                        unsafe {
                            let p = p.cast::<$t>();
                            $store(p, $packlo(z.re.0, z.im.0));
                            $store(p.add($w), $packhi(z.re.0, z.im.0));
                        }
                    }
                }
            };
        }
        merge_lane!(
            F64,
            f64,
            4,
            _mm256_loadu_pd,
            _mm256_storeu_pd,
            _mm256_unpacklo_pd,
            _mm256_unpackhi_pd,
            _mm256_unpacklo_pd,
            _mm256_unpackhi_pd
        );
        merge_lane!(
            F32,
            f32,
            8,
            _mm256_loadu_ps,
            _mm256_storeu_ps,
            _mm256_shuffle_ps::<0x88>,
            _mm256_shuffle_ps::<0xdd>,
            _mm256_unpacklo_ps,
            _mm256_unpackhi_ps
        );

        // Four real residues per folded row, including single-precision rows.
        vector!(
            F32x4,
            __m128,
            f32,
            4,
            _mm_set1_ps,
            _mm_loadu_ps,
            _mm_storeu_ps,
            _mm_add_ps,
            _mm_sub_ps,
            _mm_mul_ps,
            |s, a, b| _mm_fmadd_ps(a, b, s),
            |s, a, b| _mm_fnmadd_ps(a, b, s)
        );
    }
    vector!(
        F32,
        __m256,
        f32,
        8,
        _mm256_set1_ps,
        _mm256_loadu_ps,
        _mm256_storeu_ps,
        _mm256_add_ps,
        _mm256_sub_ps,
        _mm256_mul_ps,
        |s, a, b| _mm256_fmadd_ps(a, b, s),
        |s, a, b| _mm256_fnmadd_ps(a, b, s),
        load_pairs32,
        store_pairs32,
        Pair
    );
    vector!(
        F64,
        __m256d,
        f64,
        4,
        _mm256_set1_pd,
        _mm256_loadu_pd,
        _mm256_storeu_pd,
        _mm256_add_pd,
        _mm256_sub_pd,
        _mm256_mul_pd,
        |s, a, b| _mm256_fmadd_pd(a, b, s),
        |s, a, b| _mm256_fnmadd_pd(a, b, s),
        load_pairs64,
        store_pairs64,
        Pair
    );
}
