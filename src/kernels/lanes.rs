//! Only the selected entry point may instantiate a hardware lane type.
use super::Real;
pub(super) trait Lane: Copy {
    type S: Real;
    const WIDTH: usize;
    fn splat(x: Self::S) -> Self;
    fn gather(f: impl FnMut(usize) -> Self::S) -> Self;
    fn scatter(self, f: impl FnMut(usize, Self::S));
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
     $add:ident,$sub:ident,$mul:ident,$plus:expr,$minus:expr) => {
        #[derive(Clone, Copy)]
        pub(in crate::kernels) struct $name($raw);
        impl Lane for $name {
            type S = $t;
            const WIDTH: usize = $n;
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
        vfmsq_f32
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
        vfmsq_f64
    );
}
#[cfg(target_arch = "x86_64")]
pub(super) mod arch {
    use super::Lane;
    use std::arch::x86_64::*;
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
        |s, a, b| _mm256_fnmadd_ps(a, b, s)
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
        |s, a, b| _mm256_fnmadd_pd(a, b, s)
    );
}
