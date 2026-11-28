//! Shared radix-2 and Newton-8 transform in the requested arithmetic precision.
use super::newton::Newton;
use std::f64::consts::TAU;
use std::ops::{Add, AddAssign, Div, DivAssign, Mul, Neg, Sub};

pub(super) trait Real:
    Copy
    + Default
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
    + AddAssign
    + DivAssign
{
    fn from_f64(v: f64) -> Self;
    fn hypot(self, other: Self) -> Self;
}
impl Real for f32 {
    fn from_f64(v: f64) -> Self {
        v as f32
    }
    fn hypot(self, other: Self) -> Self {
        self.hypot(other)
    }
}
impl Real for f64 {
    fn from_f64(v: f64) -> Self {
        v
    }
    fn hypot(self, other: Self) -> Self {
        self.hypot(other)
    }
}

#[derive(Clone, Copy, Default)]
pub(super) struct Complex<T: Real = f64> {
    pub(super) re: T,
    pub(super) im: T,
}

impl<T: Real> Complex<T> {
    pub(super) fn cis(angle: f64) -> Self {
        let (im, re) = angle.sin_cos();
        Self {
            re: T::from_f64(re),
            im: T::from_f64(im),
        }
    }

    pub(super) fn magnitude(self) -> T {
        self.re.hypot(self.im)
    }
}

pub(super) struct Fft<T: Real = f64> {
    pub(super) roots: Vec<Complex<T>>,
}

impl<T: Real> Fft<T> {
    pub(super) fn new(len: usize) -> Self {
        assert!(len.is_power_of_two() && len >= 2);
        let roots = (0..len / 2)
            .map(|k| Complex::cis(-TAU * k as f64 / len as f64))
            .collect();
        Self { roots }
    }

    pub(super) fn apply(&self, x: &mut [Complex<T>], inverse: bool) {
        self.transform(x, inverse, None);
    }

    pub(super) fn transform(
        &self,
        x: &mut [Complex<T>],
        inverse: bool,
        leaf: Option<&Newton<8, T>>,
    ) {
        let n = x.len();
        assert_eq!(n, self.roots.len() * 2);
        let bits = n.ilog2();
        for i in 0..n {
            let j = i.reverse_bits() >> (usize::BITS - bits);
            if i < j {
                x.swap(i, j);
            }
        }
        let mut len = 2;
        if let Some(leaf) = leaf {
            assert!(!inverse && n >= 8);
            for group in x.as_chunks_mut::<8>().0 {
                group.swap(1, 4);
                group.swap(3, 6);
                leaf.apply(group);
            }
            len = 16;
        }
        while len <= n {
            for block in x.chunks_exact_mut(len) {
                let (lo, hi) = block.split_at_mut(len / 2);
                for (k, (a, b)) in lo.iter_mut().zip(hi).enumerate() {
                    let mut w = self.roots[k * (n / len)];
                    if inverse {
                        w.im = -w.im;
                    }
                    let re = b.re * w.re - b.im * w.im;
                    let im = b.re * w.im + b.im * w.re;
                    *b = Complex {
                        re: a.re - re,
                        im: a.im - im,
                    };
                    *a = Complex {
                        re: a.re + re,
                        im: a.im + im,
                    };
                }
            }
            len *= 2;
        }
        if inverse {
            for value in x {
                value.re /= T::from_f64(n as f64);
                value.im /= T::from_f64(n as f64);
            }
        }
    }
}
