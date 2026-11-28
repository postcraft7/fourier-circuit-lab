//! Geometric Newton evaluation via two direct triangular Toeplitz products.
//! Formula: OpenAI math §6 and NextFFTlab v0.2.0, complex_geometric.py (MIT).
use super::reference_fft::{Complex, Real};
use std::f64::consts::TAU;

fn mul<T: Real>(a: Complex<T>, b: Complex<T>) -> Complex<T> {
    Complex {
        re: a.re * b.re - a.im * b.im,
        im: a.re * b.im + a.im * b.re,
    }
}

fn accumulate<T: Real>(sum: &mut Complex<T>, value: Complex<T>) {
    sum.re += value.re;
    sum.im += value.im;
}

fn reciprocal<T: Real>(a: Complex<T>) -> Complex<T> {
    let norm = a.re * a.re + a.im * a.im;
    Complex {
        re: a.re / norm,
        im: -a.im / norm,
    }
}

pub struct Newton<const N: usize, T: Real = f64> {
    h: [Complex<T>; N],
    kernel: [Complex<T>; N],
    diagonal: [Complex<T>; N],
}

impl<const N: usize, T: Real> Default for Newton<N, T> {
    fn default() -> Self {
        Self::new()
    }
}
impl<const N: usize, T: Real> Newton<N, T> {
    pub fn new() -> Self {
        let one = Complex {
            re: T::from_f64(1.0),
            im: T::default(),
        };
        let mut h = [one; N];
        let mut diagonal = [one; N];
        let mut c = one;
        for i in 1..N {
            let prev = Complex::<T>::cis(-TAU * (i - 1) as f64 / N as f64);
            let node = Complex::<T>::cis(-TAU * i as f64 / N as f64);
            c = mul(
                c,
                Complex {
                    re: -prev.re,
                    im: -prev.im,
                },
            );
            h[i] = mul(
                h[i - 1],
                Complex {
                    re: T::from_f64(1.0) - node.re,
                    im: -node.im,
                },
            );
            diagonal[i] = mul(c, reciprocal(h[i]));
        }
        Self {
            h,
            kernel: h.map(reciprocal),
            diagonal,
        }
    }

    #[inline]
    pub fn scale(&self, row: &[Complex<T>; N]) -> [Complex<T>; N] {
        std::array::from_fn(|i| mul(row[i], self.h[i]))
    }
    #[inline]
    pub fn upper(&self, scaled: &[Complex<T>; N]) -> [Complex<T>; N] {
        let mut upper = [Complex::default(); N];
        for (i, cell) in upper.iter_mut().enumerate() {
            for (&value, &coefficient) in scaled[i..].iter().zip(&self.kernel) {
                accumulate(cell, mul(value, coefficient));
            }
            *cell = mul(*cell, self.diagonal[i]);
        }
        upper
    }
    #[inline]
    pub fn apply(&self, row: &mut [Complex<T>; N]) {
        self.finish(&self.upper(&self.scale(row)), row)
    }
    #[inline]
    pub fn finish(&self, upper: &[Complex<T>; N], row: &mut [Complex<T>; N]) {
        for (i, output) in row.iter_mut().enumerate() {
            let mut sum = Complex::default();
            for (&value, &coefficient) in upper[..=i].iter().rev().zip(&self.kernel) {
                accumulate(&mut sum, mul(value, coefficient));
            }
            *output = mul(sum, self.h[i]);
        }
    }
}
