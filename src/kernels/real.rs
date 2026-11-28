use super::{Algorithm, Complex as C, Cpu, KernelFloat, Plan, Variant};
use std::f64::consts::TAU;

/// N real samples per channel, with N/2+1 unscaled, natural-order bins.
/// Multiple channels can share SIMD lanes. Inputs and outputs are channel-major.
pub struct RealPlan<T: KernelFloat> {
    m: usize,
    channels: usize,
    fft: Plan<T>,
    data: Vec<C<T>>,
    roots: Vec<C<T>>,
    scratch: Vec<T>,
}
impl<T: KernelFloat> RealPlan<T> {
    pub fn new(n: usize, channels: usize, alg: Algorithm, cpu: Cpu) -> Result<Self, &'static str> {
        if n < 16 || !n.is_power_of_two() || channels == 0 {
            return Err("real FFT requires N >= 16 and a positive channel count");
        }
        let m = n / 2;
        let fft = Plan::new(m, alg, Variant::Fused, cpu)?;
        let len = m
            .checked_mul(channels)
            .ok_or("channel dimensions overflow")?;
        let scratch = if channels > 1 {
            vec![T::default(); fft.column_scratch_len()]
        } else {
            Vec::new()
        };
        Ok(Self {
            m,
            channels,
            fft,
            data: vec![C::default(); len],
            roots: (0..m).map(|j| C::cis(-TAU * j as f64 / n as f64)).collect(),
            scratch,
        })
    }
    pub fn heap_bytes(&self) -> usize {
        self.fft.heap_bytes()
            + size_of_val(self.data.as_slice())
            + size_of_val(self.roots.as_slice())
            + size_of_val(self.scratch.as_slice())
    }
    fn transform(&mut self, inverse: bool) {
        if self.channels == 1 {
            self.fft.transform(&mut self.data, inverse);
        } else {
            self.fft
                .transform_columns(&mut self.data, self.channels, &mut self.scratch, inverse);
        }
    }
    pub fn forward(&mut self, time: &[T], freq: &mut [C<T>]) {
        let (m, c) = (self.m, self.channels);
        assert_eq!(time.len(), 2 * m * c);
        assert_eq!(freq.len(), (m + 1) * c);
        for (ch, x) in time.chunks_exact(2 * m).enumerate() {
            for (j, p) in x.as_chunks::<2>().0.iter().enumerate() {
                self.data[j * c + ch] = C { re: p[0], im: p[1] };
            }
        }
        self.transform(false);
        let half = T::from_f64(0.5);
        for (ch, y) in freq.chunks_exact_mut(m + 1).enumerate() {
            let z = self.data[ch];
            y[0] = C {
                re: z.re + z.im,
                im: T::default(),
            };
            y[m] = C {
                re: z.re - z.im,
                im: T::default(),
            };
            for (k, d) in y.iter_mut().enumerate().take(m).skip(1) {
                let a = self.data[k * c + ch];
                let b = self.data[(m - k) * c + ch];
                let w = self.roots[k];
                let or = (a.im + b.im) * half;
                let oi = (b.re - a.re) * half;
                *d = C {
                    re: (a.re + b.re) * half + w.re * or - w.im * oi,
                    im: (a.im - b.im) * half + w.re * oi + w.im * or,
                };
            }
        }
    }
    pub fn inverse(&mut self, freq: &[C<T>], time: &mut [T]) {
        let (m, c) = (self.m, self.channels);
        assert_eq!(time.len(), 2 * m * c);
        assert_eq!(freq.len(), (m + 1) * c);
        let h = T::from_f64(0.5);
        for (ch, y) in freq.chunks_exact(m + 1).enumerate() {
            self.data[ch] = C {
                re: (y[0].re + y[m].re) * h,
                im: (y[0].re - y[m].re) * h,
            };
            for k in 1..m {
                let (a, b, w) = (y[k], y[m - k], self.roots[k]);
                let dr = (a.re - b.re) * h;
                let di = (a.im + b.im) * h;
                let or = dr * w.re + di * w.im;
                let oi = di * w.re - dr * w.im;
                self.data[k * c + ch] = C {
                    re: (a.re + b.re) * h - oi,
                    im: (a.im - b.im) * h + or,
                };
            }
        }
        self.transform(true);
        for (ch, x) in time.chunks_exact_mut(2 * m).enumerate() {
            for (j, p) in x.as_chunks_mut::<2>().0.iter_mut().enumerate() {
                let z = self.data[j * c + ch];
                *p = [z.re, z.im];
            }
        }
    }
}
