//! Complex subtransforms used by the real planner at arbitrary lengths.
use super::{Algorithm, Complex as C, Cpu, KernelFloat, Plan, Real, Variant};
use std::f64::consts::{PI, TAU};

fn conj<T: Real>(z: C<T>) -> C<T> {
    C {
        re: z.re,
        im: -z.im,
    }
}

fn product<T: Real>(a: C<T>, b: C<T>) -> C<T> {
    C {
        re: a.re * b.re - a.im * b.im,
        im: a.re * b.im + a.im * b.re,
    }
}

fn sum<T: Real>(a: C<T>, b: C<T>) -> C<T> {
    C {
        re: a.re + b.re,
        im: a.im + b.im,
    }
}

fn diff<T: Real>(a: C<T>, b: C<T>) -> C<T> {
    C {
        re: a.re - b.re,
        im: a.im - b.im,
    }
}

fn scale<T: Real>(a: C<T>, w: T) -> C<T> {
    C {
        re: a.re * w,
        im: a.im * w,
    }
}

pub(super) enum LengthPlan<T: KernelFloat> {
    Power(Plan<T>),
    Short(Vec<C<T>>),
    Mixed(Box<Mixed<T>>),
    Convolution(Box<Convolution<T>>),
}

impl<T: KernelFloat> LengthPlan<T> {
    pub(super) fn new(n: usize, alg: Algorithm, cpu: Cpu) -> Result<Self, &'static str> {
        if n <= 7 {
            return Ok(Self::Short(
                (0..n).map(|j| C::cis(-TAU * j as f64 / n as f64)).collect(),
            ));
        }
        if n.is_power_of_two() {
            return Ok(Self::Power(Plan::new(n, alg, Variant::Fused, cpu)?));
        }
        if let Some(radix) = [3, 5].into_iter().find(|&r| n.is_multiple_of(r)) {
            return Ok(Self::Mixed(Box::new(Mixed::new(n, radix, alg, cpu)?)));
        }
        Ok(Self::Convolution(Box::new(Convolution::new(n, alg, cpu)?)))
    }

    pub(super) fn heap_bytes(&self) -> usize {
        match self {
            Self::Power(p) => p.heap_bytes(),
            Self::Short(roots) => size_of_val(roots.as_slice()),
            Self::Mixed(p) => {
                size_of_val(p.as_ref())
                    + p.inner.heap_bytes()
                    + size_of_val(p.work.as_slice())
                    + size_of_val(p.roots.as_slice())
            }
            Self::Convolution(p) => {
                size_of_val(p.as_ref())
                    + p.fft.heap_bytes()
                    + size_of_val(p.work.as_slice())
                    + size_of_val(p.spectrum.as_slice())
                    + match &p.index {
                        ConvolutionIndex::Chirp(w) => size_of_val(w.as_slice()),
                        ConvolutionIndex::Rader(order) => size_of_val(order.as_slice()),
                    }
            }
        }
    }

    pub(super) fn forward_from(&mut self, x: &[C<T>], y: &mut [C<T>]) {
        if let Self::Power(plan) = self {
            plan.forward_from(x, y);
        } else {
            y.copy_from_slice(x);
            self.forward(y);
        }
    }

    pub(super) fn forward(&mut self, x: &mut [C<T>]) {
        match self {
            Self::Power(plan) => plan.transform(x, false),
            Self::Mixed(plan) => plan.forward(x),
            Self::Convolution(plan) => plan.forward(x),
            Self::Short(roots) => {
                match roots.len() {
                    1 => return,
                    2 => {
                        let (a, b) = (x[0], x[1]);
                        x[0] = sum(a, b);
                        x[1] = diff(a, b);
                        return;
                    }
                    3 => return short_odd::<T, 3>(x, roots),
                    5 => return short_odd::<T, 5>(x, roots),
                    7 => return short_odd::<T, 7>(x, roots),
                    _ => {}
                }
                let mut copy = [C::default(); 7];
                copy[..x.len()].copy_from_slice(x);
                for (k, z) in x.iter_mut().enumerate() {
                    *z = copy[..roots.len()]
                        .iter()
                        .enumerate()
                        .fold(C::default(), |s, (j, &v)| {
                            sum(s, product(v, roots[j * k % roots.len()]))
                        });
                }
            }
        }
    }

    pub(super) fn inverse(&mut self, x: &mut [C<T>]) {
        if let Self::Power(p) = self {
            p.transform(x, true);
            return;
        }
        let inv = T::from_f64(1. / x.len() as f64);
        for z in &mut *x {
            *z = conj(*z);
        }
        self.forward(x);
        for z in x {
            *z = scale(conj(*z), inv);
        }
    }
}

// Pair j and P-j once; bins k and P-k share the same even component.
fn short_odd<T: Real, const P: usize>(x: &mut [C<T>], roots: &[C<T>]) {
    let zero = x[0];
    let mut dc = zero;
    let mut even = [C::default(); 3];
    let mut odd = even;
    for j in 1..=P / 2 {
        even[j - 1] = sum(x[j], x[P - j]);
        let d = diff(x[j], x[P - j]);
        odd[j - 1] = C {
            re: -d.im,
            im: d.re,
        };
        dc = sum(dc, even[j - 1]);
    }
    x[0] = dc;
    for k in 1..=P / 2 {
        let mut a = zero;
        let mut b = C::default();
        for j in 1..=P / 2 {
            let w = roots[k * j % P];
            a = sum(a, scale(even[j - 1], w.re));
            b = sum(b, scale(odd[j - 1], w.im));
        }
        x[k] = sum(a, b);
        x[P - k] = diff(a, b);
    }
}

pub(super) struct Mixed<T: KernelFloat> {
    radix: usize,
    inner: LengthPlan<T>,
    work: Vec<C<T>>,
    roots: Vec<C<T>>,
    fifth: [C<T>; 2],
}
impl<T: KernelFloat> Mixed<T> {
    fn new(n: usize, radix: usize, alg: Algorithm, cpu: Cpu) -> Result<Self, &'static str> {
        let m = n / radix;
        let inner = LengthPlan::new(m, alg, cpu)?;
        let mut roots = Vec::with_capacity(n - m);
        for r in 1..radix {
            roots.extend((0..m).map(|k| C::cis(-TAU * (r * k) as f64 / n as f64)));
        }
        Ok(Self {
            radix,
            inner,
            work: vec![C::default(); n],
            roots,
            fifth: [C::cis(-TAU / 5.), C::cis(-2. * TAU / 5.)],
        })
    }

    fn forward(&mut self, x: &mut [C<T>]) {
        let m = x.len() / self.radix;
        for (r, row) in self.work.chunks_exact_mut(m).enumerate() {
            for (z, src) in row.iter_mut().zip(x.chunks_exact(self.radix)) {
                *z = src[r];
            }
            self.inner.forward(row);
        }
        let minus_i = |z: C<T>| C {
            re: z.im,
            im: -z.re,
        };
        for k in 0..m {
            let a = self.work[k];
            let term = |r: usize| product(self.work[r * m + k], self.roots[(r - 1) * m + k]);
            if self.radix == 3 {
                let (b, c) = (term(1), term(2));
                let pair = sum(b, c);
                let base = sum(a, scale(pair, T::from_f64(-0.5)));
                let turn = scale(minus_i(diff(b, c)), T::from_f64(0.866_025_403_784_438_6));
                x[k] = sum(a, pair);
                x[k + m] = sum(base, turn);
                x[k + 2 * m] = diff(base, turn);
            } else {
                let (b, c, d, e) = (term(1), term(2), term(3), term(4));
                let (p, q) = (sum(b, e), sum(c, d));
                let (u, v) = (minus_i(diff(b, e)), minus_i(diff(c, d)));
                let [w1, w2] = self.fifth;
                let h1 = sum(a, sum(scale(p, w1.re), scale(q, w2.re)));
                let h2 = sum(a, sum(scale(p, w2.re), scale(q, w1.re)));
                let t1 = sum(scale(u, -w1.im), scale(v, -w2.im));
                let t2 = diff(scale(u, -w2.im), scale(v, -w1.im));
                x[k] = sum(a, sum(p, q));
                x[k + m] = sum(h1, t1);
                x[k + 2 * m] = sum(h2, t2);
                x[k + 3 * m] = diff(h2, t2);
                x[k + 4 * m] = diff(h1, t1);
            }
        }
    }
}

enum ConvolutionIndex<T> {
    Chirp(Vec<C<T>>),
    Rader(Vec<usize>),
}

pub(super) struct Convolution<T: KernelFloat> {
    fft: Plan<T>,
    index: ConvolutionIndex<T>,
    spectrum: Vec<C<T>>,
    work: Vec<C<T>>,
}

impl<T: KernelFloat> Convolution<T> {
    fn new(n: usize, alg: Algorithm, cpu: Cpu) -> Result<Self, &'static str> {
        // For these Fermat primes, 3 generates all nonzero indices. Rader
        // takes a length-(n-1) cyclic convolution, which is already dyadic.
        let (index, mut spectrum) = if matches!(n, 17 | 257 | 65537) {
            let order: Vec<_> = std::iter::successors(Some(1), |&p| Some((3 * p) % n))
                .take(n - 1)
                .collect();
            let kernel = std::iter::once(&order[0])
                .chain(order[1..].iter().rev())
                .map(|&k| C::cis(-TAU * k as f64 / n as f64))
                .collect();
            (ConvolutionIndex::Rader(order), kernel)
        } else {
            // Bluestein: exp(-2πijk/n) = c[j] c[k] conj(c[j-k]).
            let len = n
                .checked_mul(2)
                .and_then(|x| (x - 1).checked_next_power_of_two())
                .ok_or("Bluestein length overflows")?;
            std::alloc::Layout::array::<C<T>>(len).map_err(|_| "Bluestein workspace overflows")?;
            let chirp: Vec<_> = (0..n)
                .map(|j| {
                    let phase = (j as u128 * j as u128) % (2 * n as u128);
                    C::cis(-PI * phase as f64 / n as f64)
                })
                .collect();
            let mut kernel = vec![C::default(); len];
            kernel[0] = chirp[0];
            for (i, &w) in chirp.iter().enumerate().skip(1) {
                kernel[i] = conj(w);
                kernel[len - i] = conj(w);
            }
            (ConvolutionIndex::Chirp(chirp), kernel)
        };
        let len = spectrum.len();
        let mut fft = Plan::new(len, alg, Variant::Fused, cpu)?;
        fft.transform(&mut spectrum, false);
        Ok(Self {
            fft,
            index,
            spectrum,
            work: vec![C::default(); len],
        })
    }

    fn forward(&mut self, x: &mut [C<T>]) {
        match &self.index {
            ConvolutionIndex::Chirp(w) => {
                let (active, pad) = self.work.split_at_mut(x.len());
                for ((v, &z), &c) in active.iter_mut().zip(&*x).zip(w) {
                    *v = product(z, c);
                }
                pad.fill(C::default());
            }
            ConvolutionIndex::Rader(order) => {
                for (v, &i) in self.work.iter_mut().zip(order) {
                    *v = x[i];
                }
            }
        }
        self.fft.transform(&mut self.work, false);
        let dc = self.work[0];
        for (z, &w) in self.work.iter_mut().zip(&self.spectrum) {
            *z = product(*z, w);
        }
        self.fft.transform(&mut self.work, true);
        match &self.index {
            ConvolutionIndex::Chirp(w) => {
                for ((v, &z), &c) in x.iter_mut().zip(&self.work).zip(w) {
                    *v = product(z, c);
                }
            }
            ConvolutionIndex::Rader(order) => {
                let zero = x[0];
                x[0] = sum(zero, dc);
                for (&i, &value) in std::iter::once(&order[0])
                    .chain(order[1..].iter().rev())
                    .zip(&self.work)
                {
                    x[i] = sum(zero, value);
                }
            }
        }
    }
}
