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
    Chirp(Box<Chirp<T>>),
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
        Ok(Self::Chirp(Box::new(Chirp::new(n, alg, cpu)?)))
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
            Self::Chirp(p) => {
                size_of_val(p.as_ref())
                    + p.fft.heap_bytes()
                    + size_of_val(p.work.as_slice())
                    + size_of_val(p.spectrum.as_slice())
                    + size_of_val(p.chirp.as_slice())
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
            Self::Chirp(plan) => plan.forward(x),
            Self::Short(roots) => {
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

// exp(-2πijk/n) = c[j] c[k] conj(c[j-k]), c[j] = exp(-πij²/n).
pub(super) struct Chirp<T: KernelFloat> {
    fft: Plan<T>,
    chirp: Vec<C<T>>,
    spectrum: Vec<C<T>>,
    work: Vec<C<T>>,
}
impl<T: KernelFloat> Chirp<T> {
    fn new(n: usize, alg: Algorithm, cpu: Cpu) -> Result<Self, &'static str> {
        let len = n
            .checked_mul(2)
            .and_then(|x| (x - 1).checked_next_power_of_two())
            .ok_or("Bluestein length overflows")?;
        std::alloc::Layout::array::<C<T>>(len).map_err(|_| "Bluestein workspace overflows")?;
        let mut fft = Plan::new(len, alg, Variant::Fused, cpu)?;
        let chirp: Vec<_> = (0..n)
            .map(|j| {
                let phase = (j as u128 * j as u128) % (2 * n as u128);
                C::cis(-PI * phase as f64 / n as f64)
            })
            .collect();
        let mut spectrum = vec![C::default(); len];
        for (i, &w) in chirp.iter().enumerate() {
            spectrum[i] = conj(w);
            if i != 0 {
                spectrum[len - i] = conj(w);
            }
        }
        fft.transform(&mut spectrum, false);
        Ok(Self {
            fft,
            chirp,
            spectrum,
            work: vec![C::default(); len],
        })
    }

    fn forward(&mut self, x: &mut [C<T>]) {
        let (active, pad) = self.work.split_at_mut(x.len());
        for ((v, &z), &w) in active.iter_mut().zip(&*x).zip(&self.chirp) {
            *v = product(z, w);
        }
        pad.fill(C::default());
        self.fft.transform(&mut self.work, false);
        for (z, &w) in self.work.iter_mut().zip(&self.spectrum) {
            *z = product(*z, w);
        }
        self.fft.transform(&mut self.work, true);
        for ((v, &z), &w) in x.iter_mut().zip(&self.work).zip(&self.chirp) {
            *v = product(z, w);
        }
    }
}
