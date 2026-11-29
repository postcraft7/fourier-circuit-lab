//! Shared natural-order complex planner for real and complex transforms.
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
    #[cfg(all(windows, target_arch = "x86_64"))]
    Blocked(Box<super::blocked::Blocked<T>>),
    Coprime(usize, super::CoprimeRows<T>),
    ShortOdd(Vec<C<T>>, super::OddComplex<T>),
    Short(Vec<C<T>>),
    Mixed(Box<Mixed<T>>),
    Convolution(Box<Convolution<T>>),
}

impl<T: KernelFloat> LengthPlan<T> {
    pub(super) fn new(n: usize, alg: Algorithm, cpu: Cpu) -> Result<Self, &'static str> {
        if n == 0 {
            return Err("FFT length must be positive");
        }
        std::alloc::Layout::array::<C<T>>(n).map_err(|_| "FFT dimensions overflow")?;
        if super::columns::coprime_length(n) {
            return Ok(Self::Coprime(n, (T::dispatch(cpu).extra)().coprime_rows));
        }
        if n <= 7 {
            return Ok(Self::Short(
                (0..n).map(|j| C::cis(-TAU * j as f64 / n as f64)).collect(),
            ));
        }
        if matches!(n, 11 | 13 | 17) {
            let d = T::dispatch(cpu);
            return Ok(Self::ShortOdd(
                super::short_odd::weights(n, d.width),
                (d.extra)().odd_complex,
            ));
        }
        if n.is_power_of_two() {
            #[cfg(all(windows, target_arch = "x86_64"))]
            if n >= 262144
                && let Some(transpose) = (T::dispatch(cpu).extra)().transpose
            {
                return Ok(Self::Blocked(Box::new(super::blocked::Blocked::new(
                    n, alg, cpu, transpose,
                )?)));
            }
            return Ok(Self::Power(Plan::new(n, alg, Variant::Fused, cpu)?));
        }
        if let Some(radix) = [3, 5, 7, 2].into_iter().find(|&r| n.is_multiple_of(r)) {
            return Ok(Self::Mixed(Box::new(Mixed::new(n, radix, alg, cpu)?)));
        }
        Ok(Self::Convolution(Box::new(Convolution::new(n, alg, cpu)?)))
    }

    // Called once on a freshly built plan. Preserve the planner's SIMD eligibility
    // for small inner lengths. Other factors keep their original execution path.
    #[cfg(feature = "upstream-experiments")]
    pub(super) fn set_radix5(&mut self, dispatch: &super::radix5_experiment::FullDispatch<T>) {
        match self {
            Self::Coprime(n, run) if n.is_multiple_of(5) => *run = dispatch.rows,
            Self::Mixed(plan) => {
                plan.inner.set_radix5(dispatch);
                if plan.radix == 5 {
                    plan.simd = Some(if plan.simd.is_some() {
                        dispatch.mixed
                    } else {
                        dispatch.scalar_mixed
                    });
                }
            }
            _ => {}
        }
    }

    pub(super) fn heap_bytes(&self) -> usize {
        match self {
            Self::Power(p) => p.heap_bytes(),
            #[cfg(all(windows, target_arch = "x86_64"))]
            Self::Blocked(p) => p.heap_bytes(),
            Self::Coprime(..) => 0,
            Self::Short(roots) | Self::ShortOdd(roots, _) => size_of_val(roots.as_slice()),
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
        self.apply::<false>(y, Some(x));
    }

    pub(super) fn forward(&mut self, x: &mut [C<T>]) {
        self.apply::<false>(x, None);
    }

    pub(super) fn inverse(&mut self, x: &mut [C<T>]) {
        self.apply::<true>(x, None);
    }

    pub(super) fn apply<const INVERSE: bool>(&mut self, out: &mut [C<T>], source: Option<&[C<T>]>) {
        match self {
            Self::Coprime(n, run) => unsafe { run(*n, source, out, INVERSE) },
            Self::ShortOdd(w, run) => unsafe { run(source, out, w, INVERSE) },
            #[cfg(all(windows, target_arch = "x86_64"))]
            Self::Blocked(p) => p.apply(source, out, INVERSE),
            Self::Power(p) => match source {
                Some(x) if INVERSE => p.inverse_from(x, out),
                Some(x) => p.forward_from(x, out),
                None => p.transform(out, INVERSE),
            },
            Self::Mixed(p) => {
                let x = source.unwrap_or(out);
                match p.radix {
                    2 => p.gather::<2, INVERSE>(x),
                    3 => p.gather::<3, INVERSE>(x),
                    5 => p.gather::<5, INVERSE>(x),
                    7 => p.gather::<7, INVERSE>(x),
                    _ => unreachable!(),
                }
                p.merge::<INVERSE>(out);
            }
            Self::Convolution(p) => {
                let x = source.unwrap_or(out);
                let zero = input::<T, INVERSE>(x[0]);
                p.prepare::<INVERSE>(x);
                p.execute::<INVERSE>(out, zero);
            }
            Self::Short(roots) => {
                if !INVERSE {
                    if let Some(x) = source {
                        out.copy_from_slice(x);
                    }
                    short(out, roots);
                    return;
                }
                let mut values = [C::default(); 7];
                let len = roots.len();
                for (v, &z) in values.iter_mut().zip(source.unwrap_or(out)) {
                    *v = input::<T, INVERSE>(z);
                }
                short(&mut values[..len], roots);
                let norm = T::from_f64(1. / len as f64);
                for (z, v) in out.iter_mut().zip(values) {
                    *z = output::<T, INVERSE>(v, norm);
                }
            }
        }
    }
}

#[inline(always)]
fn input<T: Real, const INVERSE: bool>(z: C<T>) -> C<T> {
    if INVERSE { conj(z) } else { z }
}

#[inline(always)]
fn output<T: Real, const INVERSE: bool>(z: C<T>, norm: T) -> C<T> {
    if INVERSE { scale(conj(z), norm) } else { z }
}

fn short<T: Real>(x: &mut [C<T>], roots: &[C<T>]) {
    match x.len() {
        1 => {}
        2 => {
            let (a, b) = (x[0], x[1]);
            x[0] = sum(a, b);
            x[1] = diff(a, b);
        }
        4 => {
            let (a, b) = (sum(x[0], x[2]), diff(x[0], x[2]));
            let (c, d) = (sum(x[1], x[3]), diff(x[1], x[3]));
            let t = C {
                re: d.im,
                im: -d.re,
            };
            x[0] = sum(a, c);
            x[1] = sum(b, t);
            x[2] = diff(a, c);
            x[3] = diff(b, t);
        }
        7 => short_odd::<T, 7>(x, roots),
        _ => unreachable!(),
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
    radix_roots: [C<T>; 7],
    simd: Option<super::MixedMerge<T>>,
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
            simd: (matches!(radix, 3 | 5) && m >= 8 && T::dispatch(cpu).width > 1)
                .then(|| (T::dispatch(cpu).extra)().mixed),
            radix_roots: std::array::from_fn(|j| C::cis(-TAU * j as f64 / radix as f64)),
        })
    }

    fn gather<const R: usize, const INVERSE: bool>(&mut self, x: &[C<T>]) {
        let m = x.len() / R;
        for (r, row) in self.work.chunks_exact_mut(m).enumerate() {
            for (v, src) in row.iter_mut().zip(x.as_chunks::<R>().0) {
                *v = input::<T, INVERSE>(src[r]);
            }
            if !matches!(self.inner, LengthPlan::Coprime(..)) {
                self.inner.forward(row);
            }
        }
        if let LengthPlan::Coprime(n, run) = self.inner {
            unsafe {
                run(n, None, &mut self.work, false);
            }
        }
    }

    fn merge<const INVERSE: bool>(&self, x: &mut [C<T>]) {
        if let Some(merge) = self.simd {
            // Selected by feature detection when this immutable plan was constructed.
            return unsafe { merge(self.radix, &self.work, &self.roots, x, INVERSE) };
        }
        let m = x.len() / self.radix;
        let norm = T::from_f64(1. / x.len() as f64);
        let write = |z| output::<T, INVERSE>(z, norm);
        let minus_i = |z: C<T>| C {
            re: z.im,
            im: -z.re,
        };
        for k in 0..m {
            let a = self.work[k];
            let term = |r: usize| product(self.work[r * m + k], self.roots[(r - 1) * m + k]);
            if self.radix == 2 {
                let b = term(1);
                x[k] = write(sum(a, b));
                x[k + m] = write(diff(a, b));
            } else if self.radix == 3 {
                let (b, c) = (term(1), term(2));
                let pair = sum(b, c);
                let base = sum(a, scale(pair, T::from_f64(-0.5)));
                let turn = scale(minus_i(diff(b, c)), T::from_f64(0.866_025_403_784_438_6));
                x[k] = write(sum(a, pair));
                x[k + m] = write(sum(base, turn));
                x[k + 2 * m] = write(diff(base, turn));
            } else if self.radix == 5 {
                let (b, c, d, e) = (term(1), term(2), term(3), term(4));
                let (p, q) = (sum(b, e), sum(c, d));
                let (u, v) = (minus_i(diff(b, e)), minus_i(diff(c, d)));
                let (w1, w2) = (self.radix_roots[1], self.radix_roots[2]);
                let h1 = sum(a, sum(scale(p, w1.re), scale(q, w2.re)));
                let h2 = sum(a, sum(scale(p, w2.re), scale(q, w1.re)));
                let t1 = sum(scale(u, -w1.im), scale(v, -w2.im));
                let t2 = diff(scale(u, -w2.im), scale(v, -w1.im));
                x[k] = write(sum(a, sum(p, q)));
                x[k + m] = write(sum(h1, t1));
                x[k + 2 * m] = write(sum(h2, t2));
                x[k + 3 * m] = write(diff(h2, t2));
                x[k + 4 * m] = write(diff(h1, t1));
            } else {
                let mut z = [a, term(1), term(2), term(3), term(4), term(5), term(6)];
                short_odd::<T, 7>(&mut z, &self.radix_roots);
                for (r, value) in z.into_iter().enumerate() {
                    x[r * m + k] = write(value);
                }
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
        let (index, mut spectrum) = if matches!(n, 257 | 65537) {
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

    fn prepare<const INVERSE: bool>(&mut self, x: &[C<T>]) {
        match &self.index {
            ConvolutionIndex::Chirp(w) => {
                let (active, pad) = self.work.split_at_mut(x.len());
                for ((v, &z), &c) in active.iter_mut().zip(x).zip(w) {
                    *v = product(input::<T, INVERSE>(z), c);
                }
                pad.fill(C::default());
            }
            ConvolutionIndex::Rader(order) => {
                for (v, &i) in self.work.iter_mut().zip(order) {
                    *v = input::<T, INVERSE>(x[i]);
                }
            }
        }
    }

    fn execute<const INVERSE: bool>(&mut self, x: &mut [C<T>], zero: C<T>) {
        let norm = T::from_f64(1. / x.len() as f64);
        self.fft.transform(&mut self.work, false);
        let dc = self.work[0];
        for (z, &w) in self.work.iter_mut().zip(&self.spectrum) {
            *z = product(*z, w);
        }
        self.fft.transform(&mut self.work, true);
        match &self.index {
            ConvolutionIndex::Chirp(w) => {
                for ((v, &z), &c) in x.iter_mut().zip(&self.work).zip(w) {
                    *v = output::<T, INVERSE>(product(z, c), norm);
                }
            }
            ConvolutionIndex::Rader(order) => {
                x[0] = output::<T, INVERSE>(sum(zero, dc), norm);
                for (&i, &value) in std::iter::once(&order[0])
                    .chain(order[1..].iter().rev())
                    .zip(&self.work)
                {
                    x[i] = output::<T, INVERSE>(sum(zero, value), norm);
                }
            }
        }
    }
}
