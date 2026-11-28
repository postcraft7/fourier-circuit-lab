use super::{Algorithm, Complex as C, Cpu, KernelFloat, Plan, Variant};
use super::{
    Real,
    lanes::{Lane, Scalar},
    leaf,
};
use std::f64::consts::TAU;

type BinHalves<'a, T> = (&'a [C<T>], &'a [C<T>]);

// With B = conj(high), E = (low+B)/2 and R = -i*W/2, the outputs
// are E +/- R*(low-B), conjugating the high result. The inverse uses conj(R).
#[inline(always)]
fn pair_group<V: Lane>(
    lo: &mut [C<V::S>],
    hi: &mut [C<V::S>],
    roots: &[C<V::S>],
    source: Option<BinHalves<'_, V::S>>,
) {
    let (a, b) = match source {
        Some((l, h)) => (V::load_complex(l), V::load_complex(h)),
        None => (V::load_complex(lo), V::load_complex(hi)),
    };
    let b = C {
        re: b.re.reversed(),
        im: b.im.reversed(),
    };
    let half = V::splat(V::S::from_f64(0.5));
    let er = a.re.add(b.re).mul(half);
    let ei = a.im.sub(b.im).mul(half);
    let diff = C {
        re: a.re.sub(b.re),
        im: a.im.add(b.im),
    };
    let mut root = V::load_complex(roots);
    if source.is_some() {
        root.im = V::splat(V::S::default()).sub(root.im);
    }
    let t = leaf::mul(diff, root);
    V::store_complex(
        lo,
        C {
            re: er.add(t.re),
            im: ei.add(t.im),
        },
    );
    V::store_complex(
        hi,
        C {
            re: er.sub(t.re).reversed(),
            im: t.im.sub(ei).reversed(),
        },
    );
}

#[inline(always)]
fn pair_blocks<V: Lane>(
    lo: &mut [C<V::S>],
    hi: &mut [C<V::S>],
    roots: &[C<V::S>],
    source: Option<BinHalves<'_, V::S>>,
) {
    let w = V::WIDTH;
    let blocks = lo
        .chunks_exact_mut(w)
        .zip(hi.rchunks_exact_mut(w))
        .zip(roots.chunks_exact(w));
    if let Some((a, b)) = source {
        for (((l, h), r), inputs) in blocks.zip(a.chunks_exact(w).zip(b.rchunks_exact(w))) {
            pair_group::<V>(l, h, r, Some(inputs));
        }
    } else {
        for ((l, h), r) in blocks {
            pair_group::<V>(l, h, r, None);
        }
    }
}

#[inline(always)]
pub(super) fn bin_pairs<V: Lane>(z: &mut [C<V::S>], roots: &[C<V::S>], source: Option<&[C<V::S>]>) {
    let count = roots.len();
    let full = count / V::WIDTH * V::WIDTH;
    let tail = count - full;
    let (lo, mid_hi) = z[1..].split_at_mut(count);
    let (lv, lt) = lo.split_at_mut(full);
    let (ht, hv) = mid_hi[1..].split_at_mut(tail);
    // k increases in the low half while its reflected partner walks backwards.
    let halves = source.map(|y| (&y[1..1 + count], &y[count + 2..]));
    pair_blocks::<V>(
        lv,
        hv,
        &roots[..full],
        halves.map(|(l, h)| (&l[..full], &h[tail..])),
    );
    if tail != 0 {
        pair_blocks::<Scalar<V::S>>(
            lt,
            ht,
            &roots[full..],
            halves.map(|(l, h)| (&l[full..], &h[..tail])),
        );
    }
}

// Complex<T> is repr(C) with two consecutive T fields, just like [T; 2].
// The views keep the length, alignment, lifetime and unique borrow of the pairs.
fn packed<T>(pairs: &[[T; 2]]) -> &[C<T>] {
    unsafe { std::slice::from_raw_parts(pairs.as_ptr().cast(), pairs.len()) }
}
fn packed_mut<T>(pairs: &mut [[T; 2]]) -> &mut [C<T>] {
    unsafe { std::slice::from_raw_parts_mut(pairs.as_mut_ptr().cast(), pairs.len()) }
}

/// N real samples per channel, with N/2+1 unscaled, natural-order bins.
/// Both interfaces are channel-major. All channels reuse the same half-length plan.
pub struct RealPlan<T: KernelFloat> {
    m: usize,
    channels: usize,
    fft: Plan<T>,
    roots: Vec<C<T>>,
}
impl<T: KernelFloat> RealPlan<T> {
    pub fn new(n: usize, channels: usize, alg: Algorithm, cpu: Cpu) -> Result<Self, &'static str> {
        if n < 16 || !n.is_power_of_two() || channels == 0 {
            return Err("real FFT requires N >= 16 and a positive channel count");
        }
        n.checked_mul(channels)
            .ok_or("channel dimensions overflow")?;
        let m = n / 2;
        Ok(Self {
            m,
            channels,
            fft: Plan::new(m, alg, Variant::Fused, cpu)?,
            roots: (1..m / 2)
                .map(|j| {
                    let (s, c) = (-TAU * j as f64 / n as f64).sin_cos();
                    C {
                        re: T::from_f64(0.5 * s),
                        im: T::from_f64(-0.5 * c),
                    }
                })
                .collect(),
        })
    }
    pub fn heap_bytes(&self) -> usize {
        self.fft.heap_bytes() + size_of_val(self.roots.as_slice())
    }
    pub fn forward(&mut self, time: &[T], freq: &mut [C<T>]) {
        let m = self.m;
        assert_eq!(time.len(), 2 * m * self.channels);
        assert_eq!(freq.len(), (m + 1) * self.channels);
        for (x, y) in time.chunks_exact(2 * m).zip(freq.chunks_exact_mut(m + 1)) {
            self.fft
                .forward_from(packed(x.as_chunks::<2>().0), &mut y[..m]);
            let dc = y[0];
            y[0] = C {
                re: dc.re + dc.im,
                im: T::default(),
            };
            y[m] = C {
                re: dc.re - dc.im,
                im: T::default(),
            };
            y[m / 2].im = -y[m / 2].im;
            // The private dispatch table selects only CPU features available to this plan.
            unsafe { (self.fft.dispatch.bin_pairs)(&mut y[..m], &self.roots, None) };
        }
    }
    pub fn inverse(&mut self, freq: &[C<T>], time: &mut [T]) {
        let m = self.m;
        assert_eq!(time.len(), 2 * m * self.channels);
        assert_eq!(freq.len(), (m + 1) * self.channels);
        let half = T::from_f64(0.5);
        for (y, x) in freq.chunks_exact(m + 1).zip(time.chunks_exact_mut(2 * m)) {
            let z = packed_mut(x.as_chunks_mut::<2>().0);
            z[0] = C {
                re: (y[0].re + y[m].re) * half,
                im: (y[0].re - y[m].re) * half,
            };
            z[m / 2] = C {
                re: y[m / 2].re,
                im: -y[m / 2].im,
            };
            unsafe { (self.fft.dispatch.bin_pairs)(z, &self.roots, Some(&y[..m])) };
            self.fft.transform(z, true);
        }
    }
}
