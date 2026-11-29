use super::{Algorithm, BinPairs, Complex as C, Cpu, KernelFloat, length::LengthPlan};
use super::{
    lanes::{Lane, Scalar},
    leaf,
};
use std::f64::consts::TAU;

type BinHalves<'a, T> = (&'a [C<T>], &'a [C<T>]);

// With B = conj(high), D = low-B, and S = (1-i*W)/2, the paired
// outputs are B+S*D and conj(low-S*D). The inverse uses conj(S).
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
    store_pair::<V>(lo, hi, roots, a, b, source.is_some());
}

#[inline(always)]
fn store_pair<V: Lane>(
    lo: &mut [C<V::S>],
    hi: &mut [C<V::S>],
    roots: &[C<V::S>],
    a: C<V>,
    b: C<V>,
    inverse: bool,
) {
    let b = C {
        re: b.re.reversed(),
        im: b.im.reversed(),
    };
    let diff = C {
        re: a.re.sub(b.re),
        im: a.im.add(b.im),
    };
    let mut root = V::load_complex(roots);
    if inverse {
        root.im = V::splat(V::S::default()).sub(root.im);
    }
    let t = leaf::mul(diff, root);
    V::store_complex(
        lo,
        C {
            re: b.re.add(t.re),
            im: t.im.sub(b.im),
        },
    );
    V::store_complex(
        hi,
        C {
            re: a.re.sub(t.re).reversed(),
            im: t.im.sub(a.im).reversed(),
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
    let skip = usize::from(z.len().is_multiple_of(2));
    let (lo, mid_hi) = z[1..].split_at_mut(count);
    let (lv, lt) = lo.split_at_mut(full);
    let (ht, hv) = mid_hi[skip..].split_at_mut(tail);
    // k increases in the low half while its reflected partner walks backwards.
    let halves = source.map(|y| (&y[1..1 + count], &y[1 + count + skip..]));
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

#[inline(always)]
fn product_block<V: Lane>(
    lo: &mut [C<V::S>],
    hi: &mut [C<V::S>],
    roots: &[C<V::S>],
    low: BinHalves<'_, V::S>,
    high: BinHalves<'_, V::S>,
) {
    let a = leaf::mul(V::load_complex(low.0), V::load_complex(low.1));
    let b = leaf::mul(V::load_complex(high.0), V::load_complex(high.1));
    store_pair::<V>(lo, hi, roots, a, b, true);
}

#[inline(always)]
pub(super) fn bin_product<V: Lane>(
    z: &mut [C<V::S>],
    roots: &[C<V::S>],
    x: &[C<V::S>],
    w: &[C<V::S>],
) {
    let count = roots.len();
    let m = z.len();
    let (lo, hi) = z.split_at_mut(1 + count);
    let end = count / V::WIDTH * V::WIDTH;
    for i in (0..end).step_by(V::WIDTH) {
        let low = 1 + i;
        let high = m + 1 - low - V::WIDTH;
        product_block::<V>(
            &mut lo[low..],
            &mut hi[high - (1 + count)..],
            &roots[i..],
            (&x[low..], &w[low..]),
            (&x[high..], &w[high..]),
        );
    }
    for i in end..count {
        let low = 1 + i;
        let high = m - low;
        product_block::<Scalar<V::S>>(
            &mut lo[low..],
            &mut hi[high - (1 + count)..],
            &roots[i..],
            (&x[low..], &w[low..]),
            (&x[high..], &w[high..]),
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

/// N real samples per channel, with floor(N/2)+1 unscaled, natural-order bins.
/// Inputs are preserved, the inverse is normalized, and channels share all scratch.
pub struct RealPlan<T: KernelFloat> {
    n: usize,
    channels: usize,
    layout: Layout<T>,
}

enum Layout<T: KernelFloat> {
    Short {
        forward: super::ShortForward<T>,
        inverse: super::ShortInverse<T>,
    },
    ShortOdd {
        forward: super::OddForward<T>,
        inverse: super::OddInverse<T>,
        roots: Vec<C<T>>,
    },
    Folded {
        forward: super::FoldedForward<T>,
        inverse: super::FoldedInverse<T>,
        roots: Vec<[C<T>; 3]>,
    },
    Even {
        fft: LengthPlan<T>,
        roots: Vec<C<T>>,
        pairs: BinPairs<T>,
        product: super::BinProduct<T>,
        short_inverse: Option<super::ShortInverse<T>>,
    },
    Odd {
        fft: LengthPlan<T>,
        work: Vec<C<T>>,
    },
}

impl<T: KernelFloat> RealPlan<T> {
    pub fn new(n: usize, channels: usize, alg: Algorithm, cpu: Cpu) -> Result<Self, &'static str> {
        if n == 0 || channels == 0 {
            return Err("real FFT length and channel count must be positive");
        }
        let samples = n
            .checked_mul(channels)
            .ok_or("channel dimensions overflow")?;
        let bins = (n / 2 + 1)
            .checked_mul(channels)
            .ok_or("channel dimensions overflow")?;
        std::alloc::Layout::array::<T>(samples).map_err(|_| "sample dimensions overflow")?;
        std::alloc::Layout::array::<C<T>>(bins).map_err(|_| "spectrum dimensions overflow")?;
        let dispatch = T::dispatch(cpu);
        let extra = (dispatch.extra)();
        if (3..=17).contains(&n) && n % 2 == 1 {
            let roots = super::short_odd::weights(n, dispatch.width);
            return Ok(Self {
                n,
                channels,
                layout: Layout::ShortOdd {
                    forward: extra.odd_forward,
                    inverse: extra.odd_inverse,
                    roots,
                },
            });
        }
        let vector_batch = dispatch.width > 1 && channels >= dispatch.width;
        if n.is_power_of_two() && (2..=if vector_batch { 32 } else { 16 }).contains(&n) {
            return Ok(Self {
                n,
                channels,
                layout: Layout::Short {
                    forward: extra.short_forward,
                    inverse: extra.short_inverse,
                },
            });
        }
        if (32..=128).contains(&n)
            && n.is_power_of_two()
            && ((2..=4).contains(&dispatch.width)
                || (cfg!(all(windows, target_arch = "x86_64")) && dispatch.width == 8 && n <= 64))
        {
            let roots = (1..=n / 8)
                .map(|q| std::array::from_fn(|i| C::cis(TAU * (q * (i + 1)) as f64 / n as f64)))
                .collect();
            return Ok(Self {
                n,
                channels,
                layout: Layout::Folded {
                    forward: extra.folded_forward,
                    inverse: extra.folded,
                    roots,
                },
            });
        }
        let even = n.is_multiple_of(2);
        let len = if even { n / 2 } else { n };
        std::alloc::Layout::array::<C<T>>(len).map_err(|_| "FFT workspace overflows")?;
        let fft = LengthPlan::new(len, alg, cpu)?;
        let layout = if even {
            let roots = (1..=(len - 1) / 2)
                .map(|j| {
                    let (s, c) = (-TAU * j as f64 / n as f64).sin_cos();
                    C {
                        re: T::from_f64(0.5 * (1. + s)),
                        im: T::from_f64(-0.5 * c),
                    }
                })
                .collect();
            Layout::Even {
                fft,
                roots,
                pairs: dispatch.bin_pairs,
                product: extra.product,
                short_inverse: (n == 32).then_some(extra.short_inverse),
            }
        } else {
            Layout::Odd {
                fft,
                work: vec![C::default(); len],
            }
        };
        Ok(Self {
            n,
            channels,
            layout,
        })
    }

    /// Measure a certified radix-five expression inside the normal factorization.
    /// `Current` selects the generated 16-multiply control with the same schedule.
    #[cfg(feature = "upstream-experiments")]
    pub fn with_radix5(
        n: usize,
        channels: usize,
        alg: Algorithm,
        cpu: Cpu,
        variant: super::radix5_experiment::Radix5Variant,
    ) -> Result<Self, &'static str>
    where
        T: super::radix5_experiment::Radix5Float,
    {
        let mut plan = Self::new(n, channels, alg, cpu)?;
        if let Layout::Even { fft, .. } | Layout::Odd { fft, .. } = &mut plan.layout {
            fft.set_radix5(&T::full_radix5_dispatch(variant, cpu));
        }
        Ok(plan)
    }
    pub fn heap_bytes(&self) -> usize {
        match &self.layout {
            Layout::Short { .. } => 0,
            Layout::ShortOdd { roots, .. } => size_of_val(roots.as_slice()),
            Layout::Folded { roots, .. } => size_of_val(roots.as_slice()),
            Layout::Even { fft, roots, .. } => fft.heap_bytes() + size_of_val(roots.as_slice()),
            Layout::Odd { fft, work } => fft.heap_bytes() + size_of_val(work.as_slice()),
        }
    }

    pub fn forward(&mut self, time: &[T], freq: &mut [C<T>]) {
        let m = self.n / 2;
        assert_eq!(time.len(), self.n * self.channels);
        assert_eq!(freq.len(), (m + 1) * self.channels);
        let (fft, roots, pairs) = match &mut self.layout {
            Layout::Short { forward, .. } => return unsafe { forward(self.n, time, freq) },
            Layout::ShortOdd { forward, roots, .. } => {
                return unsafe { forward(self.n, time, freq, roots) };
            }
            Layout::Folded { forward, roots, .. } => {
                return unsafe { forward(self.n, time, freq, roots) };
            }
            Layout::Even {
                fft, roots, pairs, ..
            } => (fft, roots, pairs),
            Layout::Odd { fft, work } => {
                for (x, y) in time.chunks_exact(self.n).zip(freq.chunks_exact_mut(m + 1)) {
                    for (z, &v) in work.iter_mut().zip(x) {
                        *z = C {
                            re: v,
                            im: T::default(),
                        };
                    }
                    fft.forward(work);
                    y.copy_from_slice(&work[..=m]);
                    y[0].im = T::default();
                }
                return;
            }
        };
        for (x, y) in time.chunks_exact(2 * m).zip(freq.chunks_exact_mut(m + 1)) {
            fft.forward_from(packed(x.as_chunks::<2>().0), &mut y[..m]);
            let dc = y[0];
            y[0] = C {
                re: dc.re + dc.im,
                im: T::default(),
            };
            y[m] = C {
                re: dc.re - dc.im,
                im: T::default(),
            };
            if m.is_multiple_of(2) {
                y[m / 2].im = -y[m / 2].im;
            }
            // The private dispatch table selects only CPU features available to this plan.
            unsafe { pairs(&mut y[..m], roots, None) };
        }
    }
    pub fn inverse(&mut self, freq: &[C<T>], time: &mut [T]) {
        let m = self.n / 2;
        assert_eq!(time.len(), self.n * self.channels);
        assert_eq!(freq.len(), (m + 1) * self.channels);
        let (fft, roots, pairs) = match &mut self.layout {
            Layout::Short { inverse, .. } => return unsafe { inverse(self.n, freq, time) },
            Layout::ShortOdd { inverse, roots, .. } => {
                return unsafe { inverse(self.n, freq, time, roots) };
            }
            Layout::Folded { inverse, roots, .. } => {
                return unsafe { inverse(self.n, freq, time, roots) };
            }
            Layout::Even {
                short_inverse: Some(short),
                ..
            } => return unsafe { short(self.n, freq, time) },
            Layout::Even {
                fft, roots, pairs, ..
            } => (fft, roots, pairs),
            Layout::Odd { fft, work } => {
                let norm = T::from_f64(1. / self.n as f64);
                for (y, x) in freq.chunks_exact(m + 1).zip(time.chunks_exact_mut(self.n)) {
                    work[0] = C {
                        re: y[0].re,
                        im: T::default(),
                    };
                    for (k, &z) in y.iter().enumerate().skip(1) {
                        work[self.n - k] = z;
                        work[k] = C {
                            re: z.re,
                            im: -z.im,
                        };
                    }
                    fft.forward(work);
                    for (v, z) in x.iter_mut().zip(&*work) {
                        *v = z.re * norm;
                    }
                }
                return;
            }
        };
        let half = T::from_f64(0.5);
        for (y, x) in freq.chunks_exact(m + 1).zip(time.chunks_exact_mut(2 * m)) {
            let z = packed_mut(x.as_chunks_mut::<2>().0);
            z[0] = C {
                re: (y[0].re + y[m].re) * half,
                im: (y[0].re - y[m].re) * half,
            };
            if m.is_multiple_of(2) {
                z[m / 2] = C {
                    re: y[m / 2].re,
                    im: -y[m / 2].im,
                };
            }
            unsafe { pairs(z, roots, Some(&y[..m])) };
            fft.inverse(z);
        }
    }

    // The prepared-filter API owns bins and can overwrite them on the fallback.
    pub(super) fn inverse_filtered(
        &mut self,
        bins: &mut [C<T>],
        response: &[C<T>],
        time: &mut [T],
    ) {
        debug_assert_eq!(self.channels, 1);
        debug_assert_eq!(bins.len(), self.n / 2 + 1);
        debug_assert_eq!(response.len(), bins.len());
        debug_assert_eq!(time.len(), self.n);
        let mul = |a: C<T>, b: C<T>| C {
            re: a.re * b.re - a.im * b.im,
            im: a.re * b.im + a.im * b.re,
        };
        if let Layout::Even {
            fft,
            roots,
            product,
            ..
        } = &mut self.layout
        {
            let m = self.n / 2;
            let dc = bins[0].re * response[0].re;
            let ny = bins[m].re * response[m].re;
            let half = T::from_f64(0.5);
            let z = packed_mut(time.as_chunks_mut::<2>().0);
            z[0] = C {
                re: (dc + ny) * half,
                im: (dc - ny) * half,
            };
            if m.is_multiple_of(2) {
                let v = mul(bins[m / 2], response[m / 2]);
                z[m / 2] = C {
                    re: v.re,
                    im: -v.im,
                };
            }
            unsafe {
                product(z, roots, bins, response);
            }
            fft.inverse(z);
        } else {
            for (z, &w) in bins.iter_mut().zip(response) {
                *z = mul(*z, w);
            }
            self.inverse(bins, time);
        }
    }
}
