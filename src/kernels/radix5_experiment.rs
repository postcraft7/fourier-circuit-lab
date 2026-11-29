//! Opt-in radix-five algebra experiment; no production-plan dispatch changes.
//!
//! The three variants evaluate the same five-point DFT. Their arithmetic
//! tradeoffs are 16M/32A, 12M/32A, and 10M/34A per complex row (two sign
//! changes counted separately). These are source-level real operations,
//! excluding loads/stores and inverse normalization, not CPU instructions.
//! See `scripts/radix5_certificate.py` for an exact cyclotomic-field check.
use super::{
    Complex as C, Cpu, KernelFloat, Real,
    lanes::{Lane, Scalar},
    leaf,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Radix5Variant {
    Current,
    CosineFactored,
    Winograd,
}

impl Radix5Variant {
    pub fn name(self) -> &'static str {
        match self {
            Self::Current => "current",
            Self::CosineFactored => "cosine_factored",
            Self::Winograd => "winograd",
        }
    }
}

type Run<T> = unsafe fn(&[C<T>], &mut [C<T>], bool);

/// Experimental dispatch implemented only for the library's f32/f64 types.
pub trait Radix5Float: KernelFloat {
    #[doc(hidden)]
    fn radix5_dispatch(variant: Radix5Variant, cpu: Cpu) -> (Run<Self>, &'static str);
    #[doc(hidden)]
    fn full_radix5_dispatch(variant: Radix5Variant, cpu: Cpu) -> FullDispatch<Self>;
}

/// Reusable batch of independent natural-order five-point complex transforms.
/// Forward output is unnormalized; inverse output includes 1/5.
pub struct Radix5Plan<T: Radix5Float> {
    samples: usize,
    run: Run<T>,
    backend: &'static str,
}

impl<T: Radix5Float> Radix5Plan<T> {
    pub fn new(rows: usize, variant: Radix5Variant, cpu: Cpu) -> Result<Self, &'static str> {
        let samples = rows.checked_mul(5).ok_or("radix-five batch is too large")?;
        if rows == 0 {
            return Err("radix-five batch must contain at least one row");
        }
        let (run, backend) = T::radix5_dispatch(variant, cpu);
        Ok(Self {
            samples,
            run,
            backend,
        })
    }

    pub fn backend(&self) -> &'static str {
        self.backend
    }

    pub fn forward(&self, input: &[C<T>], output: &mut [C<T>]) {
        self.apply(input, output, false);
    }

    pub fn inverse(&self, input: &[C<T>], output: &mut [C<T>]) {
        self.apply(input, output, true);
    }

    fn apply(&self, input: &[C<T>], output: &mut [C<T>], inverse: bool) {
        assert_eq!(input.len(), self.samples);
        assert_eq!(output.len(), self.samples);
        // Dispatch checks the CPU features before storing a specialized entry.
        unsafe { (self.run)(input, output, inverse) }
    }
}

#[inline(always)]
fn codelet<V: Lane, const METHOD: u8>(x: [C<V>; 5]) -> [C<V>; 5] {
    if METHOD == 0 {
        // The actual current production leaf, not a rewritten baseline.
        let mut result = [x[0]; 5];
        leaf::short_odd::<V, 5>(|j| x[j], |j, value| result[j] = value);
        return result;
    }
    let [a, b, c, d, e] = x;
    let scaled = |z: C<V>, constant| {
        let w = V::splat(V::S::from_f64(constant));
        C {
            re: z.re.mul(w),
            im: z.im.mul(w),
        }
    };
    let (p, q) = (leaf::add(b, e), leaf::add(c, d));
    let (u, v) = (
        leaf::minus_i(leaf::sub(b, e)),
        leaf::minus_i(leaf::sub(c, d)),
    );
    let sum = leaf::add(p, q);
    let base = leaf::add(a, scaled(sum, -0.25));
    let delta = scaled(leaf::sub(p, q), 0.559_016_994_374_947_5);
    let (h1, h2) = (leaf::add(base, delta), leaf::sub(base, delta));
    let (t1, t2) = if METHOD == 1 {
        let (s1, s2) = (0.951_056_516_295_153_5, 0.587_785_252_292_473_1);
        (
            leaf::add(scaled(u, s1), scaled(v, s2)),
            leaf::sub(scaled(u, s2), scaled(v, s1)),
        )
    } else {
        // Three constant products for the 2x2 sine rotation. Extra additions
        // can cost more than the saved multiplications on some CPUs.
        let shared = scaled(leaf::add(u, v), 0.587_785_252_292_473_1);
        (
            leaf::add(shared, scaled(u, 0.363_271_264_002_680_4)),
            leaf::add(shared, scaled(v, -1.538_841_768_587_626_8)),
        )
    };
    [
        leaf::add(a, sum),
        leaf::add(h1, t1),
        leaf::add(h2, t2),
        leaf::sub(h2, t2),
        leaf::sub(h1, t1),
    ]
}

#[inline(always)]
fn group<V: Lane, const METHOD: u8>(input: &[C<V::S>], output: &mut [C<V::S>], inverse: bool) {
    let zero = V::splat(V::S::default());
    let x = std::array::from_fn(|j| {
        let value = leaf::gather::<V>(|lane| input[5 * lane + j]);
        if inverse {
            C {
                re: value.re,
                im: zero.sub(value.im),
            }
        } else {
            value
        }
    });
    let result = codelet::<V, METHOD>(x);
    let scale = V::splat(V::S::from_f64(0.2));
    for (j, value) in result.into_iter().enumerate() {
        let value = if inverse {
            C {
                re: value.re.mul(scale),
                im: zero.sub(value.im).mul(scale),
            }
        } else {
            value
        };
        leaf::scatter(value, |lane, z| output[5 * lane + j] = z);
    }
}

#[inline(always)]
fn rows<V: Lane, const METHOD: u8>(input: &[C<V::S>], output: &mut [C<V::S>], inverse: bool) {
    let width = 5 * V::WIDTH;
    let mut src = input.chunks_exact(width);
    let mut dst = output.chunks_exact_mut(width);
    for (a, b) in (&mut src).zip(&mut dst) {
        group::<V, METHOD>(a, b, inverse);
    }
    for (a, b) in src
        .remainder()
        .as_chunks::<5>()
        .0
        .iter()
        .zip(dst.into_remainder().as_chunks_mut::<5>().0.iter_mut())
    {
        group::<Scalar<V::S>, METHOD>(a, b, inverse);
    }
}

unsafe fn scalar<T: Real, const METHOD: u8>(input: &[C<T>], output: &mut [C<T>], inverse: bool) {
    rows::<Scalar<T>, METHOD>(input, output, inverse);
}

/// Function pointers for the selected full-transform codelet and its scalar tails.
#[doc(hidden)]
pub struct FullDispatch<T> {
    pub(super) rows: super::CoprimeRows<T>,
    pub(super) mixed: super::MixedMerge<T>,
    pub(super) scalar_mixed: super::MixedMerge<T>,
}

#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
unsafe fn native_rows<V: Lane, const METHOD: u8>(
    n: usize,
    input: Option<&[C<V::S>]>,
    out: &mut [C<V::S>],
    inverse: bool,
) {
    super::columns::coprime_rows_method::<V, METHOD>(n, input, out, inverse);
}

#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
unsafe fn native_mixed<V: Lane, const METHOD: u8>(
    r: usize,
    input: &[C<V::S>],
    roots: &[C<V::S>],
    out: &mut [C<V::S>],
    inverse: bool,
) {
    super::mixed_simd::merge_five::<V, METHOD>(r, input, roots, out, inverse);
}

macro_rules! precision {
    ($t:ty, $lane:ident, $entry:ident) => {
        #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
        #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
        #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
        unsafe fn $entry<const METHOD: u8>(input: &[C<$t>], output: &mut [C<$t>], inverse: bool) {
            rows::<super::lanes::arch::$lane, METHOD>(input, output, inverse);
        }
        impl Radix5Float for $t {
            fn full_radix5_dispatch(variant: Radix5Variant, cpu: Cpu) -> FullDispatch<Self> {
                fn select<const METHOD: u8>(cpu: Cpu) -> FullDispatch<$t> {
                    let scalar_mixed = super::mixed_simd::merge_five::<Scalar<$t>, METHOD>;
                    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
                    if <$t>::dispatch(cpu).width > 1 {
                        return FullDispatch {
                            rows: native_rows::<super::lanes::arch::$lane, METHOD>,
                            mixed: native_mixed::<super::lanes::arch::$lane, METHOD>,
                            scalar_mixed,
                        };
                    }
                    let _ = cpu;
                    FullDispatch {
                        rows: super::columns::coprime_rows_method::<Scalar<$t>, METHOD>,
                        mixed: scalar_mixed,
                        scalar_mixed,
                    }
                }
                match variant {
                    Radix5Variant::Current => select::<3>(cpu),
                    Radix5Variant::CosineFactored => select::<1>(cpu),
                    Radix5Variant::Winograd => select::<2>(cpu),
                }
            }
            fn radix5_dispatch(variant: Radix5Variant, cpu: Cpu) -> (Run<Self>, &'static str) {
                #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
                {
                    #[cfg(target_arch = "x86_64")]
                    let available = std::is_x86_feature_detected!("avx2")
                        && std::is_x86_feature_detected!("fma");
                    #[cfg(target_arch = "aarch64")]
                    let available = std::arch::is_aarch64_feature_detected!("neon");
                    if cpu == Cpu::Auto && available {
                        let run: Run<Self> = match variant {
                            Radix5Variant::Current => $entry::<0>,
                            Radix5Variant::CosineFactored => $entry::<1>,
                            Radix5Variant::Winograd => $entry::<2>,
                        };
                        #[cfg(target_arch = "x86_64")]
                        let name = "avx2_fma";
                        #[cfg(target_arch = "aarch64")]
                        let name = "neon";
                        return (run, name);
                    }
                }
                let _ = cpu;
                let run: Run<Self> = match variant {
                    Radix5Variant::Current => scalar::<Self, 0>,
                    Radix5Variant::CosineFactored => scalar::<Self, 1>,
                    Radix5Variant::Winograd => scalar::<Self, 2>,
                };
                (run, "scalar")
            }
        }
    };
}
precision!(f32, F32, run_f32);
precision!(f64, F64, run_f64);
