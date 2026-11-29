//! Single-threaded real and complex FFTs with reusable numerical storage.
//! Plans reuse all numerical storage. Natural-order forward transforms are
//! unscaled and inverse transforms include normalization.
//!
//! ```
//! use fft_research::kernels::{Algorithm, Complex, Cpu, RealNdPlan};
//! let mut plan = RealNdPlan::<f32>::new(&[16, 25], Algorithm::Newton8, Cpu::Auto)?;
//! let input = vec![1.0; plan.samples_per_volume()];
//! let mut spectrum = vec![Complex::default(); plan.bins_per_volume()];
//! plan.forward(&input, &mut spectrum);
//! assert!((spectrum[0].re - 400.0).abs() < 0.001);
//! # Ok::<(), &'static str>(())
//! ```
#[cfg(all(
    feature = "assembly-audit",
    any(target_arch = "aarch64", target_arch = "x86_64")
))]
mod audit;
#[cfg(all(windows, target_arch = "x86_64"))]
mod blocked;
mod columns;
#[cfg(feature = "upstream-experiments")]
pub mod coprime_experiment;
mod engine;
mod folded;
mod length;
mod mixed_simd;
mod nd;
#[cfg(feature = "upstream-experiments")]
pub mod radix5_experiment;
#[cfg(feature = "upstream-experiments")]
mod radix5_generated;
#[cfg(all(windows, target_arch = "x86_64"))]
mod x86;
pub use nd::{ComplexNdPlan, ComplexPlan, RealNdPlan, SpectrumOrder};
mod real;
mod short_odd;
mod short_real;
mod signal;
pub use real::RealPlan;
pub use signal::{ConvolutionPlan, StftPlan};
mod lanes;
mod leaf;
mod reference_fft;
mod reference_newton;
use leaf::Weights;
pub use reference_fft::{Complex, Fft, Real};
pub use reference_newton::Newton;
use std::f64::consts::TAU;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Variant {
    Reference,
    Fixed,
    Within,
    Across,
    Fused,
}
impl Variant {
    pub fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "v0" => Self::Reference,
            "v1" => Self::Fixed,
            "v2" => Self::Within,
            "v3" => Self::Across,
            "v4" => Self::Fused,
            _ => return None,
        })
    }
}
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Algorithm {
    Classical,
    Newton8,
}
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Cpu {
    Auto,
    Scalar,
}
type ColumnTransform<T> = unsafe fn(&Core<T>, &mut [Complex<T>], usize, &mut [T], bool);
type ColumnExchange<T> =
    unsafe fn(&Core<T>, &[Complex<T>], &mut [Complex<T>], usize, &mut [T], bool);
type RowTransform<T> = unsafe fn(&mut Core<T>, &mut [Complex<T>], bool, Option<&[Complex<T>]>);
type BinPairs<T> = unsafe fn(&mut [Complex<T>], &[Complex<T>], Option<&[Complex<T>]>);
type BinProduct<T> = unsafe fn(&mut [Complex<T>], &[Complex<T>], &[Complex<T>], &[Complex<T>]);
type MixedMerge<T> = unsafe fn(usize, &[Complex<T>], &[Complex<T>], &mut [Complex<T>], bool);
type FoldedInverse<T> = unsafe fn(usize, &[Complex<T>], &mut [T], &[[Complex<T>; 3]]);
type FoldedForward<T> = unsafe fn(usize, &[T], &mut [Complex<T>], &[[Complex<T>; 3]]);
type CoprimeColumns<T> = unsafe fn(usize, usize, Option<&[Complex<T>]>, &mut [Complex<T>], bool);
type CoprimeRows<T> = unsafe fn(usize, Option<&[Complex<T>]>, &mut [Complex<T>], bool);
type OddForward<T> = unsafe fn(usize, &[T], &mut [Complex<T>], &[Complex<T>]);
type OddComplex<T> = unsafe fn(Option<&[Complex<T>]>, &mut [Complex<T>], &[Complex<T>], bool);
type OddInverse<T> = unsafe fn(usize, &[Complex<T>], &mut [T], &[Complex<T>]);
type ShortForward<T> = unsafe fn(usize, &[T], &mut [Complex<T>]);
type ShortInverse<T> = unsafe fn(usize, &[Complex<T>], &mut [T]);
type Reference<T> = (Fft<T>, Option<Box<Newton<8, T>>>);
#[doc(hidden)]
pub struct Dispatch<T: Real> {
    name: &'static str,
    width: usize,
    run: RowTransform<T>,
    run_tiled: RowTransform<T>,
    bin_pairs: BinPairs<T>,
    extra: fn() -> Extra<T>,
    columns: ColumnTransform<T>,
    exchange: ColumnExchange<T>,
    packed: unsafe fn(&Core<T>, &mut [T], bool),
}
struct Extra<T: Real> {
    #[cfg(all(windows, target_arch = "x86_64"))]
    interleaved: RowTransform<T>,
    #[cfg(all(windows, target_arch = "x86_64"))]
    transpose: Option<blocked::Transpose<T>>,
    run_128: RowTransform<T>,
    product: BinProduct<T>,
    mixed: MixedMerge<T>,
    folded: FoldedInverse<T>,
    folded_forward: FoldedForward<T>,
    coprime: CoprimeColumns<T>,
    coprime_rows: CoprimeRows<T>,
    odd_forward: OddForward<T>,
    odd_complex: OddComplex<T>,
    odd_inverse: OddInverse<T>,
    short_forward: ShortForward<T>,
    short_inverse: ShortInverse<T>,
}
pub trait KernelFloat: Real + Into<f64> {
    #[doc(hidden)]
    fn dispatch(cpu: Cpu) -> Dispatch<Self>;
}
macro_rules! precision {
    ($t:ty,$v:ident,$fold:ident,$m:ident,$packed:ident,$pairs:ident,$transpose:expr) => {
        #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
        mod $m {
            use super::*;
            use lanes::arch::$v;
            #[cfg(all(windows, target_arch = "x86_64"))]
            type FoldLane = lanes::arch::$fold;
            #[cfg(not(all(windows, target_arch = "x86_64")))]
            type FoldLane = $v;
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn run(
                core: &mut Core<$t>,
                x: &mut [Complex<$t>],
                inverse: bool,
                source: Option<&[Complex<$t>]>,
            ) {
                engine::run::<$v>(core, x, inverse, source);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn run_tiled(
                core: &mut Core<$t>,
                x: &mut [Complex<$t>],
                inverse: bool,
                source: Option<&[Complex<$t>]>,
            ) {
                engine::run_tiled::<$v, { <$v as lanes::Lane>::WIDTH }>(core, x, inverse, source);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn run_128(
                core: &mut Core<$t>,
                x: &mut [Complex<$t>],
                inverse: bool,
                source: Option<&[Complex<$t>]>,
            ) {
                engine::run_128::<$v, { <$v as lanes::Lane>::WIDTH }>(core, x, inverse, source);
            }
            #[cfg(not(all(windows, target_arch = "x86_64")))]
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn bin_pairs(
                x: &mut [Complex<$t>],
                roots: &[Complex<$t>],
                source: Option<&[Complex<$t>]>,
            ) {
                real::bin_pairs::<$v>(x, roots, source);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn odd_forward(
                n: usize,
                x: &[$t],
                y: &mut [Complex<$t>],
                w: &[Complex<$t>],
            ) {
                short_odd::forward_rows::<$v>(n, x, y, w);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn odd_complex(
                src: Option<&[Complex<$t>]>,
                out: &mut [Complex<$t>],
                w: &[Complex<$t>],
                inv: bool,
            ) {
                short_odd::complex_row::<$v>(src, out, w, inv);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn odd_inverse(
                n: usize,
                y: &[Complex<$t>],
                x: &mut [$t],
                w: &[Complex<$t>],
            ) {
                short_odd::inverse_rows::<$v>(n, y, x, w);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn coprime_rows(
                n: usize,
                src: Option<&[Complex<$t>]>,
                dst: &mut [Complex<$t>],
                inv: bool,
            ) {
                super::columns::coprime_rows::<$v>(n, src, dst, inv);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn coprime(
                n: usize,
                cols: usize,
                src: Option<&[Complex<$t>]>,
                dst: &mut [Complex<$t>],
                inv: bool,
            ) {
                super::columns::coprime::<$v>(n, cols, src, dst, inv);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn folded_forward(
                n: usize,
                x: &[$t],
                y: &mut [Complex<$t>],
                w: &[[Complex<$t>; 3]],
            ) {
                folded::forward_rows::<FoldLane>(n, x, y, w);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn folded(
                n: usize,
                y: &[Complex<$t>],
                x: &mut [$t],
                w: &[[Complex<$t>; 3]],
            ) {
                folded::run::<FoldLane>(n, y, x, w);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn product(
                z: &mut [Complex<$t>],
                roots: &[Complex<$t>],
                x: &[Complex<$t>],
                w: &[Complex<$t>],
            ) {
                real::bin_product::<$v>(z, roots, x, w);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn mixed(
                r: usize,
                x: &[Complex<$t>],
                w: &[Complex<$t>],
                out: &mut [Complex<$t>],
                inv: bool,
            ) {
                mixed_simd::merge::<$v>(r, x, w, out, inv);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn short_forward(n: usize, x: &[$t], y: &mut [Complex<$t>]) {
                short_real::forward::<$v>(n, x, y);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn short_inverse(n: usize, y: &[Complex<$t>], x: &mut [$t]) {
                short_real::inverse::<$v>(n, y, x);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn columns(
                c: &Core<$t>,
                x: &mut [Complex<$t>],
                stride: usize,
                s: &mut [$t],
                inv: bool,
            ) {
                super::columns::transform::<$v>(c, x, stride, s, inv);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn exchange(
                core: &Core<$t>,
                src: &[Complex<$t>],
                dst: &mut [Complex<$t>],
                cols: usize,
                scratch: &mut [$t],
                inverse: bool,
            ) {
                super::columns::exchange::<$v>(core, src, dst, cols, scratch, inverse);
            }
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn packed(core: &Core<$t>, x: &mut [$t], split: bool) {
                engine::packed::<$v>(core, x, split);
            }
        }
        impl KernelFloat for $t {
            fn dispatch(cpu: Cpu) -> Dispatch<Self> {
                let _ = cpu;
                #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
                if cpu == Cpu::Auto {
                    #[cfg(target_arch = "aarch64")]
                    let (available, name) =
                        (std::arch::is_aarch64_feature_detected!("neon"), "neon");
                    #[cfg(target_arch = "x86_64")]
                    let (available, name) = (
                        is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma"),
                        "avx2-fma",
                    );
                    if available {
                        return Dispatch {
                            name,
                            width: <lanes::arch::$v as lanes::Lane>::WIDTH,
                            run: $m::run,
                            run_tiled: $m::run_tiled,
                            #[cfg(not(all(windows, target_arch = "x86_64")))]
                            bin_pairs: $m::bin_pairs,
                            #[cfg(all(windows, target_arch = "x86_64"))]
                            bin_pairs: x86::$pairs,
                            extra: || Extra {
                                #[cfg(all(windows, target_arch = "x86_64"))]
                                interleaved: x86::$packed,
                                #[cfg(all(windows, target_arch = "x86_64"))]
                                transpose: $transpose,
                                run_128: $m::run_128,
                                product: $m::product,
                                mixed: $m::mixed,
                                folded: $m::folded,
                                folded_forward: $m::folded_forward,
                                coprime: $m::coprime,
                                coprime_rows: $m::coprime_rows,
                                odd_forward: $m::odd_forward,
                                odd_complex: $m::odd_complex,
                                odd_inverse: $m::odd_inverse,
                                short_forward: $m::short_forward,
                                short_inverse: $m::short_inverse,
                            },
                            columns: $m::columns,
                            exchange: $m::exchange,
                            packed: $m::packed,
                        };
                    }
                }
                Dispatch {
                    name: "scalar",
                    width: 1,
                    run: engine::run::<lanes::Scalar<Self>>,
                    run_tiled: engine::run::<lanes::Scalar<Self>>,
                    bin_pairs: real::bin_pairs::<lanes::Scalar<Self>>,
                    extra: || Extra {
                        #[cfg(all(windows, target_arch = "x86_64"))]
                        interleaved: engine::run::<lanes::Scalar<Self>>,
                        #[cfg(all(windows, target_arch = "x86_64"))]
                        transpose: None,
                        run_128: engine::run::<lanes::Scalar<Self>>,
                        product: real::bin_product::<lanes::Scalar<Self>>,
                        mixed: mixed_simd::merge::<lanes::Scalar<Self>>,
                        folded: folded::run::<lanes::Scalar<Self>>,
                        folded_forward: folded::forward_rows::<lanes::Scalar<Self>>,
                        coprime: columns::coprime::<lanes::Scalar<Self>>,
                        coprime_rows: columns::coprime_rows::<lanes::Scalar<Self>>,
                        odd_forward: short_odd::forward_rows::<lanes::Scalar<Self>>,
                        odd_inverse: short_odd::inverse_rows::<lanes::Scalar<Self>>,
                        odd_complex: short_odd::complex_row::<lanes::Scalar<Self>>,
                        short_forward: short_real::forward::<lanes::Scalar<Self>>,
                        short_inverse: short_real::inverse::<lanes::Scalar<Self>>,
                    },
                    columns: columns::transform::<lanes::Scalar<Self>>,
                    exchange: columns::exchange::<lanes::Scalar<Self>>,
                    packed: engine::packed::<lanes::Scalar<Self>>,
                }
            }
        }
    };
}
precision!(f32, F32, F32x4, f32_native, single, pairs32, None);
precision!(
    f64,
    F64,
    F64,
    f64_native,
    double,
    pairs64,
    Some(x86::transpose64)
);

// When sixteen branches remain, two radix-4 passes avoid a wide radix-8
// butterfly followed by a separate radix-2 pass on the largest block.
fn use_radix8(n: usize, h: usize) -> bool {
    h <= n / 8 && h != n / 16
}
struct Core<T: Real> {
    algorithm: Algorithm,
    n: usize,
    variant: Variant,
    roots: Vec<Complex<T>>,
    offsets: Vec<usize>,
    work: Vec<Complex<T>>,
    weights: Option<Box<Weights<T>>>,
}
impl<T: Real> Core<T> {
    fn leaf(&self, inverse: bool) -> leaf::Leaf<'_, T> {
        if inverse || self.algorithm == Algorithm::Classical {
            leaf::Leaf::Classical
        } else if self.variant == Variant::Fused {
            leaf::Leaf::Reduced
        } else {
            leaf::Leaf::Triangles(self.weights.as_deref().expect("triangle plan"))
        }
    }
}
pub struct Plan<T: KernelFloat> {
    core: Core<T>,
    dispatch: Dispatch<T>,
    reference: Option<Reference<T>>,
}
impl<T: KernelFloat> Plan<T> {
    pub fn new(n: usize, alg: Algorithm, variant: Variant, cpu: Cpu) -> Result<Self, &'static str> {
        if !n.is_power_of_two() || n < 8 {
            return Err("FFT length must be a power of two of at least eight");
        }
        let hybrid = alg == Algorithm::Newton8;
        let reference = (variant == Variant::Reference)
            .then(|| (Fft::new(n), hybrid.then(|| Box::new(Newton::new()))));
        let stage_major = matches!(variant, Variant::Across | Variant::Fused);
        let mut roots = Vec::new();
        if stage_major && n > 8 {
            roots.resize(n, Complex::default());
            let mut h = 8;
            while h < n {
                let powers: &[usize] = if variant != Variant::Fused || h == 8 {
                    &[1]
                } else if use_radix8(n, h) {
                    &[4, 2, 6, 1, 5, 3, 7]
                } else if h <= n / 4 {
                    &[2, 1, 3]
                } else {
                    &[1]
                };
                let size = (1 + powers.len()) * h;
                // Each contiguous stream rotates one binary-reversed input branch.
                for (&power, stream) in powers.iter().zip(roots[h..size].chunks_exact_mut(h)) {
                    for (j, z) in stream.iter_mut().enumerate() {
                        *z = Complex::cis(-TAU * (power * j) as f64 / size as f64);
                    }
                }
                h = size;
            }
        } else if !stage_major && reference.is_none() {
            roots = (0..n / 2)
                .map(|k| Complex::cis(-TAU * k as f64 / n as f64))
                .collect();
        }
        let mut offsets = Vec::new();
        let mut work = Vec::new();
        if variant == Variant::Fused && n >= 16 {
            offsets = (0..n / 8)
                .map(|i: usize| i.reverse_bits() >> (usize::BITS - (n / 8).ilog2()))
                .collect();
            work.resize(n, Complex::default());
        }
        let weights = (reference.is_none() && hybrid && variant != Variant::Fused)
            .then(|| Box::new(Weights::new()));
        let mut dispatch = T::dispatch(if matches!(variant, Variant::Reference | Variant::Fixed) {
            Cpu::Scalar
        } else {
            cpu
        });
        // Adjacent f32 residues can fill a vector at smaller sizes. From 1,024
        // complex values the selected SIMD kernel completes 128-point tiles.
        if variant == Variant::Fused
            && (n == 128 || n >= 1024 || (size_of::<T>() == 4 && n >= 16 * dispatch.width))
            && dispatch.width > 1
        {
            dispatch.run = if n == 128 {
                (dispatch.extra)().run_128
            } else {
                dispatch.run_tiled
            };
        }
        #[cfg(all(windows, target_arch = "x86_64"))]
        if variant == Variant::Fused && dispatch.width > 1 && n >= 8 * dispatch.width {
            dispatch.run = (dispatch.extra)().interleaved;
        }
        Ok(Self {
            core: Core {
                algorithm: alg,
                n,
                variant,
                roots,
                offsets,
                work,
                weights,
            },
            dispatch,
            reference,
        })
    }
    pub fn backend(&self) -> &'static str {
        self.dispatch.name
    }
    pub fn lanes(&self) -> usize {
        self.dispatch.width
    }
    /// Heap numerical payload. Per-call stack frames are measured independently in the assembly audit.
    pub fn heap_bytes(&self) -> usize {
        let core = &self.core;
        std::mem::size_of_val(core.roots.as_slice())
            + std::mem::size_of_val(core.work.as_slice())
            + std::mem::size_of_val(core.offsets.as_slice())
            + core.weights.as_deref().map_or(0, std::mem::size_of_val)
            + self.reference.as_ref().map_or(0, |(f, l)| {
                std::mem::size_of_val(f.roots.as_slice())
                    + l.as_deref().map_or(0, std::mem::size_of_val)
            })
    }
    /// Natural-order adjacent transforms. The inverse is classical, normalized by 1/N.
    pub fn transform(&mut self, rows: &mut [Complex<T>], inverse: bool) {
        assert!(rows.len().is_multiple_of(self.core.n), "partial FFT row");
        if let Some((fft, leaf)) = &self.reference {
            for row in rows.chunks_exact_mut(self.core.n) {
                if self.core.n == 8
                    && !inverse
                    && let Some(l) = leaf
                {
                    l.apply(row.try_into().unwrap());
                } else {
                    fft.transform(row, inverse, if inverse { None } else { leaf.as_deref() });
                }
            }
        } else {
            // The private table is constructed only after checking the required CPU features.
            unsafe { (self.dispatch.run)(&mut self.core, rows, inverse, None) }
        }
    }
    /// The real-input adapter supplies one read-only row and disjoint output bins.
    fn forward_from(&mut self, source: &[Complex<T>], out: &mut [Complex<T>]) {
        debug_assert_eq!(self.core.variant, Variant::Fused);
        debug_assert_eq!(source.len(), self.core.n);
        debug_assert_eq!(out.len(), self.core.n);
        unsafe { (self.dispatch.run)(&mut self.core, out, false, Some(source)) }
    }
    fn inverse_from(&mut self, source: &[Complex<T>], out: &mut [Complex<T>]) {
        debug_assert_eq!(self.core.variant, Variant::Fused);
        debug_assert_eq!(source.len(), self.core.n);
        debug_assert_eq!(out.len(), self.core.n);
        unsafe { (self.dispatch.run)(&mut self.core, out, true, Some(source)) }
    }
    /// Workspace for column transforms, in scalars. Reuse across calls.
    pub fn column_scratch_len(&self) -> usize {
        2 * self.core.n * self.lanes()
    }
    pub fn transform_columns(
        &self,
        plane: &mut [Complex<T>],
        columns: usize,
        scratch: &mut [T],
        inverse: bool,
    ) {
        assert_eq!(self.core.variant, Variant::Fused);
        assert_eq!(self.core.n.checked_mul(columns), Some(plane.len()));
        assert!(scratch.len() >= self.column_scratch_len());
        unsafe { (self.dispatch.columns)(&self.core, plane, columns, scratch, inverse) }
    }
    /// Position-major real and imaginary lanes, stored in tiles of 8 × SIMD width.
    pub fn pack8(&self, input: &[Complex<T>], packed: &mut [T]) {
        let w = self.lanes();
        assert_eq!(self.core.n, 8);
        assert!(input.len().is_multiple_of(8 * w));
        assert_eq!(packed.len(), 2 * input.len());
        for (rows, tile) in input
            .chunks_exact(8 * w)
            .zip(packed.chunks_exact_mut(16 * w))
        {
            for j in 0..8 {
                for k in 0..w {
                    let z = rows[8 * k + j];
                    tile[(2 * j) * w + k] = z.re;
                    tile[(2 * j + 1) * w + k] = z.im;
                }
            }
        }
    }
    pub fn unpack8(&self, packed: &[T], output: &mut [Complex<T>]) {
        let w = self.lanes();
        assert_eq!(self.core.n, 8);
        assert!(output.len().is_multiple_of(8 * w));
        assert_eq!(packed.len(), 2 * output.len());
        for (rows, tile) in output
            .chunks_exact_mut(8 * w)
            .zip(packed.chunks_exact(16 * w))
        {
            for j in 0..8 {
                for k in 0..w {
                    rows[8 * k + j] = Complex {
                        re: tile[2 * j * w + k],
                        im: tile[(2 * j + 1) * w + k],
                    };
                }
            }
        }
    }
    /// Forward transforms on two whole-batch SoA planes in one slice. The real
    /// plane precedes the imaginary plane. Each contains eight bins of adjacent rows.
    pub fn forward_split8(&self, planes: &mut [T]) {
        assert!(self.core.n == 8 && matches!(self.core.variant, Variant::Across | Variant::Fused));
        assert!(planes.len().is_multiple_of(16));
        unsafe { (self.dispatch.packed)(&self.core, planes, true) }
    }
    pub fn pack_split8(&self, input: &[Complex<T>], planes: &mut [T]) {
        assert_eq!(self.core.n, 8);
        assert!(input.len().is_multiple_of(8));
        assert_eq!(planes.len(), 2 * input.len());
        let rows = input.len() / 8;
        let (re, im) = planes.split_at_mut(input.len());
        for (k, row) in input.as_chunks::<8>().0.iter().enumerate() {
            for (j, z) in row.iter().enumerate() {
                re[j * rows + k] = z.re;
                im[j * rows + k] = z.im;
            }
        }
    }
    pub fn unpack_split8(&self, planes: &[T], output: &mut [Complex<T>]) {
        assert_eq!(self.core.n, 8);
        assert!(output.len().is_multiple_of(8));
        assert_eq!(planes.len(), 2 * output.len());
        let rows = output.len() / 8;
        let (re, im) = planes.split_at(output.len());
        for (k, row) in output.as_chunks_mut::<8>().0.iter_mut().enumerate() {
            for (j, z) in row.iter_mut().enumerate() {
                *z = Complex {
                    re: re[j * rows + k],
                    im: im[j * rows + k],
                };
            }
        }
    }
    pub fn forward_packed8(&self, tiles: &mut [T]) {
        assert!(self.core.n == 8 && matches!(self.core.variant, Variant::Across | Variant::Fused));
        assert!(tiles.len().is_multiple_of(16 * self.lanes()));
        unsafe { (self.dispatch.packed)(&self.core, tiles, false) }
    }
}
