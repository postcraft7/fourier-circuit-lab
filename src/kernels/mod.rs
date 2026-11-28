//! Single-threaded power-of-two complex FFT. Plans reuse all numerical storage.
#[cfg(all(
    feature = "assembly-audit",
    any(target_arch = "aarch64", target_arch = "x86_64")
))]
mod audit;
mod columns;
mod engine;
mod real;
pub use real::RealPlan;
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
type Reference<T> = (Fft<T>, Option<Box<Newton<8, T>>>);
#[doc(hidden)]
pub struct Dispatch<T: Real> {
    name: &'static str,
    width: usize,
    run: unsafe fn(&mut Core<T>, &mut [Complex<T>], bool),
    columns: ColumnTransform<T>,
    packed: unsafe fn(&Core<T>, &mut [T], bool),
}
pub trait KernelFloat: Real + Into<f64> {
    #[doc(hidden)]
    fn dispatch(cpu: Cpu) -> Dispatch<Self>;
}
macro_rules! precision {
    ($t:ty,$v:ident,$m:ident) => {
        #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
        mod $m {
            use super::*;
            use lanes::arch::$v;
            #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
            #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
            pub(super) unsafe fn run(core: &mut Core<$t>, x: &mut [Complex<$t>], inverse: bool) {
                engine::run::<$v>(core, x, inverse);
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
                            columns: $m::columns,
                            packed: $m::packed,
                        };
                    }
                }
                Dispatch {
                    name: "scalar",
                    width: 1,
                    run: engine::run::<lanes::Scalar<Self>>,
                    columns: columns::transform::<lanes::Scalar<Self>>,
                    packed: engine::packed::<lanes::Scalar<Self>>,
                }
            }
        }
    };
}
precision!(f32, F32, f32_native);
precision!(f64, F64, f64_native);

struct Core<T: Real> {
    n: usize,
    variant: Variant,
    roots: Vec<Complex<T>>,
    offsets: Vec<usize>,
    work: Vec<Complex<T>>,
    weights: Option<Box<Weights<T>>>,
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
        if stage_major {
            roots.resize(n, Complex::default());
            let mut h = 8;
            while h < n {
                for (k, z) in roots[h..2 * h].iter_mut().enumerate() {
                    *z = Complex::cis(-TAU * k as f64 / (2 * h) as f64);
                }
                h *= 2;
            }
        } else if reference.is_none() {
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
        let weights = (reference.is_none() && hybrid).then(|| Box::new(Weights::new()));
        let dispatch = T::dispatch(if matches!(variant, Variant::Reference | Variant::Fixed) {
            Cpu::Scalar
        } else {
            cpu
        });
        Ok(Self {
            core: Core {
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
            unsafe { (self.dispatch.run)(&mut self.core, rows, inverse) }
        }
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
