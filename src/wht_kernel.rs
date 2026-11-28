//! Exact 256-point transforms in natural order over the project field.
mod fixed;
mod schedule;
use crate::kernels::Cpu;
use crate::{Error, MODULUS, add, sub, validate_residues};
pub use schedule::WhtSchedule;
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum WhtAlgorithm {
    Classical,
    Contracted,
}
const N: usize = 256;
trait Word: Copy {
    const W: usize;
    fn load(x: &[u32]) -> Self;
    fn store(self, x: &mut [u32]);
    fn add(self, b: Self) -> Self;
    fn sub(self, b: Self) -> Self;
}
impl Word for u32 {
    const W: usize = 1;
    #[inline(always)]
    fn load(x: &[u32]) -> Self {
        x[0]
    }
    #[inline(always)]
    fn store(self, x: &mut [u32]) {
        x[0] = self;
    }
    #[inline(always)]
    fn add(self, b: Self) -> Self {
        add(self, b)
    }
    #[inline(always)]
    fn sub(self, b: Self) -> Self {
        sub(self, b)
    }
}
#[cfg(target_arch = "aarch64")]
mod hw {
    use super::*;
    use std::arch::aarch64::*;
    #[derive(Clone, Copy)]
    pub(super) struct Reg(uint32x4_t);
    impl Word for Reg {
        const W: usize = 4;
        #[inline(always)]
        fn load(x: &[u32]) -> Self {
            Self(unsafe { vld1q_u32(x.as_ptr()) })
        }
        #[inline(always)]
        fn store(self, x: &mut [u32]) {
            unsafe { vst1q_u32(x.as_mut_ptr(), self.0) }
        }
        #[inline(always)]
        fn add(self, b: Self) -> Self {
            unsafe {
                let s = vaddq_u32(self.0, b.0);
                Self(vminq_u32(s, vsubq_u32(s, vdupq_n_u32(MODULUS))))
            }
        }
        #[inline(always)]
        fn sub(self, b: Self) -> Self {
            unsafe {
                let d = vsubq_u32(self.0, b.0);
                Self(vminq_u32(d, vaddq_u32(d, vdupq_n_u32(MODULUS))))
            }
        }
    }
}
#[cfg(target_arch = "x86_64")]
mod hw {
    use super::*;
    use std::arch::x86_64::*;
    #[derive(Clone, Copy)]
    pub(super) struct Reg(__m256i);
    impl Word for Reg {
        const W: usize = 8;
        #[inline(always)]
        fn load(x: &[u32]) -> Self {
            Self(unsafe { _mm256_loadu_si256(x.as_ptr().cast()) })
        }
        #[inline(always)]
        fn store(self, x: &mut [u32]) {
            unsafe { _mm256_storeu_si256(x.as_mut_ptr().cast(), self.0) }
        }
        #[inline(always)]
        fn add(self, b: Self) -> Self {
            unsafe {
                let s = _mm256_add_epi32(self.0, b.0);
                Self(_mm256_min_epu32(
                    s,
                    _mm256_sub_epi32(s, _mm256_set1_epi32(MODULUS as i32)),
                ))
            }
        }
        #[inline(always)]
        fn sub(self, b: Self) -> Self {
            unsafe {
                let d = _mm256_sub_epi32(self.0, b.0);
                Self(_mm256_min_epu32(
                    d,
                    _mm256_add_epi32(d, _mm256_set1_epi32(MODULUS as i32)),
                ))
            }
        }
    }
}
type Stage = unsafe fn(&mut [u32]);

#[inline(always)]
fn butterfly_stage<V: Word>(work: &mut [u32], a: usize, b: usize) {
    let w = V::W;
    let work = &mut work[..N * w];
    for start in (0..N).step_by(2 * b) {
        for block in (start..start + b).step_by(2 * a) {
            for j in block..block + a {
                let p = V::load(&work[j * w..]);
                let q = V::load(&work[(j + a) * w..]);
                let r = V::load(&work[(j + b) * w..]);
                let s = V::load(&work[(j + a + b) * w..]);
                let (u, v) = (p.add(q), p.sub(q));
                let (t, h) = (r.add(s), r.sub(s));
                u.add(t).store(&mut work[j * w..]);
                v.add(h).store(&mut work[(j + a) * w..]);
                u.sub(t).store(&mut work[(j + b) * w..]);
                v.sub(h).store(&mut work[(j + a + b) * w..]);
            }
        }
    }
}

#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
unsafe fn native_stage<const A: usize, const B: usize>(work: &mut [u32]) {
    butterfly_stage::<hw::Reg>(work, A, B);
}

fn scalar_stage<const A: usize, const B: usize>(work: &mut [u32]) {
    butterfly_stage::<u32>(work, A, B);
}

// One compiled loop per unordered axis pair, shared by every plan. The high
// axis selects a triangular block and the low axis selects an entry in it.
macro_rules! stages {
    ($f:ident) => {
        [
            $f::<1, 2>,
            $f::<1, 4>,
            $f::<2, 4>,
            $f::<1, 8>,
            $f::<2, 8>,
            $f::<4, 8>,
            $f::<1, 16>,
            $f::<2, 16>,
            $f::<4, 16>,
            $f::<8, 16>,
            $f::<1, 32>,
            $f::<2, 32>,
            $f::<4, 32>,
            $f::<8, 32>,
            $f::<16, 32>,
            $f::<1, 64>,
            $f::<2, 64>,
            $f::<4, 64>,
            $f::<8, 64>,
            $f::<16, 64>,
            $f::<32, 64>,
            $f::<1, 128>,
            $f::<2, 128>,
            $f::<4, 128>,
            $f::<8, 128>,
            $f::<16, 128>,
            $f::<32, 128>,
            $f::<64, 128>,
        ]
    };
}
const SCALAR: [Stage; 28] = stages!(scalar_stage);
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
const NATIVE: [Stage; 28] = stages!(native_stage);

#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
#[inline(always)]
fn vector_groups<const W: usize>(
    input: &[u32],
    output: &mut [u32],
    work: &mut [u32],
    apply: impl Fn(&mut [u32]),
) -> usize {
    let group = N * W;
    for (src, dst) in input
        .chunks_exact(group)
        .zip(output.chunks_exact_mut(group))
    {
        for (i, cell) in work.as_chunks_mut::<W>().0.iter_mut().enumerate() {
            for (k, v) in cell.iter_mut().enumerate() {
                *v = src[k * N + i];
            }
        }
        apply(work);
        for (i, cell) in work.as_chunks::<W>().0.iter().enumerate() {
            for (k, &v) in cell.iter().enumerate() {
                dst[k * N + i] = v;
            }
        }
    }
    input.len() / group * group
}

pub const WHT_SQUARE_LEN: usize = N * N;

pub struct WhtPlan {
    fixed: Option<(WhtAlgorithm, fixed::Run)>,
    schedule: WhtSchedule,
    width: usize,
    table: &'static [Stage; 28],
    native_stages: [Stage; 4],
    scalar_stages: [Stage; 4],
    work: Vec<u32>,
}
impl WhtPlan {
    pub fn new(algorithm: WhtAlgorithm, cpu: Cpu) -> Self {
        let schedule = match algorithm {
            WhtAlgorithm::Classical => WhtSchedule::CLASSICAL,
            WhtAlgorithm::Contracted => WhtSchedule::CONTRACTED,
        };
        let mut plan = Self::with_schedule(schedule, cpu);
        if plan.width > 1 {
            plan.fixed = Some((algorithm, fixed::executor(plan.width)));
        }
        plan
    }

    /// Assemble four axis-specialized stages without timing. This replays
    /// a schedule returned by `tune`. The two named `new` plans retain their
    /// compact loop for complete SIMD groups. All plans use specialized
    /// stages on scalar rows, including incomplete SIMD groups.
    pub fn with_schedule(schedule: WhtSchedule, cpu: Cpu) -> Self {
        let _ = cpu;
        let engine = (1, &SCALAR);
        #[cfg(target_arch = "aarch64")]
        let available = std::arch::is_aarch64_feature_detected!("neon");
        #[cfg(target_arch = "x86_64")]
        let available = is_x86_feature_detected!("avx2");
        #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
        let engine = if cpu == Cpu::Auto && available {
            (hw::Reg::W, &NATIVE)
        } else {
            engine
        };
        let picks = schedule.indices();
        Self {
            fixed: None,
            schedule,
            width: engine.0,
            table: engine.1,
            native_stages: picks.map(|i| engine.1[i]),
            scalar_stages: picks.map(|i| SCALAR[i]),
            work: if engine.0 > 1 {
                vec![0; N * engine.0]
            } else {
                Vec::new()
            },
        }
    }

    fn set_schedule(&mut self, schedule: WhtSchedule) {
        self.schedule = schedule;
        let picks = schedule.indices();
        self.native_stages = picks.map(|i| self.table[i]);
        self.scalar_stages = picks.map(|i| SCALAR[i]);
    }

    pub fn schedule(&self) -> WhtSchedule {
        self.schedule
    }

    pub fn heap_bytes(&self) -> usize {
        size_of_val(self.work.as_slice())
    }

    pub fn transform(&mut self, input: &[u32], output: &mut [u32]) -> Result<(), Error> {
        if !input.len().is_multiple_of(N) || input.len() != output.len() {
            return Err(Error::InvalidLength);
        }
        validate_residues(input)?;
        self.transform_validated(input, output);
        Ok(())
    }

    /// Apply the natural-order length-65,536 WHT to each consecutive square.
    /// The low and high eight bits each use this plan's 256-point schedule.
    /// One square of scratch serves any number of complete transforms.
    pub fn transform_squares(
        &mut self,
        input: &[u32],
        output: &mut [u32],
        scratch: &mut [u32],
    ) -> Result<(), Error> {
        if !input.len().is_multiple_of(WHT_SQUARE_LEN) || output.len() != input.len() {
            return Err(Error::InvalidLength);
        }
        if input.is_empty() {
            return Ok(());
        }
        let tmp = scratch
            .get_mut(..WHT_SQUARE_LEN)
            .ok_or(Error::InsufficientScratch)?;
        validate_residues(input)?;
        for (src, dst) in input
            .as_chunks::<WHT_SQUARE_LEN>()
            .0
            .iter()
            .zip(output.as_chunks_mut::<WHT_SQUARE_LEN>().0)
        {
            self.transform_validated(src, tmp);
            transpose(tmp, dst);
            self.transform_validated(dst, tmp);
            transpose(tmp, dst);
        }
        Ok(())
    }

    fn transform_validated(&mut self, input: &[u32], output: &mut [u32]) {
        let end = if let Some((algorithm, run)) = self.fixed {
            fixed::full_groups(algorithm, run, self.width, input, output, &mut self.work)
        } else if self.width == 1 {
            0
        } else {
            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            {
                vector_groups::<{ hw::Reg::W }>(input, output, &mut self.work, |work| {
                    for stage in self.native_stages {
                        // The plan selected the matching target-specific table.
                        unsafe { stage(work) }
                    }
                })
            }
            #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
            unreachable!("only SIMD plans have multiple lanes")
        };
        for (src, dst) in input[end..]
            .as_chunks::<N>()
            .0
            .iter()
            .zip(output[end..].as_chunks_mut::<N>().0)
        {
            dst.copy_from_slice(src);
            for stage in self.scalar_stages {
                // The scalar table requires only the baseline ISA.
                unsafe { stage(dst) }
            }
        }
    }
}

fn transpose(input: &[u32], out: &mut [u32]) {
    const TILE: usize = 16;
    for r in (0..N).step_by(TILE) {
        for c in (0..N).step_by(TILE) {
            for col in c..c + TILE {
                for row in r..r + TILE {
                    out[col * N + row] = input[row * N + col];
                }
            }
        }
    }
}
