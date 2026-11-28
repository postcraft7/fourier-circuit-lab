//! Exact 256-point transforms across independent rows. Work is position-major.
use crate::kernels::Cpu;
use crate::{Error, MODULUS, add, sub, validate_residues};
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
#[inline(always)]
fn phase(i: usize, x: u32) -> u32 {
    if (i & (i >> 4) & 15).count_ones() % 2 == 1 {
        sub(0, x)
    } else {
        x
    }
}
#[inline(always)]
fn groups<V: Word>(alg: WhtAlgorithm, input: &[u32], out: &mut [u32], work: &mut [u32]) {
    let w = V::W;
    for (src, dst) in input.chunks_exact(N * w).zip(out.chunks_exact_mut(N * w)) {
        for (i, cell) in work[..N * w].chunks_exact_mut(w).enumerate() {
            for (k, v) in cell.iter_mut().enumerate() {
                let a = src[k * N + i];
                *v = if alg == WhtAlgorithm::Contracted {
                    phase(i, a)
                } else {
                    a
                };
            }
        }
        if alg == WhtAlgorithm::Classical {
            for axis in 0..8 {
                let a = 1 << axis;
                for start in (0..N).step_by(2 * a) {
                    for j in start..start + a {
                        let lo = V::load(&work[j * w..]);
                        let hi = V::load(&work[(j + a) * w..]);
                        lo.add(hi).store(&mut work[j * w..]);
                        lo.sub(hi).store(&mut work[(j + a) * w..]);
                    }
                }
            }
        } else {
            // Each doubled reflection cancels one factor of the final scalar 16.
            for axis in 0..4 {
                let a = 1 << axis;
                let b = a << 4;
                for start in (0..N).step_by(2 * b) {
                    for block in (start..start + b).step_by(2 * a) {
                        for j in block..block + a {
                            let ix = [j, j + a, j + b, j + b + a];
                            let [p, q, r, s] = ix.map(|i| V::load(&work[i * w..]));
                            let sum = p.add(q).add(r.add(s));
                            for (i, z) in ix.into_iter().zip([s, r, q, p]) {
                                sum.sub(z.add(z)).store(&mut work[i * w..]);
                            }
                        }
                    }
                }
            }
        }
        for (i, cell) in work[..N * w].chunks_exact(w).enumerate() {
            for (k, &v) in cell.iter().enumerate() {
                if alg == WhtAlgorithm::Contracted {
                    dst[k * N + ((i & 15) * 16 + i / 16)] = phase(i, v);
                } else {
                    dst[k * N + i] = v;
                }
            }
        }
    }
}
type Run = unsafe fn(WhtAlgorithm, &[u32], &mut [u32], &mut [u32]);
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
unsafe fn native(a: WhtAlgorithm, i: &[u32], o: &mut [u32], s: &mut [u32]) {
    groups::<hw::Reg>(a, i, o, s);
}
pub struct WhtPlan {
    algorithm: WhtAlgorithm,
    width: usize,
    run: Run,
    work: Vec<u32>,
}
impl WhtPlan {
    pub fn new(algorithm: WhtAlgorithm, cpu: Cpu) -> Self {
        let _ = cpu;
        let mut engine: (usize, Run) = (1, groups::<u32>);
        #[cfg(target_arch = "aarch64")]
        let available = std::arch::is_aarch64_feature_detected!("neon");
        #[cfg(target_arch = "x86_64")]
        let available = is_x86_feature_detected!("avx2");
        #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
        if cpu == Cpu::Auto && available {
            engine = (hw::Reg::W, native);
        }
        Self {
            algorithm,
            width: engine.0,
            run: engine.1,
            work: vec![0; N * engine.0],
        }
    }
    pub fn heap_bytes(&self) -> usize {
        size_of_val(self.work.as_slice())
    }
    pub fn transform(&mut self, input: &[u32], output: &mut [u32]) -> Result<(), Error> {
        if !input.len().is_multiple_of(N) || input.len() != output.len() {
            return Err(Error::InvalidLength);
        }
        validate_residues(input)?;
        let chunk = N * self.width;
        let end = input.len() / chunk * chunk;
        // W-wide groups read/write only complete vectors. Scalar handles remaining rows.
        unsafe {
            (self.run)(
                self.algorithm,
                &input[..end],
                &mut output[..end],
                &mut self.work,
            );
        }
        groups::<u32>(
            self.algorithm,
            &input[end..],
            &mut output[end..],
            &mut self.work,
        );
        Ok(())
    }
}
