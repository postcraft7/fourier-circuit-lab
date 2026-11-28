//! Compact fixed loops used by the original two named plans.
use super::*;

#[inline(always)]
fn groups<V: Word>(alg: WhtAlgorithm, input: &[u32], out: &mut [u32], work: &mut [u32]) {
    let w = V::W;
    for (src, dst) in input.chunks_exact(N * w).zip(out.chunks_exact_mut(N * w)) {
        for (i, cell) in work[..N * w].chunks_exact_mut(w).enumerate() {
            for (k, v) in cell.iter_mut().enumerate() {
                *v = src[k * N + i];
            }
        }
        for axis in 0..4 {
            // On the reflected pair, absorb diag(1,1,1,-1) on both sides and
            // swap the middle outputs. The resulting local operator is H2 x H2.
            let (a, b) = match alg {
                WhtAlgorithm::Classical => (1 << (2 * axis), 2 << (2 * axis)),
                WhtAlgorithm::Contracted => (1 << axis, 16 << axis),
            };
            for start in (0..N).step_by(2 * b) {
                for block in (start..start + b).step_by(2 * a) {
                    for j in block..block + a {
                        let ix = [j, j + a, j + b, j + b + a];
                        let [p, q, r, s] = ix.map(|i| V::load(&work[i * w..]));
                        let (u, v) = (p.add(q), p.sub(q));
                        let (t, h) = (r.add(s), r.sub(s));
                        let output = [u.add(t), v.add(h), u.sub(t), v.sub(h)];
                        for (i, z) in ix.into_iter().zip(output) {
                            z.store(&mut work[i * w..]);
                        }
                    }
                }
            }
        }
        for (i, cell) in work[..N * w].chunks_exact(w).enumerate() {
            for (k, &v) in cell.iter().enumerate() {
                dst[k * N + i] = v;
            }
        }
    }
}
pub(super) type Run = unsafe fn(WhtAlgorithm, &[u32], &mut [u32], &mut [u32]);
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
unsafe fn native(a: WhtAlgorithm, i: &[u32], o: &mut [u32], s: &mut [u32]) {
    groups::<hw::Reg>(a, i, o, s);
}

pub(super) fn executor(width: usize) -> Run {
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    if width > 1 {
        return native;
    }
    let _ = width;
    groups::<u32>
}

pub(super) fn full_groups(
    algorithm: WhtAlgorithm,
    run: Run,
    width: usize,
    input: &[u32],
    output: &mut [u32],
    work: &mut [u32],
) -> usize {
    let end = input.len() / (N * width) * (N * width);
    // Only full vectors reach the CPU-detected entry point.
    if end > 0 {
        unsafe { run(algorithm, &input[..end], &mut output[..end], work) };
    }
    end
}
