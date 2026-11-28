//! Active-cohort XOR convolution using the exact SIMD WHT. Input events are bytes.
use super::*;
use fft_research::{
    kernels::Cpu,
    wht_kernel::{WhtAlgorithm, WhtPlan},
};
use std::{hint::black_box, time::Instant};

type Pair = (Vec<u8>, Vec<u8>);
struct Batch {
    plan: WhtPlan,
    input: Vec<u32>,
    freq: Vec<u32>,
}
impl Batch {
    fn new(cohorts: usize, algorithm: WhtAlgorithm) -> Self {
        Self {
            plan: WhtPlan::new(algorithm, Cpu::Auto),
            input: vec![0; 2 * cohorts * N],
            freq: vec![0; 2 * cohorts * N],
        }
    }
    fn apply(&mut self, pairs: &[Pair], out: &mut [u32]) -> Result<(), Box<dyn Error>> {
        assert_eq!(out.len(), pairs.len() * N);
        assert_eq!(self.input.len(), 2 * out.len());
        for ((a, b), rows) in pairs.iter().zip(self.input.as_chunks_mut::<{ 2 * N }>().0) {
            let (a, b) = (histogram(a), histogram(b));
            if guarded_pair_count(&a, &b)? == 0 {
                rows.fill(0);
                continue;
            }
            // A positive product below p also bounds every input count.
            for (dst, v) in rows.iter_mut().zip(a.into_iter().chain(b)) {
                *dst = v as u32;
            }
        }
        self.plan.transform(&self.input, &mut self.freq)?;
        for (dst, spec) in self.input[..out.len()]
            .as_chunks_mut::<N>()
            .0
            .iter_mut()
            .zip(self.freq.as_chunks::<{ 2 * N }>().0)
        {
            for ((z, a), b) in dst.iter_mut().zip(&spec[..N]).zip(&spec[N..]) {
                *z = product(*a, *b);
            }
        }
        self.plan.transform(&self.input[..out.len()], out)?;
        // 256 divides p-1. Multiplication by -(p-1)/256 is the inverse scaling.
        const INV_N: u32 = MODULUS - (MODULUS - 1) / N as u32;
        for x in out {
            *x = product(*x, INV_N);
        }
        Ok(())
    }
    fn bytes(&self) -> usize {
        self.plan.heap_bytes()
            + size_of_val(self.input.as_slice())
            + size_of_val(self.freq.as_slice())
    }
}
pub(super) fn bench(method: &str, cohorts: usize) -> Result<(), Box<dyn Error>> {
    if !matches!(cohorts, 1 | 4 | 32) || !matches!(method, "reference" | "classical" | "contracted")
    {
        return Err("expected --phase5 reference|classical|contracted 1|4|32".into());
    }
    let pairs: Vec<_> = (0..cohorts as u32)
        .map(|i| {
            (
                study::events(79 + 2 * i, 1024, false),
                study::events(101 + 2 * i, 768, false),
            )
        })
        .collect();
    let oracle: Vec<_> = pairs.iter().flat_map(|(a, b)| direct(a, b)).collect();
    let mut out = vec![0; cohorts * N];
    let start = Instant::now();
    let mut batch = (method != "reference").then(|| {
        Batch::new(
            cohorts,
            if method == "contracted" {
                WhtAlgorithm::Contracted
            } else {
                WhtAlgorithm::Classical
            },
        )
    });
    let setup = start.elapsed().as_nanos();
    let bytes = batch.as_ref().map_or(0, Batch::bytes);
    let mut transform = |out: &mut [u32]| -> Result<(), Box<dyn Error>> {
        if let Some(b) = &mut batch {
            b.apply(black_box(&pairs), out)
        } else {
            for ((a, b), row) in black_box(&pairs).iter().zip(out.as_chunks_mut::<N>().0) {
                row.copy_from_slice(&transform_pair(&histogram(a), &histogram(b), None)?);
            }
            Ok(())
        }
    };
    transform(&mut out)?;
    assert_eq!(out, oracle);
    let mut ns = [0u64; 101];
    let before = super::allocations::calls();
    for i in 0..117 {
        let t = Instant::now();
        transform(black_box(&mut out))?;
        black_box(&out);
        if i >= 16 {
            ns[i - 16] = t.elapsed().as_nanos() as u64;
        }
    }
    let alloc = super::allocations::calls() - before;
    assert_eq!(alloc, 0);
    assert_eq!(out, oracle);
    println!(
        r#"{{"cohorts":{cohorts},"verified_cells":{},"setup_ns":{setup},"work_heap_bytes":{bytes},"alloc_calls":{alloc},"samples_ns":{ns:?}}}"#,
        out.len()
    );
    Ok(())
}
#[test]
fn exact_across_cohorts_with_empty_partner_and_scalar_tail() {
    let pairs = vec![
        (A.to_vec(), B.to_vec()),
        (vec![], B.to_vec()),
        (vec![255, 255, 0], vec![255, 17]),
    ];
    let expected: Vec<_> = pairs.iter().flat_map(|(a, b)| direct(a, b)).collect();
    for alg in [WhtAlgorithm::Classical, WhtAlgorithm::Contracted] {
        let mut out = vec![12; N * pairs.len()];
        Batch::new(pairs.len(), alg)
            .apply(&pairs, &mut out)
            .unwrap();
        assert_eq!(out, expected);
    }
}
