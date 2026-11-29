//! Matched current-planner / explicit Good–Thomas experiment.
//! JSONL stdout; run through scripts/upstream_study.py for independent processes.
#[path = "support/allocations.rs"]
mod allocations;

use fft_research::kernels::{
    Algorithm, Complex as C, ComplexPlan, Cpu, KernelFloat,
    coprime_experiment::{CoprimeLayout, CoprimePlan},
};
use std::{hint::black_box, time::Instant};

const WORK: usize = 32768;

// Keep both measured plans inline: the wrapper adds no unequal box indirection.
#[allow(clippy::large_enum_variant)]
enum Plan<T: KernelFloat> {
    Current(ComplexPlan<T>),
    Coprime(CoprimePlan<T>),
}
impl<T: KernelFloat> Plan<T> {
    fn apply(&mut self, x: &[C<T>], y: &mut [C<T>], inverse: bool) {
        match (self, inverse) {
            (Self::Current(p), false) => p.forward(x, y),
            (Self::Current(p), true) => p.inverse(x, y),
            (Self::Coprime(p), false) => p.forward(x, y),
            (Self::Coprime(p), true) => p.inverse(x, y),
        }
    }
    fn heap_bytes(&self) -> usize {
        match self {
            Self::Current(p) => p.heap_bytes(),
            Self::Coprime(p) => p.heap_bytes(),
        }
    }
}

struct Candidate<T: KernelFloat> {
    plan: Plan<T>,
    method: &'static str,
    execution_cpu: &'static str,
    first: usize,
    second: usize,
    layout: &'static str,
    planning_ns: u128,
    output: Vec<C<T>>,
    times: Vec<u128>,
    allocations: usize,
    relative_l2: f64,
    max_abs_direct: f64,
}

fn direct<T: KernelFloat>(x: &[C<T>], k: usize, inverse: bool) -> C {
    let mut z = C::default();
    let sign = if inverse { 1.0 } else { -1.0 };
    for (j, v) in x.iter().enumerate() {
        let a = sign * std::f64::consts::TAU * ((j * k) % x.len()) as f64 / x.len() as f64;
        let (s, c) = a.sin_cos();
        z.re += v.re.into() * c - v.im.into() * s;
        z.im += v.re.into() * s + v.im.into() * c;
    }
    if inverse {
        z.re /= x.len() as f64;
        z.im /= x.len() as f64;
    }
    z
}

fn fingerprint<T: KernelFloat>(x: &[C<T>]) -> u64 {
    x.iter().fold(0u64, |h, z| {
        h.rotate_left(7) ^ z.re.into().to_bits() ^ z.im.into().to_bits().rotate_left(29)
    })
}

fn study<T: KernelFloat>(trial: usize, bits: usize) {
    let shapes: &[(usize, &[usize])] = &[
        (96, &[3]),
        (120, &[3, 5, 15]),
        (240, &[3, 15]),
        (480, &[3, 5, 15]),
        (960, &[3, 5, 15]),
        (1008, &[7, 9, 16]),
        (4800, &[3, 25, 75]),
    ];
    for &(n, firsts) in shapes {
        // Every process uses a different deterministic signal, shared by all methods.
        let x: Vec<_> = (0..n)
            .map(|i| C {
                re: T::from_f64(((i * 7919 + trial * 101 + 17) % 104729) as f64 / 52364. - 1.),
                im: T::from_f64(((i * 3571 + trial * 73 + 29) % 104723) as f64 / 52361. - 1.),
            })
            .collect();
        let before = fingerprint(&x);
        for inverse in [false, true] {
            let checked: Vec<_> = if n <= 1008 {
                (0..n).collect()
            } else {
                (0..32).map(|i| i * (n - 1) / 31).collect()
            };
            let reference: Vec<_> = checked.iter().map(|&k| direct(&x, k, inverse)).collect();
            for (alg, algorithm) in [
                (Algorithm::Classical, "classical"),
                (Algorithm::Newton8, "newton8"),
            ] {
                for (cpu, cpu_name) in [(Cpu::Scalar, "scalar"), (Cpu::Auto, "auto")] {
                    let (other_cpu, other_name) = match cpu {
                        Cpu::Scalar => (Cpu::Auto, "auto"),
                        Cpu::Auto => (Cpu::Scalar, "scalar"),
                    };
                    let mut entries = Vec::with_capacity(2 + 4 * firsts.len());
                    // Keep the same-dispatch baseline first for numerical
                    // continuity. Both dispatch controls participate in the
                    // same timing rotation and the same independent oracle.
                    for (method, dispatch, execution_cpu) in [
                        ("current", cpu, cpu_name),
                        ("current_other_cpu", other_cpu, other_name),
                    ] {
                        let start = Instant::now();
                        let current = ComplexPlan::<T>::new(n, alg, dispatch).unwrap();
                        let planning_ns = start.elapsed().as_nanos();
                        entries.push(Candidate {
                            plan: Plan::Current(current),
                            method,
                            execution_cpu,
                            first: 0,
                            second: 0,
                            layout: "current",
                            planning_ns,
                            output: vec![C::default(); n],
                            times: Vec::new(),
                            allocations: 0,
                            relative_l2: 0.,
                            max_abs_direct: 0.,
                        });
                    }
                    for &p in firsts {
                        for (first, second) in [(p, n / p), (n / p, p)] {
                            for (layout, layout_name) in [
                                (CoprimeLayout::Compact, "compact"),
                                (CoprimeLayout::Batched, "batched"),
                            ] {
                                let start = Instant::now();
                                let plan =
                                    CoprimePlan::<T>::with_layout(first, second, alg, cpu, layout)
                                        .unwrap();
                                let planning_ns = start.elapsed().as_nanos();
                                entries.push(Candidate {
                                    plan: Plan::Coprime(plan),
                                    method: "good_thomas",
                                    execution_cpu: cpu_name,
                                    first,
                                    second,
                                    layout: layout_name,
                                    planning_ns,
                                    output: vec![C::default(); n],
                                    times: Vec::new(),
                                    allocations: 0,
                                    relative_l2: 0.,
                                    max_abs_direct: 0.,
                                });
                            }
                        }
                    }
                    // Two complete rotations place every method in each
                    // timing position exactly twice, including both controls.
                    let rounds = 2 * entries.len();
                    for e in &mut entries {
                        e.times.reserve_exact(rounds);
                    }
                    let mut baseline = vec![C::default(); n];
                    entries[0].plan.apply(&x, &mut baseline, inverse);
                    let energy: f64 = baseline
                        .iter()
                        .map(|z| z.re.into().powi(2) + z.im.into().powi(2))
                        .sum();
                    for e in &mut entries {
                        e.plan.apply(&x, &mut e.output, inverse);
                        let error: f64 = e
                            .output
                            .iter()
                            .zip(&baseline)
                            .map(|(a, b)| {
                                (a.re.into() - b.re.into()).powi(2)
                                    + (a.im.into() - b.im.into()).powi(2)
                            })
                            .sum();
                        e.relative_l2 = (error / energy.max(f64::MIN_POSITIVE)).sqrt();
                        for (&k, expected) in checked.iter().zip(&reference) {
                            let z = e.output[k];
                            let error =
                                (z.re.into() - expected.re).hypot(z.im.into() - expected.im);
                            assert!(error.is_finite());
                            e.max_abs_direct = e.max_abs_direct.max(error);
                        }
                        let scale = if inverse { 1. } else { n as f64 };
                        let tol = if bits == 32 { 3e-6 } else { 5e-13 };
                        assert!(e.relative_l2.is_finite() && e.relative_l2 < tol);
                        assert!(
                            e.max_abs_direct < tol * scale,
                            "direct oracle n={n} factors={}x{} error={}",
                            e.first,
                            e.second,
                            e.max_abs_direct
                        );
                        for _ in 0..24 {
                            e.plan
                                .apply(black_box(&x), black_box(&mut e.output), inverse);
                        }
                    }
                    let reps = WORK.div_ceil(n);
                    for round in 0..rounds {
                        for offset in 0..entries.len() {
                            let index = (offset + round + trial) % entries.len();
                            let e = &mut entries[index];
                            let allocs = allocations::calls();
                            let start = Instant::now();
                            for _ in 0..reps {
                                e.plan
                                    .apply(black_box(&x), black_box(&mut e.output), inverse);
                                black_box(&e.output);
                            }
                            let elapsed = start.elapsed().as_nanos();
                            e.allocations += allocations::calls() - allocs;
                            e.times.push(elapsed);
                        }
                    }
                    assert_eq!(before, fingerprint(&x), "input changed");
                    for e in entries {
                        assert_eq!(e.allocations, 0);
                        let method = e.method;
                        let execution_cpu = e.execution_cpu;
                        let checksum: f64 = e
                            .output
                            .iter()
                            .enumerate()
                            .map(|(i, z)| (1 + i % 13) as f64 * (z.re.into() + z.im.into() * 0.37))
                            .sum();
                        let structural = match &e.plan {
                            Plan::Current(_) => "null".to_string(),
                            Plan::Coprime(p) => {
                                let m = p.metrics();
                                format!(
                                    "{{\"matched_outer_twiddle_sites\":{},\"cross_factor_twiddle_sites\":0,\"permutation_payload_bytes\":{},\"own_workspace_bytes\":{},\"index_bytes\":{},\"child_heap_bytes\":{}}}",
                                    m.matched_outer_twiddle_sites,
                                    m.permutation_payload_bytes,
                                    m.own_workspace_bytes,
                                    m.index_bytes,
                                    m.child_heap_bytes
                                )
                            }
                        };
                        println!(
                            "{{\"suite\":\"coprime\",\"schema\":2,\"trial\":{trial},\"n\":{n},\"bits\":{bits},\"cpu\":\"{cpu_name}\",\"execution_cpu\":\"{execution_cpu}\",\"algorithm\":\"{algorithm}\",\"direction\":\"{}\",\"method\":\"{method}\",\"first\":{},\"second\":{},\"layout\":\"{}\",\"reps\":{reps},\"rounds\":{rounds},\"batches_ns\":{:?},\"planning_ns\":{},\"heap_bytes\":{},\"allocations\":{},\"relative_l2_vs_current\":{},\"max_abs_vs_direct\":{},\"checked_bins\":{},\"checksum\":{checksum},\"structural\":{structural}}}",
                            if inverse { "inverse" } else { "forward" },
                            e.first,
                            e.second,
                            e.layout,
                            e.times,
                            e.planning_ns,
                            e.plan.heap_bytes(),
                            e.allocations,
                            e.relative_l2,
                            e.max_abs_direct,
                            checked.len()
                        );
                    }
                }
            }
        }
    }
}

fn main() {
    let trial = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "0".into())
        .parse()
        .expect("trial index");
    study::<f32>(trial, 32);
    study::<f64>(trial, 64);
}
