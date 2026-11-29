//! Whole-transform measurements. Use scripts/upstream_pipeline.py to record and verify.
#[path = "support/allocations.rs"]
mod allocations;

use fft_research::kernels::{
    Algorithm, Complex as C, ComplexPlan, Cpu, RealPlan,
    coprime_experiment::{CoprimeFilter, CoprimeLayout, CoprimePlan, has_in_place_columns},
    radix5_experiment::{Radix5Float, Radix5Variant},
};
use std::{hint::black_box, time::Instant};

const CPUS: [(Cpu, &str); 2] = [(Cpu::Scalar, "scalar"), (Cpu::Auto, "auto")];
const VARIANTS: [(Radix5Variant, &str); 3] = [
    (Radix5Variant::Current, "generated16"),
    (Radix5Variant::CosineFactored, "cosine12"),
    (Radix5Variant::Winograd, "winograd10"),
];
const CONTROLS: [(Algorithm, &str); 2] = [
    (Algorithm::Newton8, "current"),
    (Algorithm::Classical, "current_classical"),
];

type Run<'a, T> = Box<dyn FnMut(&mut [T]) + 'a>;
struct Method<'a, T> {
    name: String,
    cpu: &'static str,
    heap: usize,
    setup: u128,
    run: Run<'a, T>,
    times: Vec<u128>,
    relative_l2: f64,
    max_abs: f64,
}

fn method<'a, T>(
    name: impl Into<String>,
    cpu: &'static str,
    heap: usize,
    start: Instant,
    run: impl FnMut(&mut [T]) + 'a,
) -> Method<'a, T> {
    let setup = start.elapsed().as_nanos();
    Method {
        name: name.into(),
        cpu,
        heap,
        setup,
        run: Box::new(run),
        times: Vec::new(),
        relative_l2: 0.,
        max_abs: 0.,
    }
}

struct Case {
    trial: usize,
    suite: &'static str,
    n: usize,
    bits: usize,
    direction: &'static str,
}

fn measure<O: Copy + Default>(
    case: Case,
    mut methods: Vec<Method<'_, O>>,
    reference: &[C],
    as_complex: impl Fn(O) -> C,
) {
    let mut out = vec![O::default(); reference.len()];
    let energy: f64 = reference.iter().map(|z| z.re * z.re + z.im * z.im).sum();
    assert!(energy > 0.);
    let rounds = methods.len() * 2;
    for m in &mut methods {
        (m.run)(&mut out);
        let mut squared = 0.;
        for (&a, b) in out.iter().zip(reference) {
            let a = as_complex(a);
            let delta = (a.re - b.re).hypot(a.im - b.im);
            assert!(delta.is_finite());
            m.max_abs = m.max_abs.max(delta);
            squared += delta * delta;
        }
        m.relative_l2 = (squared / energy).sqrt();
        assert!(
            m.relative_l2 < if case.bits == 32 { 1e-6 } else { 1e-13 },
            "{} at N={} relative error {}",
            m.name,
            case.n,
            m.relative_l2
        );
        m.times.reserve_exact(rounds);
        for _ in 0..16 {
            (m.run)(black_box(&mut out));
        }
    }
    let reps = 65536_usize.div_ceil(case.n);
    for round in 0..rounds {
        for offset in 0..methods.len() {
            let index = (offset + round + case.trial) % methods.len();
            let m = &mut methods[index];
            let before = allocations::calls();
            let t = Instant::now();
            for _ in 0..reps {
                (m.run)(black_box(&mut out));
                black_box(&out);
            }
            let ns = t.elapsed().as_nanos();
            assert_eq!(before, allocations::calls());
            m.times.push(ns);
        }
    }
    for m in methods {
        println!(
            "{{\"trial\":{},\"suite\":\"{}\",\"n\":{},\"bits\":{},\"direction\":\"{}\",\"method\":\"{}\",\"cpu\":\"{}\",\"heap_bytes\":{},\"planning_ns\":{},\"allocations\":0,\"checked_outputs\":{},\"relative_l2\":{},\"max_abs\":{},\"reps\":{},\"batches_ns\":{:?}}}",
            case.trial,
            case.suite,
            case.n,
            case.bits,
            case.direction,
            m.name,
            m.cpu,
            m.heap,
            m.setup,
            reference.len(),
            m.relative_l2,
            m.max_abs,
            reps,
            m.times
        );
    }
}

fn signal<T: Radix5Float>(n: usize, seed: usize) -> Vec<C<T>> {
    let mut state = seed as u64 + 1;
    let mut value = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        T::from_f64((state >> 32) as f64 / (1u64 << 31) as f64 - 1.)
    };
    (0..n)
        .map(|_| C {
            re: value(),
            im: value(),
        })
        .collect()
}
fn wide<T: Radix5Float>(z: C<T>) -> C {
    C {
        re: z.re.into(),
        im: z.im.into(),
    }
}

// Independent quadratic DFT. Precomputing each unit root once also avoids large angles.
fn dft(x: &[C], inverse: bool, count: usize) -> Vec<C> {
    let n = x.len();
    let sign = if inverse { 1. } else { -1. };
    let w: Vec<_> = (0..n)
        .map(|i| C::<f64>::cis(sign * std::f64::consts::TAU * i as f64 / n as f64))
        .collect();
    (0..count)
        .map(|k| {
            let mut y = C::default();
            for (j, a) in x.iter().enumerate() {
                let b = w[(j * k) % n];
                y.re += a.re * b.re - a.im * b.im;
                y.im += a.re * b.im + a.im * b.re;
            }
            if inverse {
                y.re /= n as f64;
                y.im /= n as f64;
            }
            y
        })
        .collect()
}

fn complex<T: Precision>(trial: usize, n: usize, inverse: bool) {
    let input = signal::<T>(n, 103 * trial + n);
    let input = input.as_slice();
    let reference = dft(
        &input.iter().copied().map(wide).collect::<Vec<_>>(),
        inverse,
        n,
    );
    let mut methods = Vec::new();
    let factors: &[usize] = match n {
        96 => &[3],
        120 => &[3, 5, 15],
        1008 => &[7, 9, 16],
        _ => &[],
    };
    for (cpu, label) in CPUS {
        let mut add = |name: &str, start, mut p: ComplexPlan<T>| {
            methods.push(method(name, label, p.heap_bytes(), start, move |y| {
                if inverse {
                    p.inverse(black_box(input), y);
                } else {
                    p.forward(black_box(input), y);
                }
            }));
        };
        for (alg, name) in CONTROLS {
            let t = Instant::now();
            add(name, t, ComplexPlan::new(n, alg, cpu).unwrap());
        }
        if n.is_multiple_of(5) {
            for (v, name) in VARIANTS {
                let t = Instant::now();
                add(
                    name,
                    t,
                    ComplexPlan::with_radix5(n, Algorithm::Newton8, cpu, v).unwrap(),
                );
            }
        }
        for &p in factors {
            for (a, b) in [(p, n / p), (n / p, p)] {
                for (layout, suffix) in [
                    (CoprimeLayout::Batched, "batched"),
                    (CoprimeLayout::Compact, "compact"),
                    (CoprimeLayout::InPlaceColumns, "columns"),
                ] {
                    if layout == CoprimeLayout::InPlaceColumns && !has_in_place_columns(a) {
                        continue;
                    }
                    let name = format!("gt_{a}x{b}_{suffix}");
                    let t = Instant::now();
                    let mut plan =
                        CoprimePlan::with_layout(a, b, Algorithm::Newton8, cpu, layout).unwrap();
                    methods.push(method(name, label, plan.heap_bytes(), t, move |y| {
                        if inverse {
                            plan.inverse(black_box(input), y);
                        } else {
                            plan.forward(black_box(input), y);
                        }
                    }));
                }
            }
        }
    }
    measure(
        Case {
            trial,
            suite: "complex",
            n,
            bits: T::BITS,
            direction: direction(inverse),
        },
        methods,
        &reference,
        wide,
    );
}

fn direction(inverse: bool) -> &'static str {
    if inverse { "inverse" } else { "forward" }
}

fn real<T: Precision>(trial: usize, inverse: bool) {
    let n = 960;
    let values = signal::<T>(n, 103 * trial + n + 1);
    let time: Vec<_> = values.iter().map(|z| z.re).collect();
    let mut freq = values[..=n / 2].to_vec();
    freq[0].im = T::default();
    freq[n / 2].im = T::default();
    let (time, freq) = (time.as_slice(), freq.as_slice());
    let case = Case {
        trial,
        suite: "real",
        n,
        bits: T::BITS,
        direction: direction(inverse),
    };
    let mut forward = Vec::new();
    let mut backward = Vec::new();
    for (cpu, label) in CPUS {
        let mut add = |name: &str, t, mut plan: RealPlan<T>| {
            let heap = plan.heap_bytes();
            if inverse {
                backward.push(method(name, label, heap, t, move |y| {
                    plan.inverse(black_box(freq), y)
                }));
            } else {
                forward.push(method(name, label, heap, t, move |y| {
                    plan.forward(black_box(time), y)
                }));
            }
        };
        for (alg, name) in CONTROLS {
            let t = Instant::now();
            add(name, t, RealPlan::new(n, 1, alg, cpu).unwrap());
        }
        for (v, name) in VARIANTS {
            let t = Instant::now();
            add(
                name,
                t,
                RealPlan::with_radix5(n, 1, Algorithm::Newton8, cpu, v).unwrap(),
            );
        }
    }
    if inverse {
        let mut full: Vec<_> = freq.iter().copied().map(wide).collect();
        full.extend(freq[1..n / 2].iter().rev().map(|z| C {
            re: z.re.into(),
            im: -z.im.into(),
        }));
        let reference: Vec<_> = dft(&full, true, n)
            .into_iter()
            .map(|z| C { re: z.re, im: 0. })
            .collect();
        measure(case, backward, &reference, |v| C {
            re: v.into(),
            im: 0.,
        });
    } else {
        let full: Vec<_> = time
            .iter()
            .map(|&v| C {
                re: v.into(),
                im: 0.,
            })
            .collect();
        measure(case, forward, &dft(&full, false, n / 2 + 1), wide);
    }
}

trait Precision: Radix5Float {
    const BITS: usize;
}
impl Precision for f32 {
    const BITS: usize = 32;
}
impl Precision for f64 {
    const BITS: usize = 64;
}

fn mul<T: Radix5Float>(a: C<T>, b: C<T>) -> C<T> {
    C {
        re: a.re * b.re - a.im * b.im,
        im: a.re * b.im + a.im * b.re,
    }
}
fn filter<T: Precision>(trial: usize, a: usize, b: usize) {
    let n = a * b;
    let x = signal::<T>(n, 37 * trial + n);
    let h = signal::<T>(n, 73 * trial + n + 1);
    let x = x.as_slice();
    let reference: Vec<_> = (0..n)
        .map(|k| {
            let mut z = C::default();
            for (j, &v) in x.iter().enumerate() {
                let prod = mul(wide(v), wide(h[(n + k - j) % n]));
                z.re += prod.re;
                z.im += prod.im;
            }
            z
        })
        .collect();
    let mut methods = Vec::new();
    for (cpu, label) in CPUS {
        // Both natural-order controls carry a spectrum plus the prepared response.
        macro_rules! natural {
            ($name:expr, $plan:expr) => {{
                let t = Instant::now();
                let mut plan = $plan;
                let mut response = vec![C::default(); n];
                let mut bins = response.clone();
                plan.forward(&h, &mut response);
                let heap = plan.heap_bytes() + 2 * n * size_of::<C<T>>();
                methods.push(method($name, label, heap, t, move |out| {
                    plan.forward(black_box(x), &mut bins);
                    for (v, &w) in bins.iter_mut().zip(&response) {
                        *v = mul(*v, w);
                    }
                    plan.inverse(&bins, out);
                }));
            }};
        }
        for (alg, name) in CONTROLS {
            natural!(name, ComplexPlan::new(n, alg, cpu).unwrap());
        }
        natural!(
            "gt_natural",
            CoprimePlan::with_layout(a, b, Algorithm::Newton8, cpu, CoprimeLayout::Batched)
                .unwrap()
        );
        for (layout, name) in [
            (CoprimeLayout::Batched, "gt_internal"),
            (CoprimeLayout::InPlaceColumns, "gt_columns"),
        ] {
            let t = Instant::now();
            let mut plan =
                CoprimeFilter::with_layout(a, b, &h, Algorithm::Newton8, cpu, layout).unwrap();
            methods.push(method(name, label, plan.heap_bytes(), t, move |y| {
                plan.apply(black_box(x), y)
            }));
        }
    }
    measure(
        Case {
            trial,
            suite: "filter",
            n,
            bits: T::BITS,
            direction: "circular",
        },
        methods,
        &reference,
        wide,
    );
}

fn study<T: Precision>(trial: usize) {
    for n in [96, 120, 240, 480, 960, 1008] {
        for inv in [false, true] {
            complex::<T>(trial, n, inv);
        }
    }
    for inv in [false, true] {
        real::<T>(trial, inv);
    }
    for (a, b) in [(24, 5), (7, 144)] {
        filter::<T>(trial, a, b);
    }
}
fn main() {
    let trial: usize = std::env::args().nth(1).expect("trial").parse().unwrap();
    if trial.is_multiple_of(2) {
        study::<f32>(trial);
        study::<f64>(trial);
    } else {
        study::<f64>(trial);
        study::<f32>(trial);
    }
}
