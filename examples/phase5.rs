//! Individual workers for the Phase 5 crossover experiment.
#[path = "support/allocations.rs"]
mod allocations;
#[path = "support/rss.rs"]
mod rss;
use fft_research::kernels::{
    Algorithm, Complex as C, Cpu, Fft, KernelFloat, Newton, Plan, Variant,
};
use fft_research::{
    FixedPlan, classical_in_place,
    wht_kernel::{WhtAlgorithm, WhtPlan},
};
use std::{hint::black_box, time::Instant};

fn inputs<T: KernelFloat>(len: usize) -> Vec<C<T>> {
    (0..len)
        .map(|i| C {
            re: T::from_f64(((i * 17 % 193) as f64 - 96.) / 128.),
            im: T::from_f64(((i * 31 % 173) as f64 - 86.) / 128.),
        })
        .collect()
}
fn fft<T: KernelFloat>(n: usize, alg: Algorithm, var: Variant, layout: &str) {
    assert!([8, 256, 1024, 2048].contains(&n));
    let rows = if n == 8 { 256 } else { 8 };
    let input = inputs::<T>(n * rows);
    let start = Instant::now();
    let mut p = Plan::new(n, alg, var, Cpu::Auto).unwrap();
    let setup = start.elapsed().as_nanos();
    let mut out = input.clone();
    let mut reference = input.clone();
    let original = Fft::<T>::new(n);
    for row in reference.chunks_exact_mut(n) {
        original.apply(row, false);
    }
    let mut samples = [0u64; 101];
    let mut math = [0u64; 101];
    let mut pack = [0u64; 101];
    let mut unpack = [0u64; 101];
    let mut tile = vec![T::default(); if layout != "aos" { 2 * out.len() } else { 0 }];
    let before = allocations::calls();
    for i in 0..117 {
        out.copy_from_slice(&input);
        let start = Instant::now();
        if layout != "aos" {
            if layout == "soa" {
                p.pack_split8(black_box(&out), black_box(&mut tile));
            } else {
                p.pack8(black_box(&out), black_box(&mut tile));
            }
            let a = Instant::now();
            if layout == "soa" {
                p.forward_split8(black_box(&mut tile));
            } else {
                p.forward_packed8(black_box(&mut tile));
            }
            let b = Instant::now();
            if layout == "soa" {
                p.unpack_split8(black_box(&tile), black_box(&mut out));
            } else {
                p.unpack8(black_box(&tile), black_box(&mut out));
            }
            let end = Instant::now();
            if i >= 16 {
                pack[i - 16] = (a - start).as_nanos() as u64;
                math[i - 16] = (b - a).as_nanos() as u64;
                unpack[i - 16] = (end - b).as_nanos() as u64;
                samples[i - 16] = (end - start).as_nanos() as u64;
            }
        } else {
            p.transform(black_box(&mut out), false);
            black_box(&out);
            if i >= 16 {
                samples[i - 16] = start.elapsed().as_nanos() as u64;
            }
        }
    }
    let alloc = allocations::calls() - before;
    assert_eq!(alloc, 0);
    let (mut norm, mut sq, mut max, mut peak) = (0., 0., 0f64, 0f64);
    for (a, b) in out.iter().zip(&reference) {
        let d = (a.re.into() - b.re.into()).hypot(a.im.into() - b.im.into());
        let r = b.re.into().hypot(b.im.into());
        max = max.max(d);
        peak = peak.max(r);
        sq += d * d;
        norm += r * r;
    }
    let rel = (sq / norm).sqrt();
    let tol = if size_of::<T>() == 4 { 2e-5 } else { 2e-11 };
    assert!(rel <= tol && max <= tol * peak.max(1.));
    let extra = if layout != "aos" {
        format!(r#","kernel_ns":{math:?},"pack_ns":{pack:?},"unpack_ns":{unpack:?}"#)
    } else {
        String::new()
    };
    println!(
        r#"{{"backend":"{}","lanes":{},"rows":{rows},"setup_ns":{setup},"plan_bytes":{},"layout_bytes":{},"rss_bytes":{},"alloc_calls":{alloc},"max_abs":{max},"rel_l2":{rel},"samples_ns":{samples:?}{extra}}}"#,
        p.backend(),
        p.lanes(),
        p.heap_bytes(),
        size_of_val(tile.as_slice()),
        rss::peak()
    );
}
fn toeplitz<T: KernelFloat>() {
    let n = Newton::<8, T>::new();
    let rows = 256;
    let src = inputs::<T>(8 * rows);
    let mut scaled = src.clone();
    let mut upper = scaled.clone();
    let mut out = upper.clone();
    let mut samples = Vec::with_capacity(101);
    for i in 0..117 {
        let t = Instant::now();
        for (x, s) in src
            .as_chunks::<8>()
            .0
            .iter()
            .zip(scaled.as_chunks_mut::<8>().0)
        {
            *s = n.scale(x);
        }
        let a = Instant::now();
        for (x, u) in black_box(&scaled)
            .as_chunks::<8>()
            .0
            .iter()
            .zip(upper.as_chunks_mut::<8>().0)
        {
            *u = n.upper(x);
        }
        let b = Instant::now();
        for (x, o) in black_box(&upper)
            .as_chunks::<8>()
            .0
            .iter()
            .zip(out.as_chunks_mut::<8>().0)
        {
            n.finish(x, o);
        }
        black_box(&out);
        let e = Instant::now();
        if i >= 16 {
            samples.push([(a - t).as_nanos(), (b - a).as_nanos(), (e - b).as_nanos()]);
        }
    }
    println!(r#"{{"rows":{rows},"stages_ns":{samples:?}}}"#);
}
fn words(path: &str) -> Vec<u32> {
    std::fs::read(path)
        .unwrap()
        .as_chunks::<4>()
        .0
        .iter()
        .map(|a| u32::from_le_bytes(*a))
        .collect()
}
fn wht(mode: &str, alg: WhtAlgorithm) {
    let input = words("results/raw/python-input.u32le");
    let expected = words("results/raw/python-output.u32le");
    let start = Instant::now();
    let old = (mode == "v0" && alg == WhtAlgorithm::Contracted).then(|| FixedPlan::new().unwrap());
    let mut fast = (mode != "v0")
        .then(|| WhtPlan::new(alg, if mode == "v1" { Cpu::Scalar } else { Cpu::Auto }));
    let setup = start.elapsed().as_nanos();
    let mut out = vec![0; input.len()];
    let mut scratch = [0; 256];
    let mut ns = [0u64; 101];
    let before = allocations::calls();
    for i in 0..117 {
        let t = Instant::now();
        let input = black_box(input.as_slice());
        if let Some(p) = &mut fast {
            p.transform(input, &mut out).unwrap();
        } else if let Some(p) = &old {
            p.contracted(input, &mut out, &mut scratch).unwrap();
        } else {
            for (row, dst) in input
                .as_chunks::<256>()
                .0
                .iter()
                .zip(out.as_chunks_mut::<256>().0)
            {
                dst.copy_from_slice(row);
                classical_in_place(dst).unwrap();
            }
        }
        black_box(&out);
        if i >= 16 {
            ns[i - 16] = t.elapsed().as_nanos() as u64;
        }
    }
    let calls = allocations::calls() - before;
    assert_eq!(calls, 0);
    assert_eq!(out, expected);
    let bytes = fast.as_ref().map_or_else(
        || {
            if old.is_some() {
                size_of::<FixedPlan>() + 1024
            } else {
                0
            }
        },
        WhtPlan::heap_bytes,
    );
    println!(
        r#"{{"setup_ns":{setup},"samples_ns":{ns:?},"alloc_calls":{calls},"work_plan_bytes":{bytes},"words":{},"rss_bytes":{}}}"#,
        out.len(),
        rss::peak()
    );
}
fn main() {
    let a: Vec<_> = std::env::args().skip(1).collect();
    match a.iter().map(String::as_str).collect::<Vec<_>>().as_slice() {
        ["toeplitz", "32"] => toeplitz::<f32>(),
        ["toeplitz", "64"] => toeplitz::<f64>(),
        [
            "wht",
            v @ ("v0" | "v1" | "v4"),
            alg @ ("classical" | "contracted"),
        ] => wht(
            v,
            if *alg == "classical" {
                WhtAlgorithm::Classical
            } else {
                WhtAlgorithm::Contracted
            },
        ),
        [
            "fft",
            bits @ ("32" | "64"),
            n,
            v,
            alg @ ("radix2" | "newton8"),
            layout @ ("aos" | "packed" | "soa"),
        ] => {
            let n = n.parse().unwrap();
            let v = Variant::parse(v).unwrap();
            let alg = if *alg == "radix2" {
                Algorithm::Classical
            } else {
                Algorithm::Newton8
            };
            if *bits == "32" {
                fft::<f32>(n, alg, v, layout);
            } else {
                fft::<f64>(n, alg, v, layout);
            }
        }
        _ => panic!(
            "expected fft BITS N v0..v4 radix2|newton8 aos|packed|soa, toeplitz BITS, or wht v0|v1|v4 classical|contracted"
        ),
    }
}
