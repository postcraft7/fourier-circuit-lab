use fft_research::kernels::{
    Algorithm, Complex as C, ComplexPlan, Cpu,
    coprime_experiment::{CoprimeLayout, CoprimePlan},
    stage_probe as probe,
};
use std::{hint::black_box, time::Instant};

fn sample(trial: usize, n: usize, cpu: Cpu, cpu_name: &str, gt: bool) {
    let x: Vec<_> = (0..n)
        .map(|j| C {
            re: ((7919 * j + 101 * trial) % 104729) as f64 / 52364. - 1.,
            im: ((3571 * j + 73 * trial) % 104723) as f64 / 52361. - 1.,
        })
        .collect();
    let mut y = vec![C::default(); n];
    let (p, q) = match n {
        120 => (24, 5),
        480 => (15, 32),
        1008 => (7, 144),
        _ => unreachable!(),
    };
    let reps = 4096;
    let input = x.as_slice();
    let mut run: Box<dyn FnMut(&mut [C])> = if gt {
        let mut fft =
            CoprimePlan::with_layout(p, q, Algorithm::Newton8, cpu, CoprimeLayout::Batched)
                .unwrap();
        Box::new(move |out| fft.forward(black_box(input), out))
    } else {
        let mut fft = ComplexPlan::new(n, Algorithm::Newton8, cpu).unwrap();
        Box::new(move |out| fft.forward(black_box(input), out))
    };
    run(&mut y);
    let roots: Vec<_> = (0..n)
        .map(|k| C::<f64>::cis(-std::f64::consts::TAU * k as f64 / n as f64))
        .collect();
    for (k, val) in y.iter().enumerate() {
        let mut expected = C::<f64>::default();
        for (j, z) in x.iter().enumerate() {
            let w = roots[j * k % n];
            expected.re += z.re * w.re - z.im * w.im;
            expected.im += z.re * w.im + z.im * w.re;
        }
        assert!((val.re - expected.re).hypot(val.im - expected.im) < 1e-9);
    }
    for _ in 0..32 {
        run(&mut y);
    }
    probe::begin(n);
    for _ in 0..reps {
        run(black_box(&mut y));
        black_box(&y);
    }
    let raw = probe::totals();
    probe::begin(0);
    for _ in 0..reps {
        let mut t = Instant::now();
        for j in 0..if gt { 5 } else { 2 } {
            t = probe::stamp(j, t);
        }
        black_box(t);
    }
    let empty = probe::totals();
    println!(
        "{{\"trial\":{trial},\"method\":\"{}\",\"cpu\":\"{cpu_name}\",\"n\":{n},\"reps\":{reps},\"checked_bins\":{n},\"stage_ns\":{raw:?},\"empty_stage_ns\":{empty:?}}}",
        if gt { "gt" } else { "current" }
    );
}

fn main() {
    let trial = std::env::args().nth(1).unwrap().parse::<usize>().unwrap();
    let cases: Vec<_> = [120, 480, 1008]
        .into_iter()
        .flat_map(|n| {
            [(Cpu::Auto, "auto"), (Cpu::Scalar, "scalar")]
                .into_iter()
                .flat_map(move |(cpu, name)| [false, true].map(|gt| (n, cpu, name, gt)))
        })
        .collect();
    for i in 0..cases.len() {
        let (n, cpu, label, gt) = cases[(i + 3 * trial) % cases.len()];
        sample(trial, n, cpu, label, gt);
    }
}
