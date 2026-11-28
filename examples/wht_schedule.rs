//! Fresh-process comparison of fixed and tuned schedules. Argument: run number.
use fft_research::{
    MODULUS, classical_in_place,
    kernels::Cpu,
    wht_kernel::{WHT_SQUARE_LEN, WhtAlgorithm, WhtPlan, WhtSchedule},
};
use std::{hint::black_box, time::Instant};

fn fixture(mut state: u32, words: usize) -> Vec<u32> {
    (0..words)
        .map(|i| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            match i % 29 {
                0 => 0,
                1 => MODULUS - 1,
                _ => state % MODULUS,
            }
        })
        .collect()
}

fn main() {
    let run: usize = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "0".to_string())
        .parse()
        .expect("run number");
    let seed = (run as u32).wrapping_mul(7919);
    let cases = [1, 3, 4, 8, 9, 32, 512];
    for i in 0..cases.len() {
        let rows = cases[(i + run) % cases.len()];
        let n = rows * 256;
        let train = fixture(seed ^ 0x7fe2_0091, n);
        let test = fixture(seed ^ 0xd290_7a2c, n);
        let mut expected = test.clone();
        for row in expected.as_chunks_mut::<256>().0 {
            classical_in_place(row).unwrap();
        }
        let mut output = vec![0; n];
        for cpu in if run.is_multiple_of(2) {
            [Cpu::Auto, Cpu::Scalar]
        } else {
            [Cpu::Scalar, Cpu::Auto]
        } {
            let start = Instant::now();
            let tuned = WhtPlan::tune(cpu, &train).unwrap();
            let tune_ns = start.elapsed().as_nanos();
            let mut plans = [
                ("classical", WhtPlan::new(WhtAlgorithm::Classical, cpu)),
                ("contracted", WhtPlan::new(WhtAlgorithm::Contracted, cpu)),
                (
                    "compiled_classical",
                    WhtPlan::with_schedule(WhtSchedule::CLASSICAL, cpu),
                ),
                (
                    "compiled_contracted",
                    WhtPlan::with_schedule(WhtSchedule::CONTRACTED, cpu),
                ),
                ("tuned", tuned),
            ];
            for (_, plan) in &mut plans {
                output.fill(u32::MAX);
                plan.transform(&test, &mut output).unwrap();
                assert_eq!(output, expected);
                for _ in 0..4 {
                    plan.transform(black_box(&test), black_box(&mut output))
                        .unwrap();
                    black_box(&output);
                }
            }
            const ROUNDS: usize = 12;
            let reps = 1024_usize.div_ceil(rows);
            let mut ns = [[0; 5]; ROUNDS];
            for (round, times) in ns.iter_mut().enumerate() {
                for j in 0..plans.len() {
                    let ix = (j + round + run) % plans.len();
                    let plan = &mut plans[ix].1;
                    let start = Instant::now();
                    for _ in 0..reps {
                        plan.transform(black_box(&test), black_box(&mut output))
                            .unwrap();
                        black_box(&output);
                    }
                    times[ix] = start.elapsed().as_nanos();
                }
            }
            for (i, (method, plan)) in plans.into_iter().enumerate() {
                let elapsed_ns = ns.map(|round| round[i]);
                let axes = plan.schedule().axes();
                let tune_ns = if method == "tuned" { tune_ns } else { 0 };
                let os = std::env::consts::OS;
                let arch = std::env::consts::ARCH;
                println!(
                    r#"{{"os":"{os}","arch":"{arch}","run":{run},"rows":{rows},"cpu":"{cpu:?}","method":"{method}","axes":{axes:?},"tune_ns":{tune_ns},"reps":{reps},"elapsed_ns":{elapsed_ns:?}}}"#
                );
            }
        }
    }
    for cpu in [Cpu::Auto, Cpu::Scalar] {
        square(run, cpu, seed);
    }
}

fn square(run: usize, cpu: Cpu, seed: u32) {
    let train = fixture(seed ^ 0x3d2a_df6d, WHT_SQUARE_LEN);
    let test = fixture(seed ^ 0xc353_dcc2, WHT_SQUARE_LEN);
    let mut expected = test.clone();
    classical_in_place(&mut expected).unwrap();
    let mut out = vec![0; WHT_SQUARE_LEN];
    let mut work = vec![0; WHT_SQUARE_LEN];
    let start = Instant::now();
    let tuned = WhtPlan::tune(cpu, &train).unwrap();
    let tune_ns = start.elapsed().as_nanos();
    let mut cases = [
        ("classical_1d", None),
        (
            "classical_square",
            Some(WhtPlan::new(WhtAlgorithm::Classical, cpu)),
        ),
        (
            "contracted_square",
            Some(WhtPlan::new(WhtAlgorithm::Contracted, cpu)),
        ),
        ("tuned_square", Some(tuned)),
    ];
    let mut transform = |plan: &mut Option<WhtPlan>| {
        if let Some(plan) = plan {
            plan.transform_squares(black_box(&test), black_box(&mut out), black_box(&mut work))
                .unwrap();
        } else {
            out.copy_from_slice(black_box(&test));
            classical_in_place(black_box(&mut out)).unwrap();
        }
        black_box(&out);
    };
    const REPS: usize = 4;
    const ROUNDS: usize = 12;
    let mut ns = [[0; 4]; ROUNDS];
    for (round, times) in ns.iter_mut().enumerate() {
        for j in 0..cases.len() {
            let ix = (j + round + run) % cases.len();
            let plan = &mut cases[ix].1;
            transform(plan);
            let start = Instant::now();
            for _ in 0..REPS {
                transform(plan);
            }
            times[ix] = start.elapsed().as_nanos();
        }
    }
    for (i, (method, mut plan)) in cases.into_iter().enumerate() {
        let elapsed_ns = ns.map(|round| round[i]);
        out.fill(u32::MAX);
        let (axes, scratch_bytes) = if let Some(plan) = &mut plan {
            plan.transform_squares(&test, &mut out, &mut work).unwrap();
            (
                plan.schedule().axes().to_vec(),
                size_of_val(work.as_slice()) + plan.heap_bytes(),
            )
        } else {
            out.copy_from_slice(&test);
            classical_in_place(&mut out).unwrap();
            (vec![], 0)
        };
        assert_eq!(out, expected);
        let tune_ns = if method == "tuned_square" { tune_ns } else { 0 };
        let os = std::env::consts::OS;
        let arch = std::env::consts::ARCH;
        println!(
            r#"{{"os":"{os}","arch":"{arch}","run":{run},"n":{WHT_SQUARE_LEN},"cpu":"{cpu:?}","method":"{method}","axes":{axes:?},"tune_ns":{tune_ns},"scratch_bytes":{scratch_bytes},"reps":{REPS},"elapsed_ns":{elapsed_ns:?}}}"#
        );
    }
}
