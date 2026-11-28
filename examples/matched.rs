use fft_research::{FIXED_ROW_LEN, FIXED_ROWS, FixedPlan, MODULUS, classical_in_place, direct};
use std::hint::black_box;
use std::time::{Duration, Instant};

const N: usize = FIXED_ROW_LEN;
const WORDS: usize = FIXED_ROWS * N;

struct Workspace {
    output: Vec<u32>,
    scratch: [u32; N],
}
impl Workspace {
    fn new() -> Self {
        Self {
            output: vec![0; WORDS],
            scratch: [0; N],
        }
    }
}

fn run(input: &[u32], ws: &mut Workspace, plan: Option<&FixedPlan>) {
    let input = black_box(input);
    if let Some(plan) = plan {
        plan.contracted(input, &mut ws.output, &mut ws.scratch)
            .unwrap();
    } else {
        for (source, target) in input
            .as_chunks::<N>()
            .0
            .iter()
            .zip(ws.output.as_chunks_mut::<N>().0)
        {
            ws.scratch.copy_from_slice(source);
            classical_in_place(&mut ws.scratch).unwrap();
            target.copy_from_slice(&ws.scratch);
        }
    }
    black_box(&ws.output);
}

fn oracle(input: &[u32]) -> Vec<u32> {
    let mut output = vec![0; WORDS];
    for (src, dst) in input
        .as_chunks::<N>()
        .0
        .iter()
        .zip(output.as_chunks_mut::<N>().0)
    {
        direct(src, dst).unwrap();
    }
    output
}

fn check(input: &[u32], expected: &[u32], plan: &FixedPlan) {
    let mut ws = Workspace::new();
    for plan in [None, Some(plan)] {
        run(input, &mut ws, plan);
        assert_eq!(ws.output, expected);
    }
}

fn fixture(path: &str) -> Vec<u32> {
    let bytes = std::fs::read(path).unwrap();
    assert_eq!(bytes.len(), WORDS * 4);
    bytes
        .as_chunks::<4>()
        .0
        .iter()
        .copied()
        .map(u32::from_le_bytes)
        .collect()
}

fn measure<const CODED: bool>(input: &[u32]) {
    let setup = || CODED.then(|| FixedPlan::new().unwrap());
    let name = if CODED { "contracted" } else { "classical" };
    let mut reuse = Workspace::new();
    let plan = setup();
    let until = Instant::now() + Duration::from_millis(40);
    while Instant::now() < until {
        run(input, &mut reuse, plan.as_ref());
    }
    for i in 0..31 {
        let start = Instant::now();
        run(input, &mut reuse, plan.as_ref());
        let warm = start.elapsed().as_nanos();
        let fresh_start = Instant::now();
        let mut fresh = Workspace::new();
        let fresh_plan = setup();
        black_box(&fresh.output);
        black_box(&fresh.scratch);
        black_box(&fresh_plan);
        let prepared = Instant::now();
        run(input, &mut fresh, fresh_plan.as_ref());
        let end = Instant::now();
        println!(
            "rust,{name},{i},{warm},{},{}",
            (prepared - fresh_start).as_nanos(),
            (end - fresh_start).as_nanos()
        );
    }
}

fn main() {
    let mode = std::env::args().nth(1).unwrap_or_default();
    assert!(
        matches!(mode.as_str(), "--check" | "--bench"),
        "usage: matched --check|--bench"
    );
    let input = fixture("results/raw/python-input.u32le");
    let expected = fixture("results/raw/python-output.u32le");
    let plan = FixedPlan::new().unwrap();
    assert_eq!(oracle(&input), expected);
    check(&input, &expected, &plan);
    let mut edge = vec![0; WORDS];
    for row in 0..FIXED_ROWS {
        edge[row * N + row % N] = if row < N { 1 } else { MODULUS - 1 };
    }
    check(&edge, &oracle(&edge), &plan);
    edge.fill(MODULUS - 1);
    check(&edge, &oracle(&edge), &plan);
    edge.fill(0);
    check(&edge, &edge, &plan);
    eprintln!("Rust exact checks passed (fixture, basis batches, p-1, zero)");
    if mode == "--bench" {
        measure::<false>(&input);
        measure::<true>(&input);
    }
}
