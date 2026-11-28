//! Full Walsh interactions of 8 binary features, with exact signed outputs.
use fft_research::{FIXED_ROWS, FixedPlan, classical_in_place};
use std::hint::black_box;
use std::time::{Duration, Instant};

const N: usize = 256;
const REPEATS: usize = 21;
const SEED: u64 = 20261128;
const MAX_EVENTS: usize = 2048;
type Row = [i32; N];
type Features = [u8; 8];

const fn sign_table() -> [i32; N] {
    let mut table = [1; N];
    let mut i = 0;
    while i < N {
        if ((i & 15) & (i >> 4)).count_ones() & 1 == 1 {
            table[i] = -1;
        }
        i += 1;
    }
    table
}

const PHASE: [i32; N] = sign_table();

fn pack(bits: Features) -> u8 {
    bits.iter()
        .enumerate()
        .map(|(bit, &value)| value << bit)
        .fold(0, |mask, bit| mask | bit)
}

#[inline]
fn butterfly4(a: i32, b: i32, c: i32, d: i32) -> [i32; 4] {
    let (sum0, diff0) = (a + b, a - b);
    let (sum1, diff1) = (c + d, c - d);
    [sum0 + sum1, diff0 + diff1, sum0 - sum1, diff0 - diff1]
}

#[inline]
fn conventional_stage<const BLOCK: usize>(work: &mut Row) {
    for block in work.as_chunks_mut::<BLOCK>().0 {
        let (ab, cd) = block.split_at_mut(BLOCK / 2);
        let (a, b) = ab.split_at_mut(BLOCK / 4);
        let (c, d) = cd.split_at_mut(BLOCK / 4);
        for (((a, b), c), d) in a.iter_mut().zip(b).zip(c).zip(d) {
            [*a, *b, *c, *d] = butterfly4(*a, *b, *c, *d);
        }
    }
}

fn conventional(work: &mut Row, out: &mut Row) {
    conventional_stage::<4>(work);
    conventional_stage::<16>(work);
    conventional_stage::<64>(work);

    let (ab, cd) = work.split_at(N / 2);
    let (a, b) = ab.split_at(N / 4);
    let (c, d) = cd.split_at(N / 4);
    let (ab, cd) = out.split_at_mut(N / 2);
    let (a_out, b_out) = ab.split_at_mut(N / 4);
    let (c_out, d_out) = cd.split_at_mut(N / 4);
    for ((((a, b), c), d), (((a_out, b_out), c_out), d_out)) in a
        .iter()
        .zip(b)
        .zip(c)
        .zip(d)
        .zip(a_out.iter_mut().zip(b_out).zip(c_out).zip(d_out))
    {
        [*a_out, *b_out, *c_out, *d_out] = butterfly4(*a, *b, *c, *d);
    }
}

#[inline]
fn unscaled_pair([a, b, c, d]: [i32; 4]) -> [i32; 4] {
    let sum = (a + b) + (c + d);
    [sum - 2 * d, sum - 2 * c, sum - 2 * b, sum - 2 * a]
}

// 2*T = J-2*R. Four unnormalized pair passes give the factor 16
// required by the standard output, so no final field scaling is needed.
fn contracted(work: &mut Row, out: &mut Row) {
    for axis in 0..3 {
        let low_bit = 1 << axis;
        let high_bit = low_bit << 4;
        for block in work.chunks_exact_mut(2 * high_bit) {
            let (low, high) = block.split_at_mut(high_bit);
            for (low, high) in low
                .chunks_exact_mut(2 * low_bit)
                .zip(high.chunks_exact_mut(2 * low_bit))
            {
                let (a, b) = low.split_at_mut(low_bit);
                let (c, d) = high.split_at_mut(low_bit);
                for (((a, b), c), d) in a.iter_mut().zip(b).zip(c).zip(d) {
                    [*a, *b, *c, *d] = unscaled_pair([*a, *b, *c, *d]);
                }
            }
        }
    }

    // Write the final pair directly in natural output order and sign.
    for high in 0..8 {
        let base = high << 4;
        for low in 0..8 {
            let i = base | low;
            let [a, b, c, d] = unscaled_pair([work[i], work[i | 8], work[i | 128], work[i | 136]]);
            let k = (low << 4) | high;
            out[k] = PHASE[i] * a;
            out[k | 128] = PHASE[i | 8] * b;
            out[k | 8] = PHASE[i | 128] * c;
            out[k | 136] = PHASE[i | 136] * d;
        }
    }
}

fn from_events<const CONTRACTED: bool, E: Copy>(
    events: &[E],
    cell: impl Fn(E) -> usize,
    outputs: &mut [Row],
    per_row: usize,
    work: &mut Row,
) {
    for (row, out) in events.chunks_exact(per_row).zip(outputs) {
        work.fill(0);
        for &event in row {
            let i = cell(event);
            work[i] += if CONTRACTED { PHASE[i] } else { 1 };
        }
        if CONTRACTED {
            contracted(work, out);
        } else {
            conventional(work, out);
        }
    }
}

fn from_histograms<const CONTRACTED: bool>(input: &[Row], outputs: &mut [Row], work: &mut Row) {
    for (input, out) in input.iter().zip(outputs) {
        if CONTRACTED {
            for ((target, &count), &phase) in work.iter_mut().zip(input).zip(&PHASE) {
                *target = count * phase;
            }
            contracted(work, out);
        } else {
            work.copy_from_slice(input);
            conventional(work, out);
        }
    }
}

struct Fixture {
    packed: Vec<u8>,
    unpacked: Vec<Features>,
    histograms: Vec<Row>,
}

fn fixture(per_row: usize) -> Fixture {
    assert!((1..=MAX_EVENTS).contains(&per_row));
    let mut state = SEED;
    let count = FIXED_ROWS * per_row;
    let mut unpacked = Vec::with_capacity(count);
    let mut packed = Vec::with_capacity(count);
    let mut histograms = vec![[0; N]; FIXED_ROWS];
    for row in &mut histograms {
        for _ in 0..per_row {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let mask = state as u8;
            packed.push(mask);
            unpacked.push(std::array::from_fn(|bit| (mask >> bit) & 1));
            row[usize::from(mask)] += 1;
        }
    }
    Fixture {
        packed,
        unpacked,
        histograms,
    }
}

fn check_interactions(f: &Fixture, per_row: usize) {
    let mut out = vec![[0; N]; FIXED_ROWS];
    let mut work = [0; N];
    // Independent oracle consumes individual feature observations, rather
    // than either transform's histogram or packed masks.
    let expected: Vec<Row> = f
        .unpacked
        .chunks_exact(per_row)
        .map(|events| {
            std::array::from_fn(|subset| {
                events
                    .iter()
                    .map(|event| {
                        let selected: u32 = event
                            .iter()
                            .enumerate()
                            .map(|(bit, &value)| u32::from(value) & ((subset >> bit) as u32 & 1))
                            .sum();
                        if selected & 1 == 0 { 1 } else { -1 }
                    })
                    .sum()
            })
        })
        .collect();
    from_histograms::<false>(&f.histograms, &mut out, &mut work);
    assert_eq!(out, expected);
    from_histograms::<true>(&f.histograms, &mut out, &mut work);
    assert_eq!(out, expected);
    from_events::<false, _>(&f.packed, usize::from, &mut out, per_row, &mut work);
    assert_eq!(out, expected);
    from_events::<true, _>(&f.packed, usize::from, &mut out, per_row, &mut work);
    assert_eq!(out, expected);
    from_events::<false, _>(
        &f.unpacked,
        |x| usize::from(pack(x)),
        &mut out,
        per_row,
        &mut work,
    );
    assert_eq!(out, expected);
    from_events::<true, _>(
        &f.unpacked,
        |x| usize::from(pack(x)),
        &mut out,
        per_row,
        &mut work,
    );
    assert_eq!(out, expected);
}

fn dense_fixture(name: &str) -> Vec<u32> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("results/raw")
        .join(name);
    let bytes = std::fs::read(path).unwrap();
    assert_eq!(bytes.len(), FIXED_ROWS * N * 4);
    bytes
        .as_chunks::<4>()
        .0
        .iter()
        .copied()
        .map(u32::from_le_bytes)
        .collect()
}

fn dense_classical(input: &[u32], output: &mut [u32]) {
    for (src, dst) in input
        .as_chunks::<N>()
        .0
        .iter()
        .zip(output.as_chunks_mut::<N>().0)
    {
        dst.copy_from_slice(src);
        classical_in_place(dst).unwrap();
    }
}

fn dense_staged(input: &[u32], output: &mut [u32], work: &mut [u32; N]) {
    for (src, dst) in input
        .as_chunks::<N>()
        .0
        .iter()
        .zip(output.as_chunks_mut::<N>().0)
    {
        work.copy_from_slice(src);
        classical_in_place(work).unwrap();
        dst.copy_from_slice(work);
    }
}

fn check_dense(plan: &FixedPlan, input: &[u32], expected: &[u32]) {
    let mut out = vec![0; input.len()];
    let mut work = [0; N];
    dense_classical(input, &mut out);
    assert_eq!(out, expected);
    dense_staged(input, &mut out, &mut work);
    assert_eq!(out, expected);
    plan.contracted(input, &mut out, &mut work).unwrap();
    assert_eq!(out, expected);
}

fn measure<const K: usize>(
    mode: &str,
    events: usize,
    names: [&str; K],
    mut run: impl FnMut(usize),
) {
    for index in 0..K {
        let until = Instant::now() + Duration::from_millis(30);
        while Instant::now() < until {
            run(index);
        }
    }
    let mut all = [[0_u128; K]; REPEATS];
    for (sample, times) in all.iter_mut().enumerate() {
        // Rotate to avoid always giving one implementation the first run.
        for offset in 0..K {
            let index = (sample + offset) % K;
            let start = Instant::now();
            run(index);
            times[index] = start.elapsed().as_nanos();
        }
    }
    for (index, name) in names.into_iter().enumerate() {
        let raw = all.map(|times| times[index]);
        let mut sorted = raw;
        sorted.sort_unstable();
        let serialized = raw
            .iter()
            .map(u128::to_string)
            .collect::<Vec<_>>()
            .join("|");
        println!(
            "{mode},{events},{FIXED_ROWS},{name},{},{},{},{serialized}",
            sorted[5], sorted[10], sorted[15]
        );
    }
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    assert!(
        args.is_empty() || args == ["--check"],
        "usage: interactions [--check]"
    );
    let check_only = !args.is_empty();
    let plan = FixedPlan::new().unwrap();
    let dense = dense_fixture("python-input.u32le");
    check_dense(&plan, &dense, &dense_fixture("python-output.u32le"));
    // Verify all data sizes and all variants against the oracle before any timing.
    for events in [32, 256, MAX_EVENTS] {
        check_interactions(&fixture(events), events);
    }
    eprintln!("exact checks passed: all 131072 outputs per variant and input size");
    if check_only {
        return;
    }
    println!("input,events_per_row,rows,method,q1_ns,median_ns,q3_ns,samples_ns");
    let mut dense_out = vec![0; dense.len()];
    let mut dense_work = [0; N];
    measure(
        "dense_field",
        0,
        ["classical", "classical_staged", "contracted"],
        |method| {
            let input = black_box(&dense);
            match method {
                0 => dense_classical(input, &mut dense_out),
                1 => dense_staged(input, &mut dense_out, &mut dense_work),
                _ => plan
                    .contracted(input, &mut dense_out, &mut dense_work)
                    .unwrap(),
            }
            black_box(&dense_out);
        },
    );

    let mut out = vec![[0; N]; FIXED_ROWS];
    let mut work = [0; N];
    for events in [32, 256, MAX_EVENTS] {
        let f = fixture(events);
        let methods = ["classical", "contracted"];
        measure("histogram", events, methods, |method| {
            let input = black_box(&f.histograms);
            if method == 0 {
                from_histograms::<false>(input, &mut out, &mut work);
            } else {
                from_histograms::<true>(input, &mut out, &mut work);
            }
            black_box(&out);
        });
        measure("packed_u8", events, methods, |method| {
            let input = black_box(&f.packed);
            if method == 0 {
                from_events::<false, _>(input, usize::from, &mut out, events, &mut work);
            } else {
                from_events::<true, _>(input, usize::from, &mut out, events, &mut work);
            }
            black_box(&out);
        });
        measure("unpacked_8xu8", events, methods, |method| {
            let input = black_box(&f.unpacked);
            let cell = |x| usize::from(pack(x));
            if method == 0 {
                from_events::<false, _>(input, cell, &mut out, events, &mut work);
            } else {
                from_events::<true, _>(input, cell, &mut out, events, &mut work);
            }
            black_box(&out);
        });
        let mut packed = vec![0; f.packed.len()];
        measure("unpacked_8xu8", events, ["pack_only"], |_| {
            for (out, &features) in packed.iter_mut().zip(black_box(&f.unpacked)) {
                *out = pack(features);
            }
            black_box(&packed);
        });
        assert_eq!(packed, f.packed);
    }
}

#[test]
fn all_interaction_paths_match_observations() {
    check_interactions(&fixture(32), 32);
    check_interactions(&fixture(1), 1);
}
