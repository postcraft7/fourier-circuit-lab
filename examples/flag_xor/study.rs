//! Matched ingestion-to-output timings for two distinct flag-analysis contracts.
use super::*;
use std::{hint::black_box, time::Instant};

pub(super) fn events(seed: u32, len: usize, skew: bool) -> Vec<u8> {
    let mut state = seed;
    (0..len)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            let x = state as u8;
            if skew { 0x30 | (x & 7) } else { x }
        })
        .collect()
}
fn sparse(a: &Histogram, b: &Histogram) -> Result<Counts, Box<dyn Error>> {
    if guarded_pair_count(a, b)? == 0 {
        return Ok([0; N]);
    }
    let support: Vec<_> = b.iter().enumerate().filter(|&(_, v)| *v != 0).collect();
    let mut out = [0; N];
    for (i, &x) in a.iter().enumerate().filter(|&(_, v)| *v != 0) {
        for &(j, &y) in &support {
            out[i ^ j] += (x * y) as u32;
        }
    }
    Ok(out)
}
fn xor(a: &[u8], b: &[u8], method: &str, plan: &FixedPlan) -> Result<Counts, Box<dyn Error>> {
    if method == "pairs" {
        let total = a.len().checked_mul(b.len()).ok_or("pair count overflow")?;
        if total >= MODULUS as usize {
            return Err("pair count >= modulus".into());
        }
        return Ok(direct(a, b));
    }
    let (ah, bh) = (histogram(a), histogram(b));
    match method {
        "support" => sparse(&ah, &bh),
        "wht" => transform_pair(&ah, &bh, None),
        "path_cancellation" => transform_pair(&ah, &bh, Some(plan)),
        _ => unreachable!(),
    }
}

const LOW: usize = 37;
type Selected = [i32; LOW];
struct Signs {
    masks: [u8; LOW],
    table: [[i8; LOW]; N],
}
impl Signs {
    fn new() -> Self {
        let masks: Vec<_> = (0u8..=255).filter(|k| k.count_ones() <= 2).collect();
        let masks: [u8; LOW] = masks.try_into().unwrap();
        let table = std::array::from_fn(|x| {
            masks.map(|k| {
                if ((x as u8) & k).count_ones().is_multiple_of(2) {
                    1
                } else {
                    -1
                }
            })
        });
        Self { masks, table }
    }
    fn direct(&self, events: impl Iterator<Item = u8>) -> Selected {
        let mut sum = [0; LOW];
        for x in events {
            for (s, &sign) in sum.iter_mut().zip(&self.table[x as usize]) {
                *s += i32::from(sign);
            }
        }
        sum
    }
    fn dense(&self, events: impl Iterator<Item = u8>) -> Selected {
        let mut row = [0i32; N];
        for x in events {
            row[x as usize] += 1;
        }
        let mut stride = 1;
        while stride < N {
            for block in row.chunks_exact_mut(2 * stride) {
                let (a, b) = block.split_at_mut(stride);
                for (a, b) in a.iter_mut().zip(b) {
                    (*a, *b) = (*a + *b, *a - *b);
                }
            }
            stride *= 2;
        }
        self.masks.map(|k| row[k as usize])
    }
}
fn pack(f: &[u8; 8]) -> u8 {
    f.iter()
        .enumerate()
        .fold(0, |mask, (j, &v)| mask | (v << j))
}
fn selected_oracle(flags: &[u8], signs: &Signs) -> Selected {
    signs.masks.map(|k| {
        flags
            .iter()
            .map(|&x| {
                let negative = (0..8)
                    .filter(|&j| x & (1 << j) != 0 && k & (1 << j) != 0)
                    .count()
                    % 2
                    == 1;
                if negative { -1 } else { 1 }
            })
            .sum()
    })
}
fn trials<R: Eq>(reference: &R, iterations: usize, mut call: impl FnMut() -> R) -> Vec<u64> {
    assert!(call() == *reference);
    for _ in 0..4 {
        black_box(call());
    }
    (0..21)
        .map(|_| {
            let start = Instant::now();
            for _ in 0..iterations {
                black_box(call());
            }
            start.elapsed().as_nanos() as u64
        })
        .collect()
}
pub(super) fn bench(rotation: usize) -> Result<(), Box<dyn Error>> {
    let start = Instant::now();
    let plan = black_box(FixedPlan::new()?);
    let plan_ns = start.elapsed().as_nanos();
    let start = Instant::now();
    let signs = black_box(Signs::new());
    let signs_ns = start.elapsed().as_nanos();
    println!(
        r#"{{"kind":"setup","plan_ns":{plan_ns},"signs_ns":{signs_ns},"signs_bytes":{},"plan_bytes":{}}}"#,
        size_of_val(&signs),
        size_of_val(&plan)
    );
    for (name, a, b) in [
        ("tiny", A.to_vec(), B.to_vec()),
        ("short_uniform", events(7, 32, false), events(31, 48, false)),
        ("dense", events(7, 1024, false), events(31, 768, false)),
        ("eight_masks", events(7, 1024, true), events(31, 768, true)),
    ] {
        let expected = direct(&a, &b);
        let mut methods = ["pairs", "support", "wht", "path_cancellation"];
        methods.rotate_left(rotation % 4);
        for method in methods {
            let calls = if a.len() > 256 && method == "pairs" {
                1
            } else {
                16
            };
            let times = trials(&expected, calls, || {
                xor(black_box(&a), black_box(&b), method, &plan).unwrap()
            });
            println!(
                r#"{{"kind":"xor256","fixture":"{name}","a":{},"b":{},"support_a":{},"support_b":{},"method":"{method}","iterations":{calls},"ns":{times:?}}}"#,
                a.len(),
                b.len(),
                histogram(&a).iter().filter(|&&v| v != 0).count(),
                histogram(&b).iter().filter(|&&v| v != 0).count()
            );
        }
    }
    for n in [32, 256, 2048] {
        let masks = events(7, n, false);
        let fields: Vec<[u8; 8]> = masks
            .iter()
            .map(|x| std::array::from_fn(|j| (x >> j) & 1))
            .collect();
        let expected = selected_oracle(&masks, &signs);
        let mut packed = vec![0u8; n];
        let mut methods = [
            ("byte", "requested_only"),
            ("byte", "wht_select"),
            ("fields", "requested_only"),
            ("fields", "wht_select"),
            ("fields", "pack_then_wht_select"),
        ];
        methods.rotate_left(rotation % 5);
        for (input, method) in methods {
            let times = trials(&expected, 16, || match (input, method) {
                ("byte", "requested_only") => signs.direct(black_box(&masks).iter().copied()),
                ("byte", "wht_select") => signs.dense(black_box(&masks).iter().copied()),
                ("fields", "requested_only") => signs.direct(black_box(&fields).iter().map(pack)),
                ("fields", "wht_select") => signs.dense(black_box(&fields).iter().map(pack)),
                _ => {
                    for (to, from) in packed.iter_mut().zip(black_box(&fields)) {
                        *to = pack(from);
                    }
                    signs.dense(black_box(&packed).iter().copied())
                }
            });
            println!(
                r#"{{"kind":"selected37","events":{n},"input":"{input}","method":"{method}","iterations":16,"ns":{times:?}}}"#
            );
        }
    }
    Ok(())
}
#[test]
fn active_rows_validate_before_writing_and_keep_legacy_shape() {
    let p = FixedPlan::new().unwrap();
    let mut x = vec![0; 3 * N];
    let mut y = vec![123; 3 * N];
    let mut work = [0; N];
    x[2 * N + 3] = MODULUS;
    assert!(p.contracted_rows(&x, &mut y, &mut work).is_err());
    assert!(y.iter().all(|&v| v == 123));
    x[2 * N + 3] = 42;
    assert!(p.contracted(&x, &mut y, &mut work).is_err());
    assert!(p.contracted_rows(&x[1..], &mut y[1..], &mut work).is_err());
    assert!(p.contracted_rows(&x, &mut y, &mut work[1..]).is_err());
    p.contracted_rows(&[], &mut [], &mut []).unwrap();
    p.contracted_rows(&x, &mut y, &mut work).unwrap();
    let mut reference = x.clone();
    for r in reference.chunks_exact_mut(N) {
        classical_in_place(r).unwrap();
    }
    assert_eq!(y, reference);
    let mut back = vec![0; x.len()];
    p.contracted_rows_inverse(&y, &mut back, &mut work).unwrap();
    assert_eq!(back, x);
}
