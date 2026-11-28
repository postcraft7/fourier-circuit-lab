//! Exact cross-pair XOR histogram for two sets of 8-bit flag observations.
use fft_research::{
    FIXED_ROW_LEN, FixedPlan, MODULUS, classical_in_place, inverse_classical_in_place,
};
use std::error::Error;
#[path = "support/allocations.rs"]
mod allocations;
#[path = "flag_xor/phase5.rs"]
mod phase5;
#[path = "flag_xor/study.rs"]
mod study;

const N: usize = FIXED_ROW_LEN;
type Histogram = [u64; N];
type Counts = [u32; N];

fn histogram(flags: &[u8]) -> Histogram {
    let mut counts = [0; N];
    for &flag in flags {
        counts[usize::from(flag)] += 1;
    }
    counts
}

fn guarded_pair_count(a: &Histogram, b: &Histogram) -> Result<u64, &'static str> {
    fn sum(histogram: &Histogram) -> Option<u64> {
        histogram
            .iter()
            .try_fold(0_u64, |total, &count| total.checked_add(count))
    }
    sum(a)
        .zip(sum(b))
        .and_then(|(a, b)| a.checked_mul(b))
        .filter(|&pairs| pairs < u64::from(MODULUS))
        .ok_or("cross-pair count overflow or count >= field modulus")
}

fn product(a: u32, b: u32) -> u32 {
    (u64::from(a) * u64::from(b) % u64::from(MODULUS)) as u32
}

fn transform_pair(
    a: &Histogram,
    b: &Histogram,
    plan: Option<&FixedPlan>,
) -> Result<Counts, Box<dyn Error>> {
    if guarded_pair_count(a, b)? == 0 {
        return Ok([0; N]);
    }
    // Both sums are positive, so the bound on their product also bounds each cell.
    let mut a = a.map(|value| value as u32);
    let mut b = b.map(|value| value as u32);
    if let Some(plan) = plan {
        let mut first = [0; N];
        let mut second = [0; N];
        let mut scratch = [0; N];
        plan.contracted_rows(&a, &mut first, &mut scratch)?;
        plan.contracted_rows(&b, &mut second, &mut scratch)?;
        for (x, y) in first.iter_mut().zip(second) {
            *x = product(*x, y);
        }
        plan.contracted_rows_inverse(&first, &mut a, &mut scratch)?;
    } else {
        classical_in_place(&mut a)?;
        classical_in_place(&mut b)?;
        for (x, y) in a.iter_mut().zip(b) {
            *x = product(*x, y);
        }
        inverse_classical_in_place(&mut a)?;
    }
    Ok(a)
}

fn convolution(a: &Histogram, b: &Histogram, contracted: bool) -> Result<Counts, Box<dyn Error>> {
    let plan = contracted.then(FixedPlan::new).transpose()?;
    transform_pair(a, b, plan.as_ref())
}

fn direct(a: &[u8], b: &[u8]) -> Counts {
    let mut counts = [0; N];
    for &x in a {
        for &y in b {
            counts[usize::from(x ^ y)] += 1;
        }
    }
    counts
}

const A: [u8; 4] = [0x31, 0x31, 0x33, 0x11];
const B: [u8; 5] = [0x31, 0x31, 0x31, 0x33, 0x11];

fn compare(a: &[u8], b: &[u8]) -> Result<Counts, Box<dyn Error>> {
    let (a_hist, b_hist) = (histogram(a), histogram(b));
    guarded_pair_count(&a_hist, &b_hist)?;
    let counted = direct(a, b);
    assert_eq!(convolution(&a_hist, &b_hist, false)?, counted);
    assert_eq!(convolution(&a_hist, &b_hist, true)?, counted);
    Ok(counted)
}

fn main() -> Result<(), Box<dyn Error>> {
    match std::env::args().skip(1).collect::<Vec<_>>().as_slice() {
        [] => {}
        [arg, method, cohorts] if arg == "--phase5" => {
            return phase5::bench(method, cohorts.parse()?);
        }
        [arg] if arg == "--bench" => return study::bench(0),
        [arg, rotation] if arg == "--bench" => return study::bench(rotation.parse()?),
        _ => return Err(
            "usage: flag_xor [--bench [rotation] | --phase5 reference|classical|contracted 1|4|32]"
                .into(),
        ),
    }
    let counts = compare(&A, &B)?;
    let total: u32 = counts.iter().sum();
    println!(r#"{{"pair_count":{total},"verified_cells":{N},"counts":{counts:?}}}"#);
    Ok(())
}

#[test]
fn documented_counts_match_every_cell() {
    let expected = std::array::from_fn(|mask| match mask {
        0 => 8,
        2 | 0x20 => 5,
        0x22 => 2,
        _ => 0,
    });
    assert_eq!(compare(&A, &B).unwrap(), expected);
}

#[test]
fn empty_and_independent_generated_inputs_match() {
    assert_eq!(compare(&[], &B).unwrap(), [0; N]);
    assert_eq!(compare(&A, &[]).unwrap(), [0; N]);
    let state = |mut seed: u32, len| -> Vec<u8> {
        (0..len)
            .map(|_| {
                seed ^= seed << 13;
                seed ^= seed >> 17;
                seed ^= seed << 5;
                seed as u8
            })
            .collect()
    };
    let a = state(7, 241);
    let b = state(31, 137);
    assert_eq!(compare(&a, &b).unwrap().into_iter().sum::<u32>(), 241 * 137);
}

#[test]
fn rejects_wrap_and_accepts_modulus_minus_one() {
    let mut a = [0; N];
    let mut b = [0; N];
    a[0x31] = u64::from(MODULUS) - 1;
    b[0x13] = 1;
    for contracted in [false, true] {
        let expected = std::array::from_fn(|mask| if mask == 0x22 { MODULUS - 1 } else { 0 });
        assert_eq!(convolution(&a, &b, contracted).unwrap(), expected);
    }
    a[0x31] += 1;
    assert!(convolution(&a, &b, false).is_err());
    assert!(convolution(&a, &b, true).is_err());
    a[0x31] = u64::MAX;
    b[0x13] = 2;
    assert!(guarded_pair_count(&a, &b).is_err());
    a[0] = 1;
    assert!(guarded_pair_count(&a, &b).is_err());
}
