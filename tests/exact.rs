use fft_research::{
    FIXED_ROW_LEN, FIXED_ROWS, FixedPlan, MODULUS, classical_in_place, direct,
    inverse_classical_in_place,
};

fn oracle(input: &[u32]) -> Vec<u32> {
    (0..input.len())
        .map(|output_index| {
            let sum: i64 = input
                .iter()
                .enumerate()
                .map(|(input_index, &value)| {
                    let overlap = (input_index & output_index).count_ones() % 2;
                    if overlap == 0 {
                        i64::from(value)
                    } else {
                        -i64::from(value)
                    }
                })
                .sum();
            sum.rem_euclid(i64::from(MODULUS)) as u32
        })
        .collect()
}

fn random_input(n: usize, mut state: u64) -> Vec<u32> {
    (0..n)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % u64::from(MODULUS)) as u32
        })
        .collect()
}

fn check_general(input: &[u32]) {
    let expected = oracle(input);
    let mut actual = vec![0; input.len()];
    direct(input, &mut actual).unwrap();
    assert_eq!(actual, expected, "direct evaluation");
    actual.copy_from_slice(input);
    classical_in_place(&mut actual).unwrap();
    assert_eq!(actual, expected, "classical forward transform");
    inverse_classical_in_place(&mut actual).unwrap();
    assert_eq!(actual, input, "classical inverse transform");
}

fn check_fixed(
    plan: &FixedPlan,
    input: &[u32],
    output: &mut [u32],
    faithful_scratch: &mut [u32],
    compact_scratch: &mut [u32],
    optimized_scratch: &mut [u32],
) {
    let mut expected = input.to_vec();
    for row in expected.as_chunks_mut::<FIXED_ROW_LEN>().0 {
        classical_in_place(row).unwrap();
    }
    for row_index in [0, 127, 128, FIXED_ROWS - 1] {
        let start = row_index * FIXED_ROW_LEN;
        let end = start + FIXED_ROW_LEN;
        assert_eq!(expected[start..end], oracle(&input[start..end]));
    }
    output.fill(MODULUS - 1);
    plan.faithful(input, output, faithful_scratch).unwrap();
    assert_eq!(output, expected, "fixed reference transform");
    let mut restored = vec![0; output.len()];
    plan.faithful_inverse(output, &mut restored, faithful_scratch)
        .unwrap();
    assert_eq!(restored, input, "fixed reference inverse");

    output.fill(MODULUS - 1);
    plan.compact(input, output, compact_scratch).unwrap();
    assert_eq!(output, expected, "fixed compact transform");
    plan.compact_inverse(output, &mut restored, compact_scratch)
        .unwrap();
    assert_eq!(restored, input, "fixed compact inverse");

    output.fill(MODULUS - 1);
    plan.optimized(input, output, optimized_scratch).unwrap();
    assert_eq!(output, expected, "fixed optimized transform");
    plan.optimized_inverse(output, &mut restored, optimized_scratch)
        .unwrap();
    assert_eq!(restored, input, "fixed optimized inverse");
}

#[test]
fn general_wht_matches_signed_sum_and_round_trips() {
    for n in [1, 2, 4, 16, 64, 256] {
        check_general(&vec![0; n]);
        check_general(&vec![MODULUS - 1; n]);
        check_general(&random_input(n, 0x80bc_09ac_7632_5b9d));
        let mut basis = vec![0; n];
        basis[n - 1] = 1;
        check_general(&basis);
    }
}

#[test]
fn fixed_wht_matches_signed_sum_and_round_trips() {
    let plan = FixedPlan::new().unwrap();
    let n = plan.len();
    let mut output = vec![0; n];
    let mut faithful_scratch = vec![MODULUS - 1; plan.faithful_scratch_len()];
    let mut compact_scratch = vec![MODULUS - 1; plan.compact_scratch_len()];
    let mut optimized_scratch = vec![MODULUS - 1; plan.optimized_scratch_len()];
    let mut check = |input: &[u32]| {
        check_fixed(
            &plan,
            input,
            &mut output,
            &mut faithful_scratch,
            &mut compact_scratch,
            &mut optimized_scratch,
        );
    };

    check(&vec![0; n]);
    check(&vec![MODULUS - 1; n]);
    let pattern: Vec<u32> = (0..n)
        .map(|index| match index.count_ones() % 4 {
            0 => 0,
            1 => 1,
            2 => MODULUS - 2,
            _ => MODULUS - 1,
        })
        .collect();
    check(&pattern);
    for seed in [1, 0xc781_00fe_3032_9171, 0xffff_ffff_ffff_ffff] {
        check(&random_input(n, seed));
    }

    // Exercise each basis column twice, in different rows and labels.
    let mut basis = vec![0; n];
    for (row_index, row) in basis
        .as_chunks_mut::<FIXED_ROW_LEN>()
        .0
        .iter_mut()
        .enumerate()
    {
        let value = if row_index < FIXED_ROW_LEN {
            1
        } else {
            MODULUS - 1
        };
        row[row_index % FIXED_ROW_LEN] = value;
    }
    check(&basis);
}

#[test]
fn rejects_noncanonical_and_incompatible_inputs() {
    assert!(classical_in_place(&mut []).is_err());
    assert!(classical_in_place(&mut [0; 3]).is_err());
    assert!(classical_in_place(&mut [MODULUS]).is_err());
    assert!(direct(&[0; 2], &mut [0]).is_err());

    let plan = FixedPlan::new().unwrap();
    let n = plan.len();
    let input = vec![0; n];
    let mut output = vec![0; n];
    let mut scratch = vec![0; plan.faithful_scratch_len()];
    assert!(
        plan.faithful(&input[..n - 1], &mut output, &mut scratch)
            .is_err()
    );
    assert!(plan.faithful(&input, &mut output, &mut []).is_err());
}

fn python_fixture(name: &str) -> Vec<u32> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("results/raw")
        .join(name);
    let bytes = std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
    assert_eq!(bytes.len(), FIXED_ROW_LEN * FIXED_ROWS * 4);
    bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|word| u32::from_le_bytes(*word))
        .collect()
}

#[test]
fn fixed_wht_matches_pinned_python_fixture_in_every_coordinate() {
    let plan = FixedPlan::new().unwrap();
    let input = python_fixture("python-input.u32le");
    let expected = python_fixture("python-output.u32le");
    for (row_index, (source, observed)) in input
        .as_chunks::<FIXED_ROW_LEN>()
        .0
        .iter()
        .zip(expected.as_chunks::<FIXED_ROW_LEN>().0.iter())
        .enumerate()
    {
        assert_eq!(
            observed.as_slice(),
            oracle(source),
            "Python fixture row {row_index}"
        );
    }
    let mut actual = vec![0; plan.len()];
    let mut scratch = vec![0; plan.faithful_scratch_len()];
    plan.faithful(&input, &mut actual, &mut scratch).unwrap();
    assert_eq!(actual, expected, "fixed reference vs Python");
    actual.fill(MODULUS - 1);
    scratch.resize(plan.compact_scratch_len(), MODULUS - 1);
    plan.compact(&input, &mut actual, &mut scratch).unwrap();
    assert_eq!(actual, expected, "fixed compact vs Python");
    actual.fill(MODULUS - 1);
    scratch.resize(plan.optimized_scratch_len(), MODULUS - 1);
    plan.optimized(&input, &mut actual, &mut scratch).unwrap();
    assert_eq!(actual, expected, "fixed optimized vs Python");
}
