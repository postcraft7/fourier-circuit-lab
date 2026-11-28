use fft_research::{Error, FIXED_ROW_LEN, FIXED_ROWS, FixedPlan, MODULUS};

const ROWS_PER_LABEL: usize = FIXED_ROWS / 4;

fn row_at(values: &[u32], row: usize) -> &[u32] {
    let offset = row * FIXED_ROW_LEN;
    &values[offset..offset + FIXED_ROW_LEN]
}

fn basis_value(address: usize, frequency: usize, weight: u32) -> u32 {
    if (address & frequency).count_ones().is_multiple_of(2) {
        weight
    } else {
        MODULUS - weight
    }
}

fn direct_coordinate(row: &[u32], frequency: usize) -> u32 {
    let signed_sum = row
        .iter()
        .enumerate()
        .map(|(address, &value)| {
            if (address & frequency).count_ones().is_multiple_of(2) {
                i64::from(value)
            } else {
                -i64::from(value)
            }
        })
        .sum::<i64>();
    signed_sum.rem_euclid(i64::from(MODULUS)) as u32
}

fn fixture(name: &str) -> Vec<u32> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("results/raw")
        .join(name);
    let bytes = std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
    assert_eq!(bytes.len(), FIXED_ROWS * FIXED_ROW_LEN * 4);
    bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|word| u32::from_le_bytes(*word))
        .collect()
}

#[test]
fn contracted_basis_covers_every_address_at_every_row_position() {
    let plan = FixedPlan::new().unwrap();
    let mut output = vec![MODULUS - 1; plan.len()];
    let mut input = vec![0; plan.len()];
    let mut scratch = vec![MODULUS - 1; plan.contracted_scratch_len()];

    // Activate one label at a time. Within that label each row has its own
    // coefficient, so row swaps cannot pass an equality check accidentally.
    for label in 0..4 {
        let active_rows = label * ROWS_PER_LABEL..(label + 1) * ROWS_PER_LABEL;
        for address in 0..FIXED_ROW_LEN {
            for row in active_rows.clone() {
                input[row * FIXED_ROW_LEN + address] = 1 + row as u32;
            }
            plan.contracted(&input, &mut output, &mut scratch).unwrap();
            for row in 0..FIXED_ROWS {
                let matching_label = active_rows.contains(&row);
                for (frequency, &actual) in row_at(&output, row).iter().enumerate() {
                    let expected = if matching_label {
                        basis_value(address, frequency, 1 + row as u32)
                    } else {
                        0
                    };
                    assert_eq!(
                        actual, expected,
                        "active label {label}, input address {address}, output row {row}, frequency {frequency}"
                    );
                }
            }
            for row in active_rows.clone() {
                input[row * FIXED_ROW_LEN + address] = 0;
            }
        }
    }
}

#[test]
fn contracted_singleton_rows_do_not_leak_to_other_rows_or_labels() {
    let plan = FixedPlan::new().unwrap();
    let mut output = vec![MODULUS - 1; plan.len()];
    let mut input = vec![0; plan.len()];
    let mut scratch = vec![MODULUS - 1; plan.contracted_scratch_len()];

    // Each row is isolated in its own batch. Vary the address across the
    // 512 batches so that both the earliest and latest positions are used.
    for source in 0..FIXED_ROWS {
        let address = source % FIXED_ROW_LEN;
        let weight = MODULUS - 1 - source as u32;
        let offset = source * FIXED_ROW_LEN + address;
        input[offset] = weight;
        plan.contracted(&input, &mut output, &mut scratch).unwrap();
        input[offset] = 0;
        for row in 0..FIXED_ROWS {
            for (frequency, &actual) in row_at(&output, row).iter().enumerate() {
                let expected = if row == source {
                    basis_value(address, frequency, weight)
                } else {
                    0
                };
                assert_eq!(
                    actual, expected,
                    "isolated source row {source}, output row {row}, frequency {frequency}"
                );
            }
        }
    }
}

#[test]
fn contracted_matches_dense_fixture_direct_oracle_and_old_route() {
    let plan = FixedPlan::new().unwrap();
    let input = fixture("python-input.u32le");
    let python = fixture("python-output.u32le");
    let mut output = vec![MODULUS - 1; plan.len()];
    let mut scratch = vec![MODULUS - 1; plan.contracted_scratch_len()];
    plan.contracted(&input, &mut output, &mut scratch).unwrap();
    assert_eq!(output, python);
    for row in 0..FIXED_ROWS {
        for (frequency, &actual) in row_at(&output, row).iter().enumerate() {
            assert_eq!(
                actual,
                direct_coordinate(row_at(&input, row), frequency),
                "direct output row {row}, frequency {frequency}"
            );
        }
    }

    let mut old_route = vec![0; plan.len()];
    let mut old_scratch = vec![0; plan.optimized_scratch_len()];
    plan.optimized(&input, &mut old_route, &mut old_scratch)
        .unwrap();
    assert_eq!(output, old_route);

    let mut restored = vec![MODULUS - 1; plan.len()];
    plan.contracted_inverse(&output, &mut restored, &mut scratch)
        .unwrap();
    assert_eq!(restored, input);
}

#[test]
fn contracted_guards_validate_inputs_before_mutating_destination() {
    let plan = FixedPlan::new().unwrap();
    let mut input = vec![0; plan.len()];
    let mut output = vec![MODULUS - 1; plan.len()];
    let mut scratch = vec![0; plan.contracted_scratch_len()];
    let short_len = scratch.len() - 1;
    let input_len = input.len();

    assert!(matches!(
        plan.contracted(&input[..input_len - 1], &mut output, &mut scratch),
        Err(Error::InvalidLength)
    ));
    assert!(matches!(
        plan.contracted_inverse(&input, &mut output[..input_len - 1], &mut scratch),
        Err(Error::InvalidLength)
    ));
    assert!(matches!(
        plan.contracted(&input, &mut output, &mut scratch[..short_len]),
        Err(Error::InsufficientScratch)
    ));
    assert!(matches!(
        plan.contracted_inverse(&input, &mut output, &mut scratch[..short_len]),
        Err(Error::InsufficientScratch)
    ));
    input[input_len - 1] = MODULUS;
    assert!(matches!(
        plan.contracted(&input, &mut output, &mut scratch),
        Err(Error::NoncanonicalInput)
    ));
    assert!(matches!(
        plan.contracted_inverse(&input, &mut output, &mut scratch),
        Err(Error::NoncanonicalInput)
    ));
    assert!(output.iter().all(|&word| word == MODULUS - 1));
}
