//! Bounded Hermite repair with a genuinely erroneous three-query predictor.
//! Eight independent rows, eight addresses, one lane per shift. The [1, 2]
//! window is chosen for this experiment. This component is separate from the
//! fixed 512-row routing program, whose predictor has no exceptional values.
use fft_research::{MODULUS, classical_in_place, inverse_classical_in_place};

const N: usize = 8;
type Batch = [[u32; N]; N];
type Checks = [[u32; N]; 2];

fn field(x: i64) -> u32 {
    x.rem_euclid(i64::from(MODULUS)) as u32
}

fn sign(index: usize) -> i64 {
    1 - 2 * i64::from(index.count_ones() & 1)
}

fn reciprocal(x: u32) -> u32 {
    assert_ne!(x, 0);
    let mut power = i64::from(x);
    let mut result = 1;
    let mut exponent = MODULUS - 2;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = i64::from(field(result * power));
        }
        power = i64::from(field(power * power));
        exponent >>= 1;
    }
    result as u32
}

// The eigenvalue at frequency t on shift h is sign(h) * (2*d(t,h)-3).
// The ordinary-coordinate query for bit j reads the value at address x xor 2^j.
fn predict(input: &Batch) -> Batch {
    std::array::from_fn(|h| {
        std::array::from_fn(|x| {
            let sum = (0..3)
                .map(|j| sign(h & (1 << j)) * i64::from(input[h][x ^ (1 << j)]))
                .sum::<i64>();
            field(-sign(h) * sum)
        })
    })
}

fn checks(input: &Batch) -> Checks {
    std::array::from_fn(|degree| {
        let mut row = std::array::from_fn(|x| {
            field(
                input
                    .iter()
                    .enumerate()
                    .map(|(h, values)| {
                        (if degree == 0 { 1 } else { h as i64 }) * i64::from(values[x])
                    })
                    .sum(),
            )
        });
        classical_in_place(&mut row).unwrap();
        row
    })
}

fn repair(input: &Batch) -> Batch {
    let predicted = predict(input);
    let original_checks = checks(input);
    let predicted_checks = checks(&predicted);
    let mut lift = [[0; N]; 2];
    let mut target_lift = [[0; N]; 2];
    let half = i64::from(MODULUS.div_ceil(2));
    for t in 0..N {
        let z = sign(t);
        let syndrome: [i64; 2] = std::array::from_fn(|i| {
            i64::from(field(
                i64::from(predicted_checks[i][t]) - z * i64::from(original_checks[i][t]),
            ))
        });
        let a = t as i64;
        let b = (t ^ 7) as i64;
        let inverse_gap = i64::from(reciprocal(field(b - a)));
        // Invert the two checks [e_a + e_b, a*e_a + b*e_b].
        let error_b = i64::from(field(
            i64::from(field(syndrome[1] - a * syndrome[0])) * inverse_gap,
        ));
        let error_a = i64::from(field(syndrome[0] - error_b));
        let weighted = |h: usize, error: i64| {
            let p = sign(h) * (2 * i64::from((h ^ t).count_ones()) - 3);
            let quotient = i64::from(field(-(p + 2 * z) * half));
            i64::from(field(quotient * error))
        };
        let u = weighted(t, error_a);
        let v = weighted(t ^ 7, error_b);
        // Interpolate the constant and linear coefficient of the lifted values.
        let slope = field((v - u) * inverse_gap);
        lift[0][t] = field(u - a * i64::from(slope));
        lift[1][t] = slope;
        for k in 0..2 {
            target_lift[k][t] = field(z * i64::from(lift[k][t]));
        }
    }
    for row in lift.iter_mut().chain(target_lift.iter_mut()) {
        inverse_classical_in_place(row).unwrap();
    }
    let expand = |checks: &Checks| -> Batch {
        std::array::from_fn(|h| {
            std::array::from_fn(|x| {
                field(i64::from(checks[0][x]) + h as i64 * i64::from(checks[1][x]))
            })
        })
    };
    let predicted_lift = predict(&expand(&lift));
    let target_lift = expand(&target_lift);
    let cubed = predict(&predict(&predicted));
    std::array::from_fn(|h| {
        std::array::from_fn(|x| {
            let cubic = field(3 * i64::from(predicted[h][x]) - i64::from(cubed[h][x]));
            field(
                half * i64::from(cubic) - i64::from(predicted_lift[h][x])
                    + i64::from(target_lift[h][x]),
            )
        })
    })
}

fn verify() {
    for t in 0..N {
        let exceptions: Vec<_> = (0..N)
            .filter(|&h| sign(h) * (2 * i64::from((t ^ h).count_ones()) - 3) != sign(t))
            .collect();
        assert_eq!(exceptions.len(), 2);
        assert!(exceptions.contains(&t) && exceptions.contains(&(t ^ 7)));
    }
    for basis in 0..N * N {
        let mut input = [[0; N]; N];
        input[basis / N][basis % N] = MODULUS - 1;
        let expected: Batch = std::array::from_fn(|h| std::array::from_fn(|x| input[h][x ^ 7]));
        assert_ne!(predict(&input), expected);
        assert_eq!(repair(&input), expected);
    }
}

fn main() {
    verify();
    println!(
        "64/64 basis vectors recovered exactly, 2 exceptional shifts at each of 8 frequencies"
    );
}

#[test]
fn repairs_all_basis_vectors() {
    verify();
}
