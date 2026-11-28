//! Bounded search for two independent Walsh transforms using rank-one coded axes.
use fft_research::MODULUS;
use std::time::Instant;

const WIDTH: usize = 2;
const ROW_LEN: usize = 4;
const DIMENSION: usize = WIDTH * ROW_LEN;
const AXES: usize = 2;
const MAX_DEPTH: usize = 3;
const PLINES: [[u32; WIDTH]; 6] = [
    [1, MODULUS - 2],
    [1, MODULUS - 1],
    [1, 0],
    [1, 1],
    [1, 2],
    [0, 1],
];
const PROJECTOR_COUNT: usize = PLINES.len() * (PLINES.len() - 1);
const DENSE_COUNT: usize = 4;
const DENSE_SEED: u64 = 0x6e62_7c92_d2b5_09e9;

type Batch = [u32; DIMENSION];
// Columns are the exact images of standard basis vectors.
type Matrix = [Batch; DIMENSION];

#[inline]
fn add(left: u32, right: u32) -> u32 {
    let sum = left + right;
    if sum >= MODULUS { sum - MODULUS } else { sum }
}

#[inline]
fn sub(left: u32, right: u32) -> u32 {
    if left >= right {
        left - right
    } else {
        left + MODULUS - right
    }
}

#[inline]
fn mul(left: u32, right: u32) -> u32 {
    ((u64::from(left) * u64::from(right)) % u64::from(MODULUS)) as u32
}

fn inverse(mut value: u32) -> u32 {
    let mut exponent = MODULUS - 2;
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = mul(result, value);
        }
        value = mul(value, value);
        exponent >>= 1;
    }
    result
}

#[derive(Clone, Copy)]
struct Projector {
    u: [u32; WIDTH],
    v: [u32; WIDTH],
}

fn compile_projectors() -> [Projector; PROJECTOR_COUNT] {
    let mut projectors = [Projector {
        u: [0; WIDTH],
        v: [0; WIDTH],
    }; PROJECTOR_COUNT];
    let mut next = 0;
    for (image, &u) in PLINES.iter().enumerate() {
        for (kernel, &k) in PLINES.iter().enumerate() {
            if image == kernel {
                continue;
            }
            let determinant = sub(mul(u[0], k[1]), mul(u[1], k[0]));
            let normalizer = inverse(determinant);
            let v = [mul(k[1], normalizer), sub(0, mul(k[0], normalizer))];
            projectors[next] = Projector { u, v };
            next += 1;
        }
    }
    projectors
}

#[derive(Clone, Copy)]
struct Move {
    axis: usize,
    image: usize,
    kernel: usize,
}

impl Move {
    fn projector(self, projectors: &[Projector; PROJECTOR_COUNT]) -> Projector {
        let offset = self.kernel - usize::from(self.kernel > self.image);
        projectors[self.image * (PLINES.len() - 1) + offset]
    }
}

// For each address pair (i,j), project its two row columns by v^T,
// calculate the lifted Walsh increment (H-I)c, then spread it by u.
// This uses the factored increment (c1, c0-2c1).
fn apply(values: &mut Batch, axis: usize, projector: Projector) {
    let mask = 1 << axis;
    let [u0, u1] = projector.u;
    let [v0, v1] = projector.v;
    for i in 0..ROW_LEN {
        if i & mask != 0 {
            continue;
        }
        let j = i | mask;
        let [a, b, c, d] = [
            values[i],
            values[j],
            values[ROW_LEN + i],
            values[ROW_LEN + j],
        ];
        let projected_i = add(mul(v0, a), mul(v1, c));
        let projected_j = add(mul(v0, b), mul(v1, d));
        let diff = sub(projected_i, add(projected_j, projected_j));
        values[i] = add(a, mul(u0, projected_j));
        values[j] = add(b, mul(u0, diff));
        values[ROW_LEN + i] = add(c, mul(u1, projected_j));
        values[ROW_LEN + j] = add(d, mul(u1, diff));
    }
}

fn oracle(values: &Batch) -> Batch {
    std::array::from_fn(|address| {
        let row_start = address / ROW_LEN * ROW_LEN;
        let frequency = address % ROW_LEN;
        let mut total = 0_i64;
        for i in 0..ROW_LEN {
            let value = i64::from(values[row_start + i]);
            if (i & frequency).count_ones().is_multiple_of(2) {
                total += value;
            } else {
                total -= value;
            }
        }
        total.rem_euclid(i64::from(MODULUS)) as u32
    })
}

fn conventional(values: &mut Batch) {
    for row in values.as_chunks_mut::<ROW_LEN>().0 {
        for mask in [1, 2] {
            for i in 0..ROW_LEN {
                if i & mask == 0 {
                    let j = i | mask;
                    let (a, b) = (row[i], row[j]);
                    (row[i], row[j]) = (add(a, b), sub(a, b));
                }
            }
        }
    }
}

fn dense_fixtures() -> [Batch; DENSE_COUNT] {
    let mut state = DENSE_SEED;
    std::array::from_fn(|_| {
        std::array::from_fn(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % u64::from(MODULUS)) as u32
        })
    })
}

#[derive(Default)]
struct Search {
    visited: [u64; MAX_DEPTH + 1],
    matches: [u64; MAX_DEPTH + 1],
}

impl Search {
    fn scan(
        &mut self,
        input: &Matrix,
        target: &Matrix,
        projectors: &[Projector; PROJECTOR_COUNT],
        depth: usize,
    ) {
        self.visited[depth] += 1;
        self.matches[depth] += u64::from(input == target);
        if depth == MAX_DEPTH {
            return;
        }
        for axis in 0..AXES {
            for &projector in projectors {
                let mut candidate = *input;
                for column in &mut candidate {
                    apply(column, axis, projector);
                }
                self.scan(&candidate, target, projectors, depth + 1);
            }
        }
    }
}

// Complementary projectors for one axis come from the two opposite
// orderings of that row basis. The second witness interleaves axes,
// and the third changes the basis after finishing the first axis.
const WITNESSES: [(&str, [Move; 4]); 3] = [
    (
        "shear",
        [
            Move {
                axis: 0,
                image: 2,
                kernel: 3,
            },
            Move {
                axis: 0,
                image: 3,
                kernel: 2,
            },
            Move {
                axis: 1,
                image: 2,
                kernel: 3,
            },
            Move {
                axis: 1,
                image: 3,
                kernel: 2,
            },
        ],
    ),
    (
        "interleaved_hadamard_basis",
        [
            Move {
                axis: 0,
                image: 3,
                kernel: 1,
            },
            Move {
                axis: 1,
                image: 3,
                kernel: 1,
            },
            Move {
                axis: 0,
                image: 1,
                kernel: 3,
            },
            Move {
                axis: 1,
                image: 1,
                kernel: 3,
            },
        ],
    ),
    (
        "different_bases",
        [
            Move {
                axis: 0,
                image: 4,
                kernel: 0,
            },
            Move {
                axis: 0,
                image: 0,
                kernel: 4,
            },
            Move {
                axis: 1,
                image: 5,
                kernel: 1,
            },
            Move {
                axis: 1,
                image: 1,
                kernel: 5,
            },
        ],
    ),
];

fn verify_witnesses(identity: &Matrix, target: &Matrix, projectors: &[Projector; PROJECTOR_COUNT]) {
    let dense = dense_fixtures();
    for (name, sequence) in WITNESSES {
        for (input, expected) in identity
            .iter()
            .copied()
            .zip(target.iter().copied())
            .chain(dense.into_iter().map(|input| (input, oracle(&input))))
        {
            let mut actual = input;
            for step in sequence {
                apply(&mut actual, step.axis, step.projector(projectors));
            }
            assert_eq!(actual, expected, "{name}");
        }
    }
}

fn main() {
    let setup_start = Instant::now();
    let projectors = compile_projectors();
    let setup_ns = setup_start.elapsed().as_nanos();
    let mut diagonal = 0;
    for projector in projectors {
        let [u0, u1] = projector.u;
        let [v0, v1] = projector.v;
        assert_eq!(add(mul(v0, u0), mul(v1, u1)), 1);
        diagonal += usize::from(mul(u0, v1) == 0 && mul(u1, v0) == 0);
    }
    assert_eq!(diagonal, 2);

    let identity: Matrix = std::array::from_fn(|i| std::array::from_fn(|j| u32::from(i == j)));
    let target = identity.map(|column| oracle(&column));
    for (input, expected) in identity
        .into_iter()
        .chain(dense_fixtures())
        .map(|x| (x, oracle(&x)))
    {
        let mut actual = input;
        conventional(&mut actual);
        assert_eq!(actual, expected, "classical");
    }

    let mut search = Search::default();
    let search_start = Instant::now();
    search.scan(&identity, &target, &projectors, 0);
    let search_ns = search_start.elapsed().as_nanos();
    let moves = (AXES * PROJECTOR_COUNT) as u64;
    assert_eq!(search.visited, std::array::from_fn(|i| moves.pow(i as u32)));
    assert_eq!(search.matches, [0; MAX_DEPTH + 1]);

    let witness_start = Instant::now();
    verify_witnesses(&identity, &target, &projectors);
    let witness_ns = witness_start.elapsed().as_nanos();

    let edges = search.visited[1..].iter().sum::<u64>();
    let applied_to_vectors = edges * DIMENSION as u64;
    let fibers = applied_to_vectors * (ROW_LEN / 2) as u64;
    let inverse_exponent = MODULUS - 2;
    let inverse_muls = inverse_exponent.ilog2() + 1 + inverse_exponent.count_ones();
    let setup_muls = (4 + inverse_muls as usize) * PROJECTOR_COUNT;
    let setup_subs = 2 * PROJECTOR_COUNT;
    let batch_bytes = std::mem::size_of::<Batch>();
    let matrix_bytes = std::mem::size_of::<Matrix>();
    let setup_bytes = std::mem::size_of_val(&projectors);
    let search_explicit_bytes =
        setup_bytes + (MAX_DEPTH + 2) * matrix_bytes + std::mem::size_of_val(&search);

    println!(
        r#"{{"experiment":"rank_one_projected_walsh_2x4","field":{MODULUS},"A":{AXES},"W":{WIDTH},"f":1,"dimension":{DIMENSION},"max_depth":{MAX_DEPTH},"dense_seed":{DENSE_SEED},"#
    );
    println!(
        r#""projective_representatives":{PLINES:?},"projectors":{PROJECTOR_COUNT},"coordinate_projectors":{diagonal},"moves":{moves},"#
    );
    println!(
        r#""setup":{{"projector_generation_ns":{setup_ns},"field_additions":0,"field_subtractions":{setup_subs},"field_multiplications":{setup_muls},"modular_remainders":{setup_muls},"table_bytes":{setup_bytes}}},"#
    );
    println!(
        r#""search":{{"elapsed_ns":{search_ns},"visited_by_depth":{:?},"matches_by_depth":{:?},"transition_count":{edges},"basis_vector_gate_evaluations":{applied_to_vectors},"paired_fiber_evaluations":{fibers},"field_additions":{},"field_subtractions":{fibers},"field_multiplications":{},"gate_payload_bytes_each_direction":{},"candidate_matrix_copy_bytes_each_direction":{},"explicit_array_and_counter_bytes":{search_explicit_bytes}}},"#,
        search.visited,
        search.matches,
        7 * fibers,
        8 * fibers,
        applied_to_vectors * batch_bytes as u64,
        edges * matrix_bytes as u64,
    );
    println!(
        r#""determinant":{{"one_projected_gate":4,"target":256,"depth_0_through_3":[1,4,16,64]}},"#
    );
    println!(
        r#""forward_cost_per_2x4_batch":{{"classical":{{"axis_calls":4,"field_additions":8,"field_subtractions":8,"field_multiplications":0,"modular_remainders":0,"modular_correction_sites":16,"payload_read_bytes":64,"payload_write_bytes":64,"scratch_array_bytes":0}},"coded_witness":{{"axis_calls":4,"field_additions":56,"field_subtractions":8,"field_multiplications":64,"modular_remainders":64,"modular_correction_sites":64,"projection_and_spread_additions":48,"projection_and_spread_multiplications":64,"increment_additions":8,"increment_subtractions":8,"coefficient_bytes_selected":64,"payload_read_bytes":128,"payload_write_bytes":128,"scratch_array_bytes":0}}}},"#
    );
    println!(
        r#""batch_payload_bytes":{batch_bytes},"witness_validation_ns":{witness_ns},"witnesses":["#
    );
    for (index, (name, sequence)) in WITNESSES.iter().enumerate() {
        if index != 0 {
            println!(",");
        }
        print!(
            r#"{{"name":"{name}","basis_cases":{DIMENSION},"dense_cases":{DENSE_COUNT},"moves":["#
        );
        for (index, step) in sequence.iter().enumerate() {
            if index != 0 {
                print!(",");
            }
            let Projector { u, v } = step.projector(&projectors);
            print!(
                r#"{{"axis":{},"image_direction":{},"kernel_direction":{},"u":{u:?},"v":{v:?}}}"#,
                step.axis, step.image, step.kernel
            );
        }
        print!("]}}");
    }
    println!("]}}");
}
