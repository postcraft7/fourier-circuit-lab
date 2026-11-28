//! The zero-exception, eight-axis case of binary shared routing.
//!
//! The m=3 sign window [-4, 7] contains the entire count range 0..=3.
//! Its predictor is Q0 Q1 Q2 for every shift. A cyclic pencil places those
//! three commuting operators in the first three lanes and identities in
//! the others. A full circuit of the cycle therefore applies the same
//! product to every independently supplied row.
//!
//! This independently implemented specialization follows the stage graphs
//! in NextFFTlab v0.2.0, cf5de0a83461a0df993ef98908bdf969f246dc2f,
//! binary_template.py, binary_routing.py and compact_template.py.

use crate::{Error, MODULUS, OperationCounts, add, mul, sub, validate_residues};

pub const FIXED_ROW_LEN: usize = 256;
pub const FIXED_ROWS: usize = 512;
const N: usize = FIXED_ROW_LEN;
const LABELS: usize = 4;
const BLOCK_ROWS: usize = FIXED_ROWS / LABELS;
const BLOCK_SIZE: usize = BLOCK_ROWS * N;
const BATCH: usize = FIXED_ROWS * N;
const AUX: usize = 3;
const HALF: u32 = MODULUS.div_ceil(2);
const NEG_HALF: u32 = MODULUS - HALF;
const INV_N: u32 = MODULUS - (MODULUS - 1) / N as u32;
const CHARGED: [[usize; 2]; 4] = [[0, 2], [1, 3], [0, 1], [2, 3]];
const PARITIES: [[usize; 2]; 2] = [[0, 3], [1, 2]];
const FAITHFUL_SCRATCH: usize = 2 * BATCH + 2 * BLOCK_SIZE;
const COMPACT_SCRATCH: usize = 2 * BATCH + 5 * N;
const OPTIMIZED_SCRATCH: usize = 2 * BATCH + 2 * N;
const CONTRACTED_SCRATCH: usize = N;

#[derive(Clone, Copy)]
enum Schedule {
    Faithful,
    Compact,
    ParityShared,
}

impl Schedule {
    const fn depth(self) -> usize {
        match self {
            Self::Faithful => 16,
            Self::Compact | Self::ParityShared => 4,
        }
    }

    const fn scratch_len(self) -> usize {
        match self {
            Self::Faithful => FAITHFUL_SCRATCH,
            Self::Compact => COMPACT_SCRATCH,
            Self::ParityShared => OPTIMIZED_SCRATCH,
        }
    }
}

/// A fixed transform of 512 independent length-256 rows. Flattened
/// layout is label, row within label, then natural-order address.
/// All methods overwrite the output and accept scratch from previous calls.
pub struct FixedPlan {
    negative_phase: [bool; N],
    swaps: [[u8; N]; AUX],
}

impl FixedPlan {
    pub fn new() -> Result<Self, Error> {
        let negative_phase =
            std::array::from_fn(|i| !(low_half(i) & high_half(i)).count_ones().is_multiple_of(2));
        let swaps = std::array::from_fn(|query| {
            std::array::from_fn(|i| {
                let low = swap_bits(low_half(i), query, AUX);
                let high = swap_bits(high_half(i), query, AUX);
                ((high << 4) | low) as u8
            })
        });
        Ok(Self {
            negative_phase,
            swaps,
        })
    }

    /// Length of the entire flattened batch.
    pub const fn len(&self) -> usize {
        BATCH
    }

    pub const fn is_empty(&self) -> bool {
        false
    }

    pub const fn faithful_scratch_len(&self) -> usize {
        FAITHFUL_SCRATCH
    }

    pub const fn compact_scratch_len(&self) -> usize {
        COMPACT_SCRATCH
    }

    pub const fn optimized_scratch_len(&self) -> usize {
        OPTIMIZED_SCRATCH
    }

    pub const fn contracted_scratch_len(&self) -> usize {
        CONTRACTED_SCRATCH
    }

    /// Full-width radix-16 route with a transform for each free rectangle.
    pub fn faithful(
        &self,
        input: &[u32],
        output: &mut [u32],
        scratch: &mut [u32],
    ) -> Result<(), Error> {
        self.run(
            input,
            output,
            scratch,
            Schedule::Faithful,
            false,
            &mut PairCounter::<false>(0),
        )
    }

    /// Sparse radix-4 route preserving the upstream compact pair schedule.
    pub fn compact(
        &self,
        input: &[u32],
        output: &mut [u32],
        scratch: &mut [u32],
    ) -> Result<(), Error> {
        self.run(
            input,
            output,
            scratch,
            Schedule::Compact,
            false,
            &mut PairCounter::<false>(0),
        )
    }

    /// Sparse radix-4 route sharing added free transforms by label parity.
    pub fn optimized(
        &self,
        input: &[u32],
        output: &mut [u32],
        scratch: &mut [u32],
    ) -> Result<(), Error> {
        self.run(
            input,
            output,
            scratch,
            Schedule::ParityShared,
            false,
            &mut PairCounter::<false>(0),
        )
    }

    /// Contracts the zero-exception shared routes and evaluates each row
    /// independently in one scratch row at f=1.
    pub fn contracted(
        &self,
        input: &[u32],
        output: &mut [u32],
        scratch: &mut [u32],
    ) -> Result<(), Error> {
        if input.len() != BATCH {
            return Err(Error::InvalidLength);
        }
        self.contracted_rows(input, output, scratch)
    }

    pub fn contracted_inverse(
        &self,
        input: &[u32],
        output: &mut [u32],
        scratch: &mut [u32],
    ) -> Result<(), Error> {
        if input.len() != BATCH {
            return Err(Error::InvalidLength);
        }
        self.contracted_rows_inverse(input, output, scratch)
    }

    /// Apply the 256-point path-cancellation transform to the supplied complete rows.
    /// Inputs and outputs have the same length. One 256-element scratch row suffices.
    pub fn contracted_rows(
        &self,
        input: &[u32],
        output: &mut [u32],
        scratch: &mut [u32],
    ) -> Result<(), Error> {
        self.run_contracted(input, output, scratch, false, &mut PairCounter::<false>(0))
    }
    /// Normalized inverse for an arbitrary number of complete 256-element rows.
    pub fn contracted_rows_inverse(
        &self,
        input: &[u32],
        output: &mut [u32],
        scratch: &mut [u32],
    ) -> Result<(), Error> {
        self.run_contracted(input, output, scratch, true, &mut PairCounter::<false>(0))
    }

    pub fn faithful_inverse(
        &self,
        input: &[u32],
        output: &mut [u32],
        scratch: &mut [u32],
    ) -> Result<(), Error> {
        self.run(
            input,
            output,
            scratch,
            Schedule::Faithful,
            true,
            &mut PairCounter::<false>(0),
        )
    }

    pub fn compact_inverse(
        &self,
        input: &[u32],
        output: &mut [u32],
        scratch: &mut [u32],
    ) -> Result<(), Error> {
        self.run(
            input,
            output,
            scratch,
            Schedule::Compact,
            true,
            &mut PairCounter::<false>(0),
        )
    }

    pub fn optimized_inverse(
        &self,
        input: &[u32],
        output: &mut [u32],
        scratch: &mut [u32],
    ) -> Result<(), Error> {
        self.run(
            input,
            output,
            scratch,
            Schedule::ParityShared,
            true,
            &mut PairCounter::<false>(0),
        )
    }

    pub fn faithful_counts(&self) -> OperationCounts {
        operation_counts(Schedule::Faithful)
    }

    pub fn compact_counts(&self) -> OperationCounts {
        operation_counts(Schedule::Compact)
    }

    pub fn optimized_counts(&self) -> OperationCounts {
        operation_counts(Schedule::ParityShared)
    }

    /// Forward scalar operation counts including both endpoints.
    pub fn contracted_counts(&self) -> OperationCounts {
        let pairs = 4 * FIXED_ROWS as u64;
        let fibers = pairs * (N as u64 / 4);
        let additions = 3 * fibers;
        let subtractions = 4 * fibers + 2 * FIXED_ROWS as u64 * 120;
        OperationCounts {
            additions,
            subtractions,
            multiplications: BATCH as u64,
            modular_remainders: BATCH as u64,
            modular_corrections: additions + subtractions + fibers,
            halvings: fibers,
            pair_transforms: pairs,
            axis_calls: 2 * pairs,
        }
    }

    fn run_contracted<const COUNT: bool>(
        &self,
        input: &[u32],
        output: &mut [u32],
        scratch: &mut [u32],
        inverse: bool,
        counter: &mut PairCounter<COUNT>,
    ) -> Result<(), Error> {
        if !input.len().is_multiple_of(N) || output.len() != input.len() {
            return Err(Error::InvalidLength);
        }
        if input.is_empty() {
            return Ok(());
        }
        let work = scratch.get_mut(..N).ok_or(Error::InsufficientScratch)?;
        validate_residues(input)?;
        let output_scale = if inverse { mul(16, INV_N) } else { 16 };

        // The two charged rectangles incident to a label restore a full
        // diagonal Q_j = T_j T_aux. Across labels the charged map equals
        // T_aux P_j T_aux by P_j T_aux = T_j P_j, so its free map cancels.
        // Every row traverses each Q_j once. Operators on disjoint pairs
        // commute, and T_aux^2 is the identity, leaving one of each T.
        for (source, target) in input
            .as_chunks::<N>()
            .0
            .iter()
            .zip(output.as_chunks_mut::<N>().0)
        {
            for (i, &value) in source.iter().enumerate() {
                work[i] = self.phase(i, value);
            }
            for axis in 0..=AUX {
                counter.apply::<true>(work, axis);
            }
            for (i, &value) in work.iter().enumerate() {
                target[(low_half(i) << 4) | high_half(i)] = mul(self.phase(i, value), output_scale);
            }
        }
        Ok(())
    }

    fn run<const COUNT: bool>(
        &self,
        input: &[u32],
        output: &mut [u32],
        scratch: &mut [u32],
        schedule: Schedule,
        inverse: bool,
        counter: &mut PairCounter<COUNT>,
    ) -> Result<(), Error> {
        if input.len() != BATCH || output.len() != BATCH {
            return Err(Error::InvalidLength);
        }
        if scratch.len() < schedule.scratch_len() {
            return Err(Error::InsufficientScratch);
        }
        validate_residues(input)?;
        let (mut current, work) = scratch.split_at_mut(BATCH);
        let (mut next, work) = work.split_at_mut(BATCH);

        for (source, target) in input
            .as_chunks::<N>()
            .0
            .iter()
            .zip(current.as_chunks_mut::<N>().0)
        {
            for (i, &value) in source.iter().enumerate() {
                target[i] = self.phase(i, value);
            }
        }
        for _ in 0..schedule.depth() {
            self.stage(current, next, work, schedule, counter);
            std::mem::swap(&mut current, &mut next);
        }
        let output_scale = if inverse { mul(16, INV_N) } else { 16 };
        for (source, target) in current
            .as_chunks::<N>()
            .0
            .iter()
            .zip(output.as_chunks_mut::<N>().0)
        {
            for (i, &value) in source.iter().enumerate() {
                target[(low_half(i) << 4) | high_half(i)] = mul(self.phase(i, value), output_scale);
            }
        }
        Ok(())
    }

    fn phase(&self, index: usize, value: u32) -> u32 {
        if self.negative_phase[index] {
            sub(0, value)
        } else {
            value
        }
    }

    fn stage<const COUNT: bool>(
        &self,
        current: &[u32],
        next: &mut [u32],
        work: &mut [u32],
        schedule: Schedule,
        counter: &mut PairCounter<COUNT>,
    ) {
        let depth = schedule.depth();
        next.fill(0);
        for label in 0..LABELS {
            // In this monomial pencil each destination has a single incoming
            // lane. The constant edges are identities, so they need no MAC.
            for source in (AUX..BLOCK_ROWS).filter(|source| source % depth >= AUX) {
                row_mut(next, label, successor(source, depth))
                    .copy_from_slice(row(current, label, source));
            }
        }

        for labels in CHARGED {
            for (query, swap) in self.swaps.iter().enumerate() {
                let mixed = &mut work[..N];
                match schedule {
                    Schedule::Faithful => {
                        for source in 0..BLOCK_ROWS {
                            mix_charged(mixed, current, labels, source, swap);
                            counter.apply::<false>(mixed, query);
                            counter.apply::<false>(mixed, AUX);
                            if source % depth == query {
                                for label in labels {
                                    let target = row_mut(next, label, successor(source, depth));
                                    for (i, value) in target.iter_mut().enumerate() {
                                        *value =
                                            add(*value, mul(mixed[route(i, label, swap)], HALF));
                                    }
                                }
                            }
                        }
                    }
                    Schedule::Compact | Schedule::ParityShared => {
                        for source in (query..BLOCK_ROWS).step_by(depth) {
                            mix_charged(mixed, current, labels, source, swap);
                            counter.apply::<true>(mixed, query);
                            counter.apply::<true>(mixed, AUX);
                            let dest = successor(source, depth);
                            for (i, &value) in mixed.iter().enumerate() {
                                let scaled = half(value);
                                for label in labels {
                                    let target =
                                        &mut row_mut(next, label, dest)[route(i, label, swap)];
                                    *target = add(*target, scaled);
                                }
                            }
                        }
                    }
                }
            }
        }

        match schedule {
            Schedule::Faithful => self.full_free(current, next, work, counter),
            Schedule::Compact => self.compact_free(current, next, work, counter),
            Schedule::ParityShared => self.shared_free(current, next, work, counter),
        }
    }

    fn full_free<const COUNT: bool>(
        &self,
        current: &[u32],
        next: &mut [u32],
        work: &mut [u32],
        counter: &mut PairCounter<COUNT>,
    ) {
        let (first, mixed) = work[..2 * BLOCK_SIZE].split_at_mut(BLOCK_SIZE);
        for (parity, labels) in PARITIES.iter().enumerate() {
            for &source_label in labels {
                for dest_label in PARITIES[parity ^ 1] {
                    first.copy_from_slice(block(current, source_label));
                    for row in first.as_chunks_mut::<N>().0 {
                        counter.apply::<false>(row, AUX);
                    }

                    mixed.fill(0);
                    for (query, swap) in self.swaps.iter().enumerate() {
                        for source in (query..BLOCK_ROWS).step_by(16) {
                            permute(
                                row(first, 0, source),
                                row_mut(mixed, 0, successor(source, 16)),
                                swap,
                            );
                        }
                    }
                    for (partial, target) in mixed
                        .as_chunks_mut::<N>()
                        .0
                        .iter_mut()
                        .zip(block_mut(next, dest_label).as_chunks_mut::<N>().0)
                    {
                        counter.apply::<false>(partial, AUX);
                        for (target, &value) in target.iter_mut().zip(partial.iter()) {
                            *target = add(*target, mul(value, NEG_HALF));
                        }
                    }
                }
            }
        }
    }

    fn compact_free<const COUNT: bool>(
        &self,
        current: &[u32],
        next: &mut [u32],
        work: &mut [u32],
        counter: &mut PairCounter<COUNT>,
    ) {
        // Every active destination lane has exactly one incoming query edge.
        // The same four input pair transforms serve all four output rows.
        let (first, rest) = work.split_at_mut(LABELS * N);
        let partial = &mut rest[..N];
        for (query, swap) in self.swaps.iter().enumerate() {
            for source in (query..BLOCK_ROWS).step_by(4) {
                for label in 0..LABELS {
                    let first = row_mut(first, 0, label);
                    first.copy_from_slice(row(current, label, source));
                    counter.apply::<true>(first, AUX);
                }
                for (parity, labels) in PARITIES.iter().enumerate() {
                    let left = row(first, 0, labels[0]);
                    let right = row(first, 0, labels[1]);
                    for dest_label in PARITIES[parity ^ 1] {
                        for (i, value) in partial.iter_mut().enumerate() {
                            let index = usize::from(swap[i]);
                            *value = add(left[index], right[index]);
                        }
                        counter.apply::<true>(partial, AUX);
                        let target = row_mut(next, dest_label, successor(source, 4));
                        for (target, &value) in target.iter_mut().zip(partial.iter()) {
                            *target = sub(*target, half(value));
                        }
                    }
                }
            }
        }
    }

    fn shared_free<const COUNT: bool>(
        &self,
        current: &[u32],
        next: &mut [u32],
        work: &mut [u32],
        counter: &mut PairCounter<COUNT>,
    ) {
        let (first, rest) = work.split_at_mut(N);
        let partial = &mut rest[..N];
        for (query, swap) in self.swaps.iter().enumerate() {
            for source in (query..BLOCK_ROWS).step_by(4) {
                for (parity, labels) in PARITIES.iter().enumerate() {
                    let left = row(current, labels[0], source);
                    let right = row(current, labels[1], source);
                    for ((value, &left), &right) in first.iter_mut().zip(left).zip(right) {
                        *value = add(left, right);
                    }
                    counter.apply::<true>(first, AUX);
                    permute(first, partial, swap);
                    counter.apply::<true>(partial, AUX);

                    // All four free rectangles between these two parity
                    // classes have the same weight and address permutation.
                    let dest = successor(source, 4);
                    for (i, &value) in partial.iter().enumerate() {
                        let scaled = half(value);
                        for label in PARITIES[parity ^ 1] {
                            let target = &mut row_mut(next, label, dest)[i];
                            *target = sub(*target, scaled);
                        }
                    }
                }
            }
        }
    }
}

#[inline]
fn low_half(i: usize) -> usize {
    i & 15
}

#[inline]
fn high_half(i: usize) -> usize {
    i >> 4
}

fn swap_bits(value: usize, i: usize, j: usize) -> usize {
    let different = ((value >> i) ^ (value >> j)) & 1;
    value ^ (different << i) ^ (different << j)
}

fn successor(source: usize, depth: usize) -> usize {
    let base = source / depth * depth;
    base + (source + 1) % depth
}

fn block(values: &[u32], label: usize) -> &[u32] {
    &values[label * BLOCK_SIZE..][..BLOCK_SIZE]
}

fn block_mut(values: &mut [u32], label: usize) -> &mut [u32] {
    &mut values[label * BLOCK_SIZE..][..BLOCK_SIZE]
}

fn row(values: &[u32], label: usize, index: usize) -> &[u32] {
    &values[(label * BLOCK_ROWS + index) * N..][..N]
}

fn row_mut(values: &mut [u32], label: usize, index: usize) -> &mut [u32] {
    &mut values[(label * BLOCK_ROWS + index) * N..][..N]
}

#[inline]
fn route(index: usize, label: usize, swap: &[u8; N]) -> usize {
    if matches!(label, 1 | 2) {
        usize::from(swap[index])
    } else {
        index
    }
}

fn permute(source: &[u32], destination: &mut [u32], swap: &[u8; N]) {
    for (target, &index) in destination.iter_mut().zip(swap) {
        *target = source[usize::from(index)];
    }
}

fn mix_charged(
    out: &mut [u32],
    current: &[u32],
    labels: [usize; 2],
    source: usize,
    swap: &[u8; N],
) {
    // Every charged rectangle has one even- and one odd-parity label.
    let [first, second] = labels;
    let left = row(current, first, source);
    let right = row(current, second, source);
    for (i, target) in out.iter_mut().enumerate() {
        *target = add(left[route(i, first, swap)], right[route(i, second, swap)]);
    }
}

#[inline]
fn half(value: u32) -> u32 {
    let even = if value & 1 == 0 {
        value
    } else {
        value + MODULUS
    };
    even >> 1
}

struct PairCounter<const COUNT: bool>(u64);

impl<const COUNT: bool> PairCounter<COUNT> {
    fn apply<const FACTORED: bool>(&mut self, row: &mut [u32], axis: usize) {
        if COUNT {
            self.0 += 1;
        }
        let a = 1 << axis;
        let b = a << 4;
        // A fiber is the four addresses with these two bits set freely.
        for block in row.chunks_exact_mut(2 * b) {
            let (lower, upper) = block.split_at_mut(b);
            for (lower, upper) in lower
                .chunks_exact_mut(2 * a)
                .zip(upper.chunks_exact_mut(2 * a))
            {
                let (x0, x1) = lower.split_at_mut(a);
                let (x2, x3) = upper.split_at_mut(a);
                for (((y0, y1), y2), y3) in x0.iter_mut().zip(x1).zip(x2).zip(x3) {
                    let [a, b, c, d] = [*y0, *y1, *y2, *y3];
                    let sum = add(add(a, b), add(c, d));
                    if FACTORED {
                        let center = half(sum);
                        [*y0, *y1, *y2, *y3] = [
                            sub(center, d),
                            sub(center, c),
                            sub(center, b),
                            sub(center, a),
                        ];
                    } else {
                        let reflect = |value| mul(sub(sum, add(value, value)), HALF);
                        [*y0, *y1, *y2, *y3] = [reflect(d), reflect(c), reflect(b), reflect(a)];
                    }
                }
            }
        }
    }
}

fn operation_counts(schedule: Schedule) -> OperationCounts {
    let n = N as u64;
    let rows = BLOCK_ROWS as u64;
    let queries = AUX as u64;
    let rectangles = CHARGED.len() as u64;
    let depth = schedule.depth() as u64;
    let fibers = n / 4;
    let (pair_transforms, stage_adds, stage_subs, stage_muls, stage_halves) = match schedule {
        Schedule::Faithful => {
            let charged_rows = rectangles * queries * rows;
            let free_rows = 8 * rows;
            let weighted_updates = 2 * charged_rows / depth + free_rows;
            (
                2 * (charged_rows + free_rows),
                n * (charged_rows + weighted_updates),
                0,
                n * weighted_updates,
                0,
            )
        }
        Schedule::Compact | Schedule::ParityShared => {
            let live_rows = queries * rows / depth;
            let charged_rows = rectangles * live_rows;
            let free_rows = match schedule {
                Schedule::Compact => 4 * live_rows,
                Schedule::ParityShared => 2 * live_rows,
                Schedule::Faithful => unreachable!(),
            };
            (
                2 * (charged_rows + free_rows),
                n * (3 * charged_rows + free_rows),
                4 * n * live_rows,
                0,
                n * (charged_rows + free_rows),
            )
        }
    };
    let fibers_per_stage = pair_transforms * fibers;
    let (fiber_adds, fiber_muls, fiber_halves) = match schedule {
        Schedule::Faithful => (7, 4, 0),
        Schedule::Compact | Schedule::ParityShared => (3, 0, 1),
    };
    let additions = depth * (stage_adds + fiber_adds * fibers_per_stage);
    let subtractions = depth * (stage_subs + 4 * fibers_per_stage) + 2 * FIXED_ROWS as u64 * 120;
    let multiplications = depth * (stage_muls + fiber_muls * fibers_per_stage) + BATCH as u64;
    let halvings = depth * (stage_halves + fiber_halves * fibers_per_stage);
    OperationCounts {
        additions,
        subtractions,
        multiplications,
        modular_remainders: multiplications,
        modular_corrections: additions + subtractions + halvings,
        halvings,
        pair_transforms: depth * pair_transforms,
        axis_calls: 2 * depth * pair_transforms,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contracted_executes_four_pairs_per_row() {
        let plan = FixedPlan::new().unwrap();
        let input = vec![0; plan.len()];
        let mut output = vec![1; plan.len()];
        let mut scratch = [MODULUS - 1; CONTRACTED_SCRATCH];
        let mut counter = PairCounter::<true>(0);
        plan.run_contracted(&input, &mut output, &mut scratch, false, &mut counter)
            .unwrap();
        assert!(output.iter().all(|&value| value == 0));
        let counts = plan.contracted_counts();
        assert_eq!(counter.0, counts.pair_transforms);
        assert_eq!(counts.axis_calls, 8 * FIXED_ROWS as u64);
    }

    #[test]
    fn shared_stage_is_diagonal_across_labels_on_each_pencil_edge() {
        let plan = FixedPlan::new().unwrap();
        let mut state = 0x6e62_7c92_d2b5_09e9_u64;
        let current: Vec<u32> = (0..BATCH)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                (state % u64::from(MODULUS)) as u32
            })
            .collect();
        let mut next = vec![MODULUS - 1; BATCH];
        let mut work = [MODULUS - 1; 2 * N];
        plan.stage(
            &current,
            &mut next,
            &mut work,
            Schedule::ParityShared,
            &mut PairCounter::<false>(0),
        );

        let modulus = i64::from(MODULUS);
        let inverse_four = (3 * modulus + 1) / 4;
        for label in 0..4 {
            for source in 0..128 {
                let query = source % 4;
                let dest = if query == 3 { source - 3 } else { source + 1 };
                let input_start = (128 * label + source) * 256;
                let output_start = (128 * label + dest) * 256;
                for output in 0..256 {
                    let expected = if query == 3 {
                        current[input_start + output]
                    } else {
                        // The tensor T_j T_aux has 16 coefficients on this
                        // fiber, each a sign divided by four. Flip the four
                        // independent coordinates relative to the output.
                        let mut sum = 0_i64;
                        for pattern in 0_usize..16 {
                            let flip = ((pattern & 1) << query)
                                | ((pattern & 2) << 2)
                                | ((pattern & 4) << (query + 2))
                                | ((pattern & 8) << 4);
                            let value = i64::from(current[input_start + (output ^ flip)]);
                            let negative = (pattern & 1 != 0 && pattern & 4 != 0)
                                ^ (pattern & 2 != 0 && pattern & 8 != 0);
                            sum += if negative { -value } else { value };
                        }
                        (sum.rem_euclid(modulus) * inverse_four % modulus) as u32
                    };
                    assert_eq!(
                        next[output_start + output],
                        expected,
                        "label {label}, source {source}, output {output}",
                    );
                }
            }
        }

        // Repeat with each source label isolated so off-diagonal terms
        // must vanish individually, even without other nonzero inputs.
        let expected = next;
        let mut next = vec![MODULUS - 1; BATCH];
        let mut isolated = vec![0; BATCH];
        let label_words = 128 * 256;
        for source_label in 0..4 {
            isolated.fill(0);
            let start = source_label * label_words;
            let end = start + label_words;
            isolated[start..end].copy_from_slice(&current[start..end]);
            plan.stage(
                &isolated,
                &mut next,
                &mut work,
                Schedule::ParityShared,
                &mut PairCounter::<false>(0),
            );
            for (label, output) in next.chunks_exact(label_words).enumerate() {
                if label == source_label {
                    assert_eq!(output, &expected[start..end]);
                } else {
                    assert!(
                        output.iter().all(|&value| value == 0),
                        "leaked from source label {source_label} to {label}",
                    );
                }
            }
        }
    }

    #[test]
    fn schedules_execute_the_reported_number_of_pairs() {
        let plan = FixedPlan::new().unwrap();
        let input = vec![0; plan.len()];
        let mut output = vec![1; plan.len()];
        let mut scratch = vec![MODULUS - 1; plan.faithful_scratch_len()];
        for (schedule, expected_axes) in [
            (Schedule::Faithful, 163_840),
            (Schedule::Compact, 12_288),
            (Schedule::ParityShared, 9_216),
        ] {
            let mut counter = PairCounter::<true>(0);
            plan.run(
                &input,
                &mut output,
                &mut scratch,
                schedule,
                false,
                &mut counter,
            )
            .unwrap();
            assert!(output.iter().all(|&value| value == 0));
            let counts = operation_counts(schedule);
            assert_eq!(counter.0, counts.pair_transforms);
            assert_eq!(counts.axis_calls, expected_axes);
        }
    }
}
