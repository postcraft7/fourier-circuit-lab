use fft_research::{
    FIXED_ROW_LEN, FIXED_ROWS, FixedPlan, MODULUS, OperationCounts, classical_counts,
    classical_in_place,
};
use std::hint::black_box;
use std::time::{Duration, Instant};

const MAX_EXPERIMENT_BYTES: usize = 1 << 30;
const SAMPLE_COUNT: usize = 11;
const WARMUP: Duration = Duration::from_millis(30);
const SEED: u64 = 20_261_126;

#[derive(Clone, Copy)]
enum Mode {
    ClassicalRow,
    Classical,
    Faithful,
    Compact,
    Optimized,
    Contracted,
}

impl Mode {
    fn label(self) -> &'static str {
        match self {
            Self::ClassicalRow => "classical_row",
            Self::Classical => "classical",
            Self::Faithful => "faithful",
            Self::Compact => "compact",
            Self::Optimized => "optimized",
            Self::Contracted => "contracted",
        }
    }

    fn rows(self) -> usize {
        match self {
            Self::ClassicalRow => 1,
            _ => FIXED_ROWS,
        }
    }

    fn uses_plan(self) -> bool {
        matches!(
            self,
            Self::Faithful | Self::Compact | Self::Optimized | Self::Contracted
        )
    }

    fn scratch_len(self, plan: Option<&FixedPlan>) -> usize {
        match self {
            Self::Faithful => plan.unwrap().faithful_scratch_len(),
            Self::Compact => plan.unwrap().compact_scratch_len(),
            Self::Optimized => plan.unwrap().optimized_scratch_len(),
            Self::Contracted => plan.unwrap().contracted_scratch_len(),
            _ => 0,
        }
    }

    fn counts(self, plan: Option<&FixedPlan>) -> (OperationCounts, usize) {
        match self {
            Self::Faithful => (plan.unwrap().faithful_counts(), 1),
            Self::Compact => (plan.unwrap().compact_counts(), 1),
            Self::Optimized => (plan.unwrap().optimized_counts(), 1),
            Self::Contracted => (plan.unwrap().contracted_counts(), 1),
            _ => (classical_counts(FIXED_ROW_LEN).unwrap(), self.rows()),
        }
    }
}

struct Workspace {
    outputs: Vec<u32>,
    scratch: Vec<u32>,
}

impl Workspace {
    fn new(mode: Mode, plan: Option<&FixedPlan>, input: &[u32]) -> Self {
        let scratch_words = mode.scratch_len(plan);
        let words = input
            .len()
            .checked_mul(2)
            .and_then(|size| size.checked_add(scratch_words))
            .expect("benchmark workspace size overflow");
        let bytes = words.checked_mul(4).expect("benchmark byte size overflow");
        assert!(bytes <= MAX_EXPERIMENT_BYTES);
        let outputs = if mode.uses_plan() {
            vec![0; input.len()]
        } else {
            input.to_vec()
        };
        Self {
            outputs,
            scratch: vec![0; scratch_words],
        }
    }

    fn reset(&mut self, mode: Mode, input: &[u32]) {
        if !mode.uses_plan() {
            self.outputs.copy_from_slice(input);
        }
    }

    fn transform(&mut self, mode: Mode, plan: Option<&FixedPlan>, input: &[u32]) {
        match mode {
            Mode::Faithful | Mode::Compact | Mode::Optimized | Mode::Contracted => {
                let plan = plan.unwrap();
                for (source, destination) in input
                    .chunks_exact(plan.len())
                    .zip(self.outputs.chunks_exact_mut(plan.len()))
                {
                    match mode {
                        Mode::Faithful => plan.faithful(source, destination, &mut self.scratch),
                        Mode::Compact => plan.compact(source, destination, &mut self.scratch),
                        Mode::Optimized => plan.optimized(source, destination, &mut self.scratch),
                        Mode::Contracted => plan.contracted(source, destination, &mut self.scratch),
                        _ => unreachable!(),
                    }
                    .unwrap();
                }
            }
            _ => {
                for row in self.outputs.as_chunks_mut::<FIXED_ROW_LEN>().0 {
                    classical_in_place(row).unwrap();
                }
            }
        }
        black_box(&self.outputs);
    }
}

fn plan_for(mode: Mode) -> Option<FixedPlan> {
    mode.uses_plan().then(|| FixedPlan::new().unwrap())
}

fn quartiles(samples: &mut [Duration]) -> (u128, u128, u128) {
    samples.sort_unstable();
    let last = samples.len() - 1;
    (
        samples[last / 4].as_nanos(),
        samples[last / 2].as_nanos(),
        samples[last * 3 / 4].as_nanos(),
    )
}

fn serialize_samples(samples: &[Duration]) -> String {
    samples
        .iter()
        .map(|duration| duration.as_nanos().to_string())
        .collect::<Vec<_>>()
        .join("|")
}

fn time_workload(mode: Mode, input: &[u32], repetitions: usize) -> [Vec<Duration>; 3] {
    let reusable_plan = plan_for(mode);
    let mut reusable = Workspace::new(mode, reusable_plan.as_ref(), input);
    let warmup_start = Instant::now();
    while warmup_start.elapsed() < WARMUP {
        reusable.reset(mode, input);
        reusable.transform(mode, reusable_plan.as_ref(), black_box(input));
    }
    let mut transform_times = Vec::with_capacity(SAMPLE_COUNT);
    let mut preparation_times = Vec::with_capacity(SAMPLE_COUNT);
    let mut total_times = Vec::with_capacity(SAMPLE_COUNT);
    for _ in 0..SAMPLE_COUNT {
        let mut elapsed = Duration::ZERO;
        for _ in 0..repetitions {
            reusable.reset(mode, input);
            let start = Instant::now();
            reusable.transform(mode, reusable_plan.as_ref(), black_box(input));
            elapsed += start.elapsed();
        }
        transform_times.push(elapsed / repetitions as u32);

        let start = Instant::now();
        let fresh_plan = plan_for(mode);
        let mut workspace = Workspace::new(mode, fresh_plan.as_ref(), input);
        let preparation = start.elapsed();
        workspace.transform(mode, fresh_plan.as_ref(), black_box(input));
        total_times.push(start.elapsed());
        preparation_times.push(preparation);
    }
    [preparation_times, transform_times, total_times]
}

fn fixture_batch(batch: usize) -> Vec<u32> {
    let fixture_path =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("results/raw/python-input.u32le");
    let bytes = std::fs::read(fixture_path).expect("read pinned Python input fixture");
    let block_len = FIXED_ROW_LEN * FIXED_ROWS;
    assert_eq!(bytes.len(), block_len * 4);
    let mut values = Vec::with_capacity(block_len * batch);
    values.extend(
        bytes
            .as_chunks::<4>()
            .0
            .iter()
            .map(|word| u32::from_le_bytes(*word)),
    );
    let mut state = SEED;
    for _ in block_len..block_len * batch {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        values.push((state % u64::from(MODULUS)) as u32);
    }
    values
}

fn report(mode: Mode, batch: usize, values: &[u32]) {
    let rows = batch * mode.rows();
    let input = &values[..rows * FIXED_ROW_LEN];
    let repetitions = if rows == 1 { 128 } else { 1 };
    let [mut preparation, mut transform, mut total] = time_workload(mode, input, repetitions);
    let prep_samples = serialize_samples(&preparation);
    let transform_samples = serialize_samples(&transform);
    let total_samples = serialize_samples(&total);
    let (prep_q1, prep_median, prep_q3) = quartiles(&mut preparation);
    let (transform_q1, transform_median, transform_q3) = quartiles(&mut transform);
    let (total_q1, total_median, total_q3) = quartiles(&mut total);
    let rows_per_second = rows as f64 * 1_000_000_000.0 / transform_median as f64;

    // Counts come from the plan schedule outside all timed work.
    let plan = plan_for(mode);
    let (counts, units_per_block) = mode.counts(plan.as_ref());
    let units = (units_per_block * batch) as u64;
    let scratch_bytes = mode.scratch_len(plan.as_ref()) * 4;
    let payload_bytes = std::mem::size_of_val(input);
    let reset_copy_bytes = if mode.uses_plan() { 0 } else { payload_bytes };
    println!(
        "{},{FIXED_ROW_LEN},{batch},{rows},{SEED},{SAMPLE_COUNT},{repetitions},\
         {prep_q1},{prep_median},{prep_q3},{transform_q1},{transform_median},{transform_q3},\
         {total_q1},{total_median},{total_q3},{rows_per_second:.1},{payload_bytes},\
         {scratch_bytes},{reset_copy_bytes},{},{},{},{},{},{},{},{},\
         {prep_samples},{transform_samples},{total_samples}",
        mode.label(),
        counts.additions * units,
        counts.subtractions * units,
        counts.multiplications * units,
        counts.modular_remainders * units,
        counts.modular_corrections * units,
        counts.halvings * units,
        counts.pair_transforms * units,
        counts.axis_calls * units,
    );
}

fn main() {
    let mut arguments = std::env::args().skip(1);
    let phase4 = match (arguments.next().as_deref(), arguments.next()) {
        (None, None) => false,
        (Some("--phase4"), None) => true,
        _ => {
            eprintln!("usage: fft_research [--phase4]");
            std::process::exit(2);
        }
    };
    println!(
        "mode,row_len,blocks,rows,seed,samples,repetitions,prep_q1_ns,prep_median_ns,prep_q3_ns,\
         transform_q1_ns,transform_median_ns,transform_q3_ns,total_q1_ns,total_median_ns,total_q3_ns,\
         rows_per_second,payload_bytes,scratch_bytes,reset_copy_bytes,additions,subtractions,\
         multiplications,modular_remainders,modular_corrections,halvings,pair_transforms,axis_calls,\
         prep_samples_ns,transform_samples_ns,total_samples_ns"
    );
    let values = fixture_batch(4);
    let modes = if phase4 {
        [
            Mode::Classical,
            Mode::Compact,
            Mode::Optimized,
            Mode::Contracted,
        ]
    } else {
        report(Mode::ClassicalRow, 1, &values);
        [
            Mode::Classical,
            Mode::Faithful,
            Mode::Compact,
            Mode::Optimized,
        ]
    };
    for blocks in [1, 4] {
        for mode in modes {
            report(mode, blocks, &values);
        }
    }
}
