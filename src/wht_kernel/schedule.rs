//! Four commuting pairs of binary tensor axes, with bit 0 least significant.
use super::{N, WhtPlan};
use crate::{Error, kernels::Cpu, validate_residues};
use std::{hint::black_box, time::Instant};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct WhtSchedule([u8; 8]);

impl WhtSchedule {
    /// Adjacent tensor factors, in increasing bit order.
    pub const CLASSICAL: Self = Self([0, 1, 2, 3, 4, 5, 6, 7]);
    /// Reflected four-point factors after folding the diagonal Hadamard signs.
    pub const CONTRACTED: Self = Self([0, 4, 1, 5, 2, 6, 3, 7]);

    /// Adjacent entries form one pair. Each bit must appear once. Swapping
    /// the bits within any pair gives the same four-point butterfly.
    pub fn from_axes(mut axes: [u8; 8]) -> Option<Self> {
        let mut used = 0u8;
        for &bit in &axes {
            let mask = 1_u8.checked_shl(u32::from(bit))?;
            if used & mask != 0 {
                return None;
            }
            used |= mask;
        }
        for pair in axes.as_chunks_mut::<2>().0 {
            pair.sort_unstable();
        }
        Some(Self(axes))
    }

    pub fn axes(self) -> [u8; 8] {
        self.0
    }

    pub(super) fn indices(self) -> [usize; 4] {
        std::array::from_fn(|i| {
            let a = usize::from(self.0[2 * i]);
            let b = usize::from(self.0[2 * i + 1]);
            b * (b - 1) / 2 + a
        })
    }

    /// All 28 × 15 × 6 × 1 ordered choices of four disjoint unordered pairs.
    pub fn all() -> impl ExactSizeIterator<Item = Self> {
        fn enumerate(axes: &mut [u8; 8], used: u8, stage: usize, result: &mut Vec<WhtSchedule>) {
            if stage == 4 {
                result.push(WhtSchedule(*axes));
                return;
            }
            for lo in 0..8 {
                for hi in lo + 1..8 {
                    let mask = (1 << lo) | (1 << hi);
                    if used & mask == 0 {
                        axes[2 * stage] = lo;
                        axes[2 * stage + 1] = hi;
                        enumerate(axes, used | mask, stage + 1, result);
                    }
                }
            }
        }
        let mut result = Vec::with_capacity(2520);
        enumerate(&mut [0; 8], 0, 0, &mut result);
        result.into_iter()
    }
}

impl WhtPlan {
    /// Measure all 2,520 axis orders on a short prefix, then compare finalists
    /// on the caller's entire batch. Plan creation is opt-in; each transform
    /// reuses the selected loop sequence without measuring or allocating.
    pub fn tune(cpu: Cpu, sample: &[u32]) -> Result<Self, Error> {
        if sample.is_empty() || !sample.len().is_multiple_of(N) {
            return Err(Error::InvalidLength);
        }
        validate_residues(sample)?;
        let mut plan = Self::with_schedule(WhtSchedule::CONTRACTED, cpu);
        let rows = sample.len() / N;
        // Screen one complete vector group and a representative scalar tail.
        let screen_rows = if rows <= plan.width {
            rows
        } else {
            plan.width + rows % plan.width
        };
        let mut output = vec![0; sample.len()];
        let mut measure = |plan: &mut Self, schedule, size, reps| {
            plan.set_schedule(schedule);
            let x = &sample[..size];
            let y = &mut output[..size];
            let start = Instant::now();
            for _ in 0..reps {
                plan.transform_validated(black_box(x), black_box(y));
                black_box(&*y);
            }
            start.elapsed()
        };
        measure(&mut plan, WhtSchedule::CONTRACTED, screen_rows * N, 8);
        let mut ranked: Vec<_> = WhtSchedule::all()
            .map(|s| (measure(&mut plan, s, screen_rows * N, 4), s))
            .collect();
        ranked.sort_unstable();
        let mut finalists: Vec<_> = ranked[..12].iter().map(|pair| pair.1).collect();
        for schedule in [WhtSchedule::CLASSICAL, WhtSchedule::CONTRACTED] {
            if !finalists.contains(&schedule) {
                finalists.push(schedule);
            }
        }
        // Rotate call order between rounds and use a median against timer noise.
        let reps = (128 / rows).clamp(1, 32);
        let mut timings =
            std::array::from_fn::<_, 5, _>(|_| vec![std::time::Duration::ZERO; finalists.len()]);
        for (round, times) in timings.iter_mut().enumerate() {
            for j in 0..finalists.len() {
                let index = (j + round) % finalists.len();
                times[index] = measure(&mut plan, finalists[index], sample.len(), reps);
            }
        }
        let best = (0..finalists.len())
            .min_by_key(|&i| {
                let mut times = timings.each_ref().map(|round| round[i]);
                times.sort_unstable();
                times[2]
            })
            .unwrap();
        plan.set_schedule(finalists[best]);
        Ok(plan)
    }
}
