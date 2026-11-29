//! Opt-in Good–Thomas decomposition with explicit ordered coprime factors.
//!
//! For N = P Q and gcd(P,Q) = 1, the input map
//! `j = (a Q + b P) mod N` is a permutation.  Its DFT phase separates:
//! `j k / N = a k / P + b k / Q (mod 1)`.  Thus a Q-point transform
//! on b, followed by a P-point transform on a, produces frequency k at
//! coordinates `(k mod P, k mod Q)`, with no inter-factor twiddle.
//! The same identity with positive phase proves the inverse; the two
//! normalized inverse factors contribute `(1/P)(1/Q) = 1/N`.
//!
//! This is a known prime-factor algorithm, not a new asymptotic bound. The
//! Row transforms use the ordinary planner; the column schedule is explicit. Removing twiddles
//! trades arithmetic for two precomputed index maps and explicit gathers;
//! the ordered factor pair is deliberately exposed for measurement.

use super::{Algorithm, Complex, ComplexPlan, Cpu, KernelFloat};

/// Column schedule, allowing storage and SIMD utilization to be compared.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CoprimeLayout {
    /// Reuse one P-element column, with one child transform call per column.
    Compact,
    /// Materialize all columns as consecutive rows and transform them in a batch.
    Batched,
    /// Run a supported short FFT across adjacent columns in the row workspace.
    InPlaceColumns,
}

/// Outer factors with a column codelet for the single-buffer layout.
pub fn has_in_place_columns(first: usize) -> bool {
    first == 7 || super::columns::coprime_length(first)
}

/// Structural quantities for this decomposition only, excluding its children.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CoprimeMetrics {
    pub layout: CoprimeLayout,
    /// P in the ordered P-by-Q decomposition.
    pub first_factor: usize,
    /// Q; rows of Q elements are transformed first.
    pub second_factor: usize,
    /// `(P-1)*Q` complex-product sites in a matched outer-P Cooley–Tukey
    /// factorization. Includes unity/special roots and is NOT a count of
    /// machine multiplications or of products removed from the default plan.
    pub matched_outer_twiddle_sites: usize,
    /// This decomposition applies no twiddles between its two factors.
    pub cross_factor_twiddle_sites: usize,
    /// Logical bytes copied by the input/output permutations and any column
    /// transpose. Excludes FFT loads/stores and index-map loads.
    pub permutation_payload_bytes: usize,
    /// Numerical workspace in complex values: N+P (Compact), 2N (Batched),
    /// or N (InPlaceColumns).
    pub own_workspace_bytes: usize,
    /// Two N-element usize maps, included in the plan's `heap_bytes()`.
    pub index_bytes: usize,
    /// Retained storage reported by the child plans. In-place columns have no child heap.
    pub child_heap_bytes: usize,
}

/// Research-only arbitrary coprime decomposition, preserving natural-order I/O.
///
/// Plans and buffers are reusable. A call transforms exactly one row, preserves
/// its input, and performs no heap allocation. The normal planner never selects
/// this type automatically; enable `upstream-experiments` to compare it.
pub struct CoprimePlan<T: KernelFloat> {
    first: usize,
    second: usize,
    layout: CoprimeLayout,
    rows: ComplexPlan<T>,
    columns: Columns<T>,
    work: Vec<Complex<T>>,
    input_index: Vec<usize>,
    output_index: Vec<usize>,
}

#[allow(
    clippy::large_enum_variant,
    reason = "The buffered controls keep their child inline so their heap size and access path match the original measurement."
)]
enum Columns<T: KernelFloat> {
    Buffered {
        plan: ComplexPlan<T>,
        buffer: Vec<Complex<T>>,
    },
    InPlace(super::CoprimeColumns<T>),
}

impl<T: KernelFloat> Columns<T> {
    // The fixed filter also consumes this internal spectrum directly.
    fn transform_all<'a>(
        &'a mut self,
        work: &'a mut [Complex<T>],
        p: usize,
        q: usize,
        inv: bool,
    ) -> &'a mut [Complex<T>] {
        match self {
            Self::InPlace(run) => {
                // Selected by T::dispatch for this CPU and a supported outer factor.
                unsafe { run(p, q, None, work, inv) };
                work
            }
            Self::Buffered { plan, buffer } => {
                debug_assert_eq!(buffer.len(), work.len());
                for (b, column) in buffer.chunks_exact_mut(p).enumerate() {
                    for (a, z) in column.iter_mut().enumerate() {
                        *z = work[a * q + b];
                    }
                }
                plan.transform(buffer, inv);
                buffer
            }
        }
    }
}

fn gcd(mut a: usize, mut b: usize) -> usize {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

impl<T: KernelFloat> CoprimePlan<T> {
    pub fn new(
        first: usize,
        second: usize,
        alg: Algorithm,
        cpu: Cpu,
    ) -> Result<Self, &'static str> {
        Self::with_layout(first, second, alg, cpu, CoprimeLayout::Compact)
    }

    pub fn with_layout(
        first: usize,
        second: usize,
        alg: Algorithm,
        cpu: Cpu,
        layout: CoprimeLayout,
    ) -> Result<Self, &'static str> {
        if first == 0 || second == 0 {
            return Err("coprime factors must be positive");
        }
        if gcd(first, second) != 1 {
            return Err("Good-Thomas factors must be coprime");
        }
        let n = first
            .checked_mul(second)
            .ok_or("coprime FFT dimensions overflow")?;
        std::alloc::Layout::array::<Complex<T>>(n).map_err(|_| "coprime FFT storage overflows")?;
        std::alloc::Layout::array::<usize>(n).map_err(|_| "coprime FFT index storage overflows")?;
        // Keep all exposed byte counts representable, as well as each buffer.
        n.checked_mul(6)
            .and_then(|v| v.checked_mul(size_of::<Complex<T>>()))
            .ok_or("coprime FFT traffic accounting overflows")?;
        let columns = match layout {
            CoprimeLayout::InPlaceColumns if has_in_place_columns(first) => {
                Columns::InPlace((T::dispatch(cpu).extra)().coprime)
            }
            CoprimeLayout::InPlaceColumns => return Err("no in-place column FFT for this factor"),
            CoprimeLayout::Compact | CoprimeLayout::Batched => {
                let len = if layout == CoprimeLayout::Compact {
                    first
                } else {
                    n
                };
                Columns::Buffered {
                    plan: ComplexPlan::new(first, alg, cpu)?,
                    buffer: vec![Complex::default(); len],
                }
            }
        };
        let rows = ComplexPlan::new(second, alg, cpu)?;
        let mut input_index = vec![0; n];
        for a in 0..first {
            for b in 0..second {
                input_index[a * second + b] =
                    ((a as u128 * second as u128 + b as u128 * first as u128) % n as u128) as usize;
            }
        }
        // Inverting k -> (k mod P,k mod Q) by enumeration avoids modular
        // inverses and overflow-prone CRT products; gcd(P,Q)=1 makes it bijective.
        let mut output_index = vec![0; n];
        for k in 0..n {
            let (a, b) = (k % first, k % second);
            let slot = if layout == CoprimeLayout::InPlaceColumns {
                a * second + b
            } else {
                b * first + a
            };
            output_index[slot] = k;
        }
        Ok(Self {
            first,
            second,
            layout,
            rows,
            columns,
            work: vec![Complex::default(); n],
            input_index,
            output_index,
        })
    }

    pub fn len(&self) -> usize {
        self.work.len()
    }

    /// Valid plans are always nonempty.
    pub fn is_empty(&self) -> bool {
        false
    }

    pub fn factors(&self) -> (usize, usize) {
        (self.first, self.second)
    }

    pub fn layout(&self) -> CoprimeLayout {
        self.layout
    }

    /// Reusable heap payload, excluding allocator metadata and stack frames.
    pub fn heap_bytes(&self) -> usize {
        let metrics = self.metrics();
        metrics.own_workspace_bytes + metrics.index_bytes + metrics.child_heap_bytes
    }

    pub fn metrics(&self) -> CoprimeMetrics {
        let (column_workspace, column_heap, copies) = match &self.columns {
            Columns::Buffered { plan, buffer } => {
                (size_of_val(buffer.as_slice()), plan.heap_bytes(), 3)
            }
            Columns::InPlace(_) => (0, 0, 2),
        };
        CoprimeMetrics {
            layout: self.layout,
            first_factor: self.first,
            second_factor: self.second,
            matched_outer_twiddle_sites: (self.first - 1) * self.second,
            cross_factor_twiddle_sites: 0,
            permutation_payload_bytes: 2 * copies * self.len() * size_of::<Complex<T>>(),
            own_workspace_bytes: size_of_val(self.work.as_slice()) + column_workspace,
            index_bytes: size_of_val(self.input_index.as_slice())
                + size_of_val(self.output_index.as_slice()),
            child_heap_bytes: self.rows.heap_bytes() + column_heap,
        }
    }

    /// Unnormalized forward DFT of one natural-order complex row.
    pub fn forward(&mut self, input: &[Complex<T>], output: &mut [Complex<T>]) {
        self.apply::<false>(input, output);
    }

    /// Inverse DFT of one natural-order complex row, normalized by 1/N.
    pub fn inverse(&mut self, input: &[Complex<T>], output: &mut [Complex<T>]) {
        self.apply::<true>(input, output);
    }

    fn transform_rows(&mut self, input: &[Complex<T>], inverse: bool) {
        for (z, &j) in self.work.iter_mut().zip(&self.input_index) {
            *z = input[j];
        }
        self.rows.transform(&mut self.work, inverse);
    }

    fn apply<const INVERSE: bool>(&mut self, input: &[Complex<T>], output: &mut [Complex<T>]) {
        assert_eq!(input.len(), self.len(), "wrong coprime FFT input length");
        assert_eq!(output.len(), self.len(), "wrong coprime FFT output length");
        self.transform_rows(input, INVERSE);
        if self.layout != CoprimeLayout::Compact {
            let bins = self
                .columns
                .transform_all(&mut self.work, self.first, self.second, INVERSE);
            for (&z, &k) in bins.iter().zip(&self.output_index) {
                output[k] = z;
            }
            return;
        }
        let Columns::Buffered { plan, buffer } = &mut self.columns else {
            unreachable!("compact layout has one column buffer")
        };
        for b in 0..self.second {
            for (a, z) in buffer.iter_mut().enumerate() {
                *z = self.work[a * self.second + b];
            }
            plan.transform(buffer, INVERSE);
            for (&z, &k) in buffer
                .iter()
                .zip(&self.output_index[b * self.first..(b + 1) * self.first])
            {
                output[k] = z;
            }
        }
    }
}

/// Prepared circular convolution of two complex sequences, with a fixed kernel.
pub struct CoprimeFilter<T: KernelFloat> {
    plan: CoprimePlan<T>,
    response: Vec<Complex<T>>,
}

impl<T: KernelFloat> CoprimeFilter<T> {
    pub fn new(
        first: usize,
        second: usize,
        kernel: &[Complex<T>],
        alg: Algorithm,
        cpu: Cpu,
    ) -> Result<Self, &'static str> {
        Self::with_layout(first, second, kernel, alg, cpu, CoprimeLayout::Batched)
    }

    /// Prepare a filter using either complete internal spectrum layout.
    pub fn with_layout(
        first: usize,
        second: usize,
        kernel: &[Complex<T>],
        alg: Algorithm,
        cpu: Cpu,
        layout: CoprimeLayout,
    ) -> Result<Self, &'static str> {
        if first.checked_mul(second) != Some(kernel.len()) {
            return Err("filter length must equal the product of its factors");
        }
        if layout == CoprimeLayout::Compact {
            return Err("prepared filter requires a complete internal spectrum");
        }
        let mut plan = CoprimePlan::with_layout(first, second, alg, cpu, layout)?;
        // Neither the filter response nor the working spectrum leaves CRT order.
        plan.output_index = Vec::new();
        plan.transform_rows(kernel, false);
        let response = plan
            .columns
            .transform_all(&mut plan.work, first, second, false)
            .to_vec();
        Ok(Self { plan, response })
    }

    pub fn heap_bytes(&self) -> usize {
        self.plan.heap_bytes() + size_of_val(self.response.as_slice())
    }

    pub fn apply(&mut self, input: &[Complex<T>], out: &mut [Complex<T>]) {
        let p = &mut self.plan;
        assert_eq!(input.len(), p.len());
        assert_eq!(out.len(), p.len());
        p.transform_rows(input, false);
        let bins = p
            .columns
            .transform_all(&mut p.work, p.first, p.second, false);
        for (z, w) in bins.iter_mut().zip(&self.response) {
            *z = Complex {
                re: z.re * w.re - z.im * w.im,
                im: z.re * w.im + z.im * w.re,
            };
        }
        // Invert the column and row transforms in reverse order. Each child
        // scales its own axis, giving 1/(first*second) exactly once.
        match &mut p.columns {
            Columns::InPlace(run) => unsafe { run(p.first, p.second, None, &mut p.work, true) },
            Columns::Buffered { plan, buffer } => {
                plan.transform(buffer, true);
                for (b, column) in buffer.chunks_exact(p.first).enumerate() {
                    for (a, &z) in column.iter().enumerate() {
                        p.work[a * p.second + b] = z;
                    }
                }
            }
        }
        p.rows.transform(&mut p.work, true);
        for (&z, &j) in p.work.iter().zip(&p.input_index) {
            out[j] = z;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // This checks the discrete phase identity, not just numerical DFT outputs.
    // A mismatch cannot be hidden by floating-point tolerance or a round trip.
    #[test]
    fn crt_maps_are_bijections_and_separate_every_phase() {
        for (p, q) in [(1, 1), (1, 13), (3, 5), (5, 8), (7, 9), (15, 32), (32, 15)] {
            let plan = CoprimePlan::<f64>::new(p, q, Algorithm::Classical, Cpu::Scalar)
                .expect("coprime factors");
            let n = plan.len();
            for map in [&plan.input_index, &plan.output_index] {
                let mut sorted = map.clone();
                sorted.sort_unstable();
                assert_eq!(sorted, (0..n).collect::<Vec<_>>());
            }
            if has_in_place_columns(p) {
                let columns = CoprimePlan::<f64>::with_layout(
                    p,
                    q,
                    Algorithm::Classical,
                    Cpu::Scalar,
                    CoprimeLayout::InPlaceColumns,
                )
                .unwrap();
                for k in 0..n {
                    assert_eq!(columns.output_index[(k % p) * q + k % q], k);
                }
            }
            for a in 0..p {
                for b in 0..q {
                    let j = plan.input_index[a * q + b];
                    for k in 0..n {
                        assert_eq!((j * k) % n, (a * k * q + b * k * p) % n);
                        assert_eq!(plan.output_index[(k % q) * p + k % p], k);
                    }
                }
            }
        }
    }
}
