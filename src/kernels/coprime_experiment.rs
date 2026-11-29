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
//! constituent transforms still use the ordinary planner. Removing twiddles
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
    /// Read/write payload of input gather, column gather and output scatter:
    /// `6*N*sizeof(Complex<T>)`. Excludes child FFT traffic and index-map loads;
    /// this is logical traffic, not observed cache or DRAM traffic.
    pub permutation_payload_bytes: usize,
    /// Numerical workspace owned here: N+P values (Compact) or 2N (Batched).
    pub own_workspace_bytes: usize,
    /// Two N-element usize maps, included in the plan's `heap_bytes()`.
    pub index_bytes: usize,
    /// Numerical/index storage reported by the two ordinary child plans.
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
    columns: ComplexPlan<T>,
    work: Vec<Complex<T>>,
    column: Vec<Complex<T>>,
    input_index: Vec<usize>,
    output_index: Vec<usize>,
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
        let rows = ComplexPlan::new(second, alg, cpu)?;
        let columns = ComplexPlan::new(first, alg, cpu)?;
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
            output_index[(k % second) * first + k % first] = k;
        }
        Ok(Self {
            first,
            second,
            layout,
            rows,
            columns,
            work: vec![Complex::default(); n],
            column: vec![
                Complex::default();
                match layout {
                    CoprimeLayout::Compact => first,
                    CoprimeLayout::Batched => n,
                }
            ],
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
        CoprimeMetrics {
            layout: self.layout,
            first_factor: self.first,
            second_factor: self.second,
            matched_outer_twiddle_sites: (self.first - 1) * self.second,
            cross_factor_twiddle_sites: 0,
            permutation_payload_bytes: 6 * self.len() * size_of::<Complex<T>>(),
            own_workspace_bytes: size_of_val(self.work.as_slice())
                + size_of_val(self.column.as_slice()),
            index_bytes: size_of_val(self.input_index.as_slice())
                + size_of_val(self.output_index.as_slice()),
            child_heap_bytes: self.rows.heap_bytes() + self.columns.heap_bytes(),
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

    fn transform_columns(&mut self, inverse: bool) {
        for (b, column) in self.column.chunks_exact_mut(self.first).enumerate() {
            for (a, z) in column.iter_mut().enumerate() {
                *z = self.work[a * self.second + b];
            }
        }
        self.columns.transform(&mut self.column, inverse);
    }

    fn apply<const INVERSE: bool>(&mut self, input: &[Complex<T>], output: &mut [Complex<T>]) {
        assert_eq!(input.len(), self.len(), "wrong coprime FFT input length");
        assert_eq!(output.len(), self.len(), "wrong coprime FFT output length");
        self.transform_rows(input, INVERSE);
        if self.layout == CoprimeLayout::Batched {
            self.transform_columns(INVERSE);
            for (&z, &k) in self.column.iter().zip(&self.output_index) {
                output[k] = z;
            }
            return;
        }
        for b in 0..self.second {
            for (a, z) in self.column.iter_mut().enumerate() {
                *z = self.work[a * self.second + b];
            }
            self.columns.transform(&mut self.column, INVERSE);
            for (&z, &k) in self
                .column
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
        if first.checked_mul(second) != Some(kernel.len()) {
            return Err("filter length must equal the product of its factors");
        }
        let mut plan = CoprimePlan::with_layout(first, second, alg, cpu, CoprimeLayout::Batched)?;
        // Neither the filter response nor the working spectrum leaves CRT order.
        plan.output_index = Vec::new();
        plan.transform_rows(kernel, false);
        plan.transform_columns(false);
        let response = plan.column.clone();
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
        p.transform_columns(false);
        for (z, w) in p.column.iter_mut().zip(&self.response) {
            *z = Complex {
                re: z.re * w.re - z.im * w.im,
                im: z.re * w.im + z.im * w.re,
            };
        }
        // Invert the column and row transforms in reverse order. Each child
        // scales its own axis, giving 1/(first*second) exactly once.
        p.columns.transform(&mut p.column, true);
        for (b, column) in p.column.chunks_exact(p.first).enumerate() {
            for (a, &z) in column.iter().enumerate() {
                p.work[a * p.second + b] = z;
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
