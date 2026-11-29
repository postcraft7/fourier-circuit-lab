//! Separable transforms on contiguous row-major arrays. All scratch is planned.
use super::{Algorithm, Complex as C, Cpu, KernelFloat, RealPlan, length::LengthPlan};

/// A natural-order arbitrary-length complex FFT. Each call may contain several consecutive rows.
pub struct ComplexPlan<T: KernelFloat> {
    n: usize,
    fft: LengthPlan<T>,
}

impl<T: KernelFloat> ComplexPlan<T> {
    pub fn new(n: usize, alg: Algorithm, cpu: Cpu) -> Result<Self, &'static str> {
        Ok(Self {
            n,
            fft: LengthPlan::new(n, alg, cpu)?,
        })
    }
    /// Measure a certified radix-five expression inside the normal factorization.
    /// `Current` selects the generated 16-multiply control with the same schedule.
    #[cfg(feature = "upstream-experiments")]
    pub fn with_radix5(
        n: usize,
        alg: Algorithm,
        cpu: Cpu,
        variant: super::radix5_experiment::Radix5Variant,
    ) -> Result<Self, &'static str>
    where
        T: super::radix5_experiment::Radix5Float,
    {
        let mut plan = Self::new(n, alg, cpu)?;
        plan.fft.set_radix5(&T::full_radix5_dispatch(variant, cpu));
        Ok(plan)
    }
    pub fn heap_bytes(&self) -> usize {
        self.fft.heap_bytes()
    }

    /// Transform complete rows in place. Inverse rows are scaled by 1/N.
    pub fn transform(&mut self, data: &mut [C<T>], inverse: bool) {
        assert!(data.len().is_multiple_of(self.n), "partial complex row");
        if let LengthPlan::Coprime(n, run) = self.fft {
            unsafe { run(n, None, data, inverse) };
        } else if let LengthPlan::Power(p) = &mut self.fft {
            p.transform(data, inverse);
        } else {
            for row in data.chunks_exact_mut(self.n) {
                if inverse {
                    self.fft.inverse(row);
                } else {
                    self.fft.forward(row);
                }
            }
        }
    }
    pub fn forward(&mut self, input: &[C<T>], out: &mut [C<T>]) {
        self.transform_from_rows::<false>(input, out);
    }
    pub fn inverse(&mut self, input: &[C<T>], out: &mut [C<T>]) {
        self.transform_from_rows::<true>(input, out);
    }
    fn transform_from_rows<const INV: bool>(&mut self, input: &[C<T>], out: &mut [C<T>]) {
        assert_eq!(input.len(), out.len());
        assert!(out.len().is_multiple_of(self.n), "partial complex row");
        if let LengthPlan::Coprime(n, run) = self.fft {
            return unsafe { run(n, Some(input), out, INV) };
        }
        for (x, y) in input.chunks_exact(self.n).zip(out.chunks_exact_mut(self.n)) {
            self.fft.apply::<INV>(y, Some(x));
        }
    }
}

/// Physical spectrum layout. Transposed moves the first frequency axis to the
/// last position, e.g. [Z,Y,X] becomes [Y,X,Z]. Time data is always row-major.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SpectrumOrder {
    Natural,
    Transposed,
}

fn volume<T>(shape: &[usize]) -> Result<usize, &'static str> {
    if shape.is_empty() || shape.contains(&0) {
        return Err("FFT axes must be nonempty and positive");
    }
    let n = shape
        .iter()
        .try_fold(1usize, |a, &b| a.checked_mul(b))
        .ok_or("FFT shape overflows")?;
    std::alloc::Layout::array::<T>(n).map_err(|_| "FFT storage overflows")?;
    Ok(n)
}

struct Axis<T: KernelFloat> {
    len: usize,
    stride: usize,
    kernel: AxisKernel<T>,
}
enum AxisKernel<T: KernelFloat> {
    Rows(ComplexPlan<T>),
    Columns(super::Plan<T>),
    Coprime(super::CoprimeColumns<T>),
}
const TILE: usize = 16;
struct Scratch<T> {
    panel: Vec<C<T>>,
    lanes: Vec<T>,
}

impl<T: KernelFloat> Axis<T> {
    fn transform_rows_from<const INV: bool>(&mut self, src: &[C<T>], dst: &mut [C<T>]) {
        let AxisKernel::Rows(plan) = &mut self.kernel else {
            unreachable!("unit stride axis")
        };
        plan.transform_from_rows::<INV>(src, dst);
    }

    // With a separate source, a panel gathers directly from the caller's
    // immutable spectrum into the first inverse axis transform.
    fn natural(
        &mut self,
        data: &mut [C<T>],
        scratch: &mut Scratch<T>,
        inv: bool,
        src: Option<&[C<T>]>,
    ) {
        if self.len == 1 {
            if let Some(x) = src {
                data.copy_from_slice(x);
            }
            return;
        }
        if self.stride == 1 {
            if let Some(x) = src {
                if inv {
                    self.transform_rows_from::<true>(x, data);
                } else {
                    self.transform_rows_from::<false>(x, data);
                }
            } else if let AxisKernel::Rows(p) = &mut self.kernel {
                p.transform(data, inv);
            }
            return;
        }
        let size = self.len * self.stride;
        for (i, plane) in data.chunks_exact_mut(size).enumerate() {
            let input = src.map(|x| &x[i * size..(i + 1) * size]);
            match &mut self.kernel {
                AxisKernel::Rows(p) => {
                    for col in (0..self.stride).step_by(TILE) {
                        let w = TILE.min(self.stride - col);
                        let panel = &mut scratch.panel[..w * self.len];
                        gather(input.unwrap_or(plane), panel, self.len, self.stride, col, w);
                        p.transform(panel, inv);
                        scatter(panel, plane, self.len, self.stride, col, w);
                    }
                }
                AxisKernel::Columns(p) => {
                    if let Some(x) = input {
                        plane.copy_from_slice(x);
                    }
                    p.transform_columns(plane, self.stride, &mut scratch.lanes, inv);
                }
                AxisKernel::Coprime(run) => {
                    if let Some(x) = input {
                        plane.copy_from_slice(x);
                    }
                    unsafe {
                        run(self.len, self.stride, None, plane, inv);
                    }
                }
            }
        }
    }

    // Forward puts the outer frequency axis in contiguous rows; inverse reads it there.
    fn exchange(&mut self, src: &[C<T>], dst: &mut [C<T>], scratch: &mut Scratch<T>, inv: bool) {
        if self.len == 1 {
            dst.copy_from_slice(src);
            return;
        }
        if self.stride == 1 {
            if inv {
                self.transform_rows_from::<true>(src, dst);
            } else {
                self.transform_rows_from::<false>(src, dst);
            }
            return;
        }
        match &mut self.kernel {
            AxisKernel::Columns(p) => unsafe {
                (p.dispatch.exchange)(&p.core, src, dst, self.stride, &mut scratch.lanes, inv);
            },
            AxisKernel::Coprime(run) => unsafe { run(self.len, self.stride, Some(src), dst, inv) },
            AxisKernel::Rows(p) => {
                for col in (0..self.stride).step_by(TILE) {
                    let w = TILE.min(self.stride - col);
                    let range = col * self.len..(col + w) * self.len;
                    let panel = &mut scratch.panel[..w * self.len];
                    if inv {
                        p.inverse(&src[range], panel);
                        scatter(panel, dst, self.len, self.stride, col, w);
                    } else {
                        gather(src, panel, self.len, self.stride, col, w);
                        p.forward(panel, &mut dst[range]);
                    }
                }
            }
        }
    }
}

// Four adjacent rows enter or leave each column together. The same microtile
// handles rectangular planes, partial right edges and the final 1..3 rows.
fn gather<T: Copy>(
    src: &[C<T>],
    dst: &mut [C<T>],
    len: usize,
    stride: usize,
    col: usize,
    w: usize,
) {
    let full = len / 4 * 4;
    for r in (0..full).step_by(4) {
        let mut rows = src[r * stride..(r + 4) * stride].chunks_exact(stride);
        let [a, b, c, d]: [_; 4] = std::array::from_fn(|_| &rows.next().unwrap()[col..col + w]);
        for (j, out) in dst.chunks_exact_mut(len).enumerate() {
            out[r..r + 4].copy_from_slice(&[a[j], b[j], c[j], d[j]]);
        }
    }
    for (r, row) in src.chunks_exact(stride).enumerate().skip(full) {
        for (out, &v) in dst.chunks_exact_mut(len).zip(&row[col..col + w]) {
            out[r] = v;
        }
    }
}
fn scatter<T: Copy>(
    src: &[C<T>],
    dst: &mut [C<T>],
    len: usize,
    stride: usize,
    col: usize,
    w: usize,
) {
    let full = len / 4 * 4;
    for r in (0..full).step_by(4) {
        let mut rows = dst[r * stride..(r + 4) * stride].chunks_exact_mut(stride);
        let [a, b, c, d]: [_; 4] = std::array::from_fn(|_| &mut rows.next().unwrap()[col..col + w]);
        for (j, input) in src.chunks_exact(len).enumerate() {
            [a[j], b[j], c[j], d[j]] = input[r..r + 4].try_into().unwrap();
        }
    }
    for (r, row) in dst.chunks_exact_mut(stride).enumerate().skip(full) {
        for (input, v) in src.chunks_exact(len).zip(&mut row[col..col + w]) {
            *v = input[r];
        }
    }
}

struct Axes<T: KernelFloat> {
    axes: Vec<Axis<T>>,
    scratch: Scratch<T>,
}
impl<T: KernelFloat> Axes<T> {
    // Stored from fastest to slowest axis; trailing is the number of complex values per cell.
    fn new(
        shape: &[usize],
        mut trailing: usize,
        alg: Algorithm,
        cpu: Cpu,
    ) -> Result<Self, &'static str> {
        let mut axes = Vec::with_capacity(shape.len());
        let (mut panel, mut lanes) = (0, 0);
        for &len in shape.iter().rev() {
            let kernel = if trailing > 1 && super::columns::coprime_length(len) {
                AxisKernel::Coprime((T::dispatch(cpu).extra)().coprime)
            } else if trailing > 1
                && len >= 8
                && len.is_power_of_two()
                && (len < 64 || (size_of::<T>() == 8 && len >= 1024 && trailing % 2 == 1))
            {
                let p = super::Plan::new(len, alg, super::Variant::Fused, cpu)?;
                lanes = lanes.max(p.column_scratch_len());
                AxisKernel::Columns(p)
            } else {
                if trailing > 1 && len > 1 {
                    panel = panel.max(len * TILE.min(trailing));
                }
                AxisKernel::Rows(ComplexPlan::new(len, alg, cpu)?)
            };
            axes.push(Axis {
                len,
                stride: trailing,
                kernel,
            });
            trailing *= len;
        }
        Ok(Self {
            axes,
            scratch: Scratch {
                panel: vec![C::default(); panel],
                lanes: vec![T::default(); lanes],
            },
        })
    }
    fn natural(&mut self, data: &mut [C<T>], inverse: bool, skip_fast: usize, skip_slow: usize) {
        let end = self.axes.len() - skip_slow;
        for axis in &mut self.axes[skip_fast..end] {
            axis.natural(data, &mut self.scratch, inverse, None);
        }
    }
    fn exchange(&mut self, x: &[C<T>], y: &mut [C<T>], inverse: bool) {
        self.axes
            .last_mut()
            .unwrap()
            .exchange(x, y, &mut self.scratch, inverse);
    }
}

/// Complex transforms of any positive rank. Input and output may hold multiple complete volumes.
pub struct ComplexNdPlan<T: KernelFloat> {
    axes: Axes<T>,
    points: usize,
    transposed: bool,
    work: Vec<C<T>>,
}
impl<T: KernelFloat> ComplexNdPlan<T> {
    /// Plan a transform with a natural-order spectrum.
    pub fn new(shape: &[usize], alg: Algorithm, cpu: Cpu) -> Result<Self, &'static str> {
        Self::with_order(shape, SpectrumOrder::Natural, alg, cpu)
    }
    /// Select the physical order of the spectrum. Both directions use that order.
    pub fn with_order(
        shape: &[usize],
        order: SpectrumOrder,
        alg: Algorithm,
        cpu: Cpu,
    ) -> Result<Self, &'static str> {
        let points = volume::<C<T>>(shape)?;
        let transposed = order == SpectrumOrder::Transposed && shape.len() > 1;
        Ok(Self {
            axes: Axes::new(shape, 1, alg, cpu)?,
            points,
            transposed,
            work: vec![C::default(); if transposed { points } else { 0 }],
        })
    }
    pub fn forward(&mut self, input: &[C<T>], out: &mut [C<T>]) {
        self.run::<false>(input, out);
    }
    /// Normalized by the product of the axis lengths.
    pub fn inverse(&mut self, input: &[C<T>], out: &mut [C<T>]) {
        self.run::<true>(input, out);
    }
    fn run<const INV: bool>(&mut self, input: &[C<T>], out: &mut [C<T>]) {
        assert_eq!(input.len(), out.len());
        assert!(out.len().is_multiple_of(self.points), "partial FFT volume");
        for (x, y) in input
            .chunks_exact(self.points)
            .zip(out.chunks_exact_mut(self.points))
        {
            if self.transposed && INV {
                self.axes.exchange(x, y, true);
                self.axes.natural(y, true, 0, 1);
            } else {
                let dst = if self.transposed {
                    &mut self.work[..]
                } else {
                    &mut *y
                };
                self.axes.axes[0].transform_rows_from::<INV>(x, dst);
                self.axes.natural(dst, INV, 1, usize::from(self.transposed));
                if self.transposed {
                    self.axes.exchange(&self.work, y, false);
                }
            }
        }
    }
}

/// Real transforms of any positive rank. The last frequency axis contains floor(N/2)+1 bins.
pub struct RealNdPlan<T: KernelFloat> {
    rows: RealPlan<T>,
    axes: Axes<T>,
    samples: usize,
    bins: usize,
    transposed: bool,
    work: Vec<C<T>>,
}
impl<T: KernelFloat> RealNdPlan<T> {
    /// Plan a transform with a natural-order spectrum.
    pub fn new(shape: &[usize], alg: Algorithm, cpu: Cpu) -> Result<Self, &'static str> {
        Self::with_order(shape, SpectrumOrder::Natural, alg, cpu)
    }
    /// Select the physical order of the spectrum. Both directions use that order.
    pub fn with_order(
        shape: &[usize],
        order: SpectrumOrder,
        alg: Algorithm,
        cpu: Cpu,
    ) -> Result<Self, &'static str> {
        let samples = volume::<T>(shape)?;
        let (&n, outer) = shape.split_last().unwrap();
        let width = n / 2 + 1;
        let bins = (samples / n) * width;
        std::alloc::Layout::array::<C<T>>(bins).map_err(|_| "FFT spectrum overflows")?;
        Ok(Self {
            rows: RealPlan::new(n, samples / n, alg, cpu)?,
            axes: Axes::new(outer, width, alg, cpu)?,
            samples,
            bins,
            transposed: order == SpectrumOrder::Transposed && !outer.is_empty(),
            work: vec![C::default(); if outer.is_empty() { 0 } else { bins }],
        })
    }
    pub fn samples_per_volume(&self) -> usize {
        self.samples
    }
    pub fn bins_per_volume(&self) -> usize {
        self.bins
    }
    pub fn forward(&mut self, time: &[T], freq: &mut [C<T>]) {
        assert!(
            time.len().is_multiple_of(self.samples),
            "partial real FFT volume"
        );
        assert_eq!(freq.len(), time.len() / self.samples * self.bins);
        for (x, y) in time
            .chunks_exact(self.samples)
            .zip(freq.chunks_exact_mut(self.bins))
        {
            if self.transposed {
                self.rows.forward(x, &mut self.work);
                self.axes.natural(&mut self.work, false, 0, 1);
                self.axes.exchange(&self.work, y, false);
            } else {
                self.rows.forward(x, y);
                self.axes.natural(y, false, 0, 0);
            }
        }
    }
    pub fn inverse(&mut self, freq: &[C<T>], time: &mut [T]) {
        assert!(
            time.len().is_multiple_of(self.samples),
            "partial real FFT volume"
        );
        assert_eq!(freq.len(), time.len() / self.samples * self.bins);
        for (y, x) in freq
            .chunks_exact(self.bins)
            .zip(time.chunks_exact_mut(self.samples))
        {
            if self.axes.axes.is_empty() {
                self.rows.inverse(y, x);
                continue;
            }
            if self.transposed {
                self.axes.exchange(y, &mut self.work, true);
            } else {
                self.axes.axes.last_mut().unwrap().natural(
                    &mut self.work,
                    &mut self.axes.scratch,
                    true,
                    Some(y),
                );
            }
            self.axes.natural(&mut self.work, true, 0, 1);
            self.rows.inverse(&self.work, x);
        }
    }
}
