//! Optional single-channel operations on top of the independent real FFT API.
use super::{Algorithm, Complex as C, Cpu, KernelFloat, RealPlan};

/// A prepared, fixed real filter. Planning transforms the kernel once.
pub struct ConvolutionPlan<T: KernelFloat> {
    fft: RealPlan<T>,
    response: Vec<C<T>>,
    bins: Vec<C<T>>,
    padded: Vec<T>,
    input_len: usize,
    output_len: usize,
}

impl<T: KernelFloat> ConvolutionPlan<T> {
    /// Circular convolution with exactly kernel.len() input and output samples.
    pub fn circular(kernel: &[T], alg: Algorithm, cpu: Cpu) -> Result<Self, &'static str> {
        Self::from_kernel(kernel.len(), kernel.len(), kernel.len(), kernel, alg, cpu)
    }
    /// Full linear convolution, including both tails. The FFT length is rounded up to a power of two.
    pub fn linear(
        input_len: usize,
        kernel: &[T],
        alg: Algorithm,
        cpu: Cpu,
    ) -> Result<Self, &'static str> {
        if input_len == 0 || kernel.is_empty() {
            return Err("signal and kernel must be nonempty");
        }
        let output_len = input_len
            .checked_add(kernel.len() - 1)
            .ok_or("convolution length overflows")?;
        let n = output_len
            .checked_next_power_of_two()
            .ok_or("padded convolution length overflows")?;
        Self::from_kernel(n, input_len, output_len, kernel, alg, cpu)
    }
    fn from_kernel(
        n: usize,
        input_len: usize,
        output_len: usize,
        kernel: &[T],
        alg: Algorithm,
        cpu: Cpu,
    ) -> Result<Self, &'static str> {
        let mut fft = RealPlan::new(n, 1, alg, cpu)?;
        let mut response = vec![C::default(); n / 2 + 1];
        let mut padded = Vec::new();
        if n == kernel.len() {
            fft.forward(kernel, &mut response);
        } else {
            padded.resize(n, T::default());
            padded[..kernel.len()].copy_from_slice(kernel);
            fft.forward(&padded, &mut response);
        }
        if n != input_len || n != output_len {
            padded.resize(n, T::default());
        }
        Ok(Self {
            fft,
            response,
            bins: vec![C::default(); n / 2 + 1],
            padded,
            input_len,
            output_len,
        })
    }
    /// A circular frequency-domain filter. The self-conjugate endpoints use their real parts.
    pub fn from_response(
        n: usize,
        response: &[C<T>],
        alg: Algorithm,
        cpu: Cpu,
    ) -> Result<Self, &'static str> {
        if response.len() != n / 2 + 1 {
            return Err("wrong number of frequency bins");
        }
        let fft = RealPlan::new(n, 1, alg, cpu)?;
        let mut response = response.to_vec();
        response[0].im = T::default();
        if n.is_multiple_of(2) {
            response[n / 2].im = T::default();
        }
        Ok(Self {
            fft,
            response,
            bins: vec![C::default(); n / 2 + 1],
            padded: Vec::new(),
            input_len: n,
            output_len: n,
        })
    }
    pub fn output_len(&self) -> usize {
        self.output_len
    }
    pub fn apply(&mut self, input: &[T], out: &mut [T]) {
        assert_eq!(input.len(), self.input_len);
        assert_eq!(out.len(), self.output_len);
        if self.padded.is_empty() {
            self.fft.forward(input, &mut self.bins);
            self.fft
                .inverse_filtered(&mut self.bins, &self.response, out);
        } else {
            let (head, tail) = self.padded.split_at_mut(input.len());
            head.copy_from_slice(input);
            tail.fill(T::default());
            self.fft.forward(&self.padded, &mut self.bins);
            if self.output_len == self.padded.len() {
                self.fft
                    .inverse_filtered(&mut self.bins, &self.response, out);
            } else {
                self.fft
                    .inverse_filtered(&mut self.bins, &self.response, &mut self.padded);
                out.copy_from_slice(&self.padded[..self.output_len]);
            }
        }
    }
}

/// Streaming analysis and weighted overlap-add synthesis with independent cursors.
/// Windows are supplied by the caller. Unity-gain reconstruction requires the
/// overlapping products of the two windows to sum to one. Latency is N-hop samples.
pub struct StftPlan<T: KernelFloat> {
    fft: RealPlan<T>,
    analysis: Vec<T>,
    synthesis: Vec<T>,
    history: Vec<T>,
    overlap: Vec<T>,
    frame: Vec<T>,
    hop: usize,
    read: usize,
    write: usize,
}
impl<T: KernelFloat> StftPlan<T> {
    pub fn new(
        analysis: &[T],
        synthesis: &[T],
        hop: usize,
        alg: Algorithm,
        cpu: Cpu,
    ) -> Result<Self, &'static str> {
        let n = analysis.len();
        if synthesis.len() != n || hop == 0 || hop > n {
            return Err("windows must have equal length and hop must be in 1..=N");
        }
        Ok(Self {
            fft: RealPlan::new(n, 1, alg, cpu)?,
            analysis: analysis.to_vec(),
            synthesis: synthesis.to_vec(),
            history: vec![T::default(); n],
            overlap: vec![T::default(); n],
            frame: vec![T::default(); n],
            hop,
            read: 0,
            write: 0,
        })
    }
    /// Append one hop and return the natural half-spectrum of the most recent N samples.
    pub fn analyze(&mut self, input: &[T], bins: &mut [C<T>]) {
        assert_eq!(input.len(), self.hop);
        assert_eq!(bins.len(), self.frame.len() / 2 + 1);
        let n = self.frame.len();
        let (h, t) = self.history.split_at_mut(self.read);
        let m = t.len().min(self.hop);
        t[..m].copy_from_slice(&input[..m]);
        h[..self.hop - m].copy_from_slice(&input[m..]);
        self.read = (self.read + self.hop) % n;
        let (h, t) = self.history.split_at(self.read);
        for ((z, &v), &w) in self
            .frame
            .iter_mut()
            .zip(t.iter().chain(h))
            .zip(&self.analysis)
        {
            *z = v * w;
        }
        self.fft.forward(&self.frame, bins);
    }
    /// Add one inverse frame and emit the next hop. Analysis may run independently.
    pub fn synthesize(&mut self, bins: &[C<T>], out: &mut [T]) {
        assert_eq!(out.len(), self.hop);
        self.fft.inverse(bins, &mut self.frame);
        let (h, t) = self.overlap.split_at_mut(self.write);
        for ((v, &z), &w) in t
            .iter_mut()
            .chain(h.iter_mut())
            .zip(&self.frame)
            .zip(&self.synthesis)
        {
            *v += z * w;
        }
        for (dst, v) in out.iter_mut().zip(t.iter_mut().chain(h.iter_mut())) {
            *dst = *v;
            *v = T::default();
        }
        self.write = (self.write + self.hop) % self.frame.len();
    }
    pub fn reset(&mut self) {
        self.history.fill(T::default());
        self.overlap.fill(T::default());
        self.read = 0;
        self.write = 0;
    }
}
