//! Six-step FFT for large power-of-two rows. Writing t = j*B+c and k = q+A*l
//! separates the transform into DFT_A over j, a rotation W_N^(q*c), and
//! DFT_B over c. Each axis runs on contiguous, cache-sized rows.
use super::{Algorithm, Complex as C, Cpu, KernelFloat, Plan, Variant};
use std::f64::consts::TAU;

pub(super) const PANEL: usize = 16;
#[derive(Clone, Copy)]
pub(super) struct Matrix {
    pub rows: usize,
    pub cols: usize,
    pub src_stride: usize,
    pub dst_stride: usize,
}
pub(super) type Phases<'a, T> = (&'a [C<T>], &'a [C<T>]);
pub(super) type Transpose<T> = unsafe fn(&[C<T>], &mut [C<T>], Matrix, Option<Phases<'_, T>>, bool);
pub(super) struct Blocked<T: KernelFloat> {
    a: Plan<T>,
    b: Plan<T>,
    work: Vec<C<T>>,
    high: Vec<C<T>>,
    low: Vec<C<T>>,
    panel: Vec<C<T>>,
    transpose: Transpose<T>,
}
impl<T: KernelFloat> Blocked<T> {
    pub(super) fn new(
        n: usize,
        alg: Algorithm,
        cpu: Cpu,
        transpose: Transpose<T>,
    ) -> Result<Self, &'static str> {
        let a = 1usize << (n.ilog2() / 2);
        let b = n / a;
        // One cache line between rows breaks power-of-two cache-set strides.
        let pad = 64 / size_of::<C<T>>();
        let pitch = a + pad;
        let phases = |rows: usize, step: usize| {
            (0..rows * pitch)
                .map(|i| C::cis(-TAU * ((i / pitch) * step * (i % pitch)) as f64 / n as f64))
                .collect()
        };
        Ok(Self {
            a: Plan::new(a, alg, Variant::Fused, cpu)?,
            b: Plan::new(b, alg, Variant::Fused, cpu)?,
            work: vec![C::default(); pitch * b],
            high: phases(b / PANEL, PANEL),
            low: phases(PANEL, 1),
            panel: vec![C::default(); PANEL * (b + pad)],
            transpose,
        })
    }
    pub(super) fn heap_bytes(&self) -> usize {
        size_of_val(self.work.as_slice())
            + size_of_val(self.high.as_slice())
            + size_of_val(self.low.as_slice())
            + size_of_val(self.panel.as_slice())
            + self.a.heap_bytes()
            + self.b.heap_bytes()
            + size_of_val(self)
    }
    pub(super) fn apply(&mut self, source: Option<&[C<T>]>, out: &mut [C<T>], inverse: bool) {
        let (a, b) = (self.a.core.n, self.b.core.n);
        let pad = 64 / size_of::<C<T>>();
        let (ap, bp) = (a + pad, b + pad);
        let src = source.unwrap_or(out);
        for c in (0..b).step_by(PANEL) {
            let panel = &mut self.work[c * ap..(c + PANEL) * ap];
            unsafe {
                (self.transpose)(
                    &src[c..],
                    panel,
                    Matrix {
                        rows: a,
                        cols: PANEL,
                        src_stride: b,
                        dst_stride: ap,
                    },
                    None,
                    false,
                )
            };
            for row in panel.chunks_exact_mut(ap) {
                self.a.transform(&mut row[..a], inverse);
            }
        }
        for q in (0..a).step_by(PANEL) {
            let phase = Some((&self.high[q..], &self.low[q..]));
            unsafe {
                (self.transpose)(
                    &self.work[q..],
                    &mut self.panel,
                    Matrix {
                        rows: b,
                        cols: PANEL,
                        src_stride: ap,
                        dst_stride: bp,
                    },
                    phase,
                    inverse,
                )
            };
            for row in self.panel.chunks_exact_mut(bp) {
                self.b.transform(&mut row[..b], inverse);
            }
            unsafe {
                (self.transpose)(
                    &self.panel,
                    &mut out[q..],
                    Matrix {
                        rows: PANEL,
                        cols: b,
                        src_stride: bp,
                        dst_stride: a,
                    },
                    None,
                    false,
                )
            };
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rectangular_panels_preserve_input_and_handle_unaligned_rows() {
        let Some(transpose) = (f64::dispatch(Cpu::Auto).extra)().transpose else {
            return;
        };
        for n in [1024, 2048] {
            let mut plan = Blocked::new(n, Algorithm::Newton8, Cpu::Auto, transpose).unwrap();
            let guard = C { re: 11., im: 13. };
            let mut src = vec![C::default(); n + 2];
            src[0] = guard;
            src[n + 1] = guard;
            let shift = n / 2 + 19;
            src[1 + shift] = C { re: 0.5, im: -1. };
            let original = src.clone();
            for inverse in [false, true] {
                let mut output = vec![guard; n + 2];
                plan.apply(Some(&src[1..=n]), &mut output[1..=n], inverse);
                let mut in_place = src.clone();
                plan.apply(None, &mut in_place[1..=n], inverse);
                assert_eq!(src, original);
                assert_eq!(in_place, output);
                assert_eq!((output[0], output[n + 1]), (guard, guard));
                for (k, z) in output[1..=n].iter().enumerate() {
                    let sign = if inverse { 1. } else { -1. };
                    let (s, c) = (sign * TAU * ((k * shift) % n) as f64 / n as f64).sin_cos();
                    let norm = if inverse { 1. / n as f64 } else { 1. };
                    assert!(
                        (z.re - (0.5 * c + s) * norm).hypot(z.im - (0.5 * s - c) * norm)
                            < 2e-13 * norm
                    );
                }
            }
        }
    }
}
