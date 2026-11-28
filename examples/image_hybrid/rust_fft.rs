//! Two real rows share one complex forward transform; columns use the same leaf.
use super::{Backend, Grid};
use fft_research::kernels::{Algorithm, Complex, Cpu, Plan, Variant};

type C = Complex<f32>;

pub(super) struct HalfPlane {
    stride: usize,
    cells: Vec<C>,
}
impl Grid for HalfPlane {
    fn zeroed(side: usize) -> Self {
        let stride = side / 2 + 1;
        Self {
            stride,
            cells: vec![C::default(); side * stride],
        }
    }
    fn clear(&mut self) {
        self.cells.fill(C::default());
    }
    fn write_row(&mut self, y: usize, x: usize, input: &[f32]) {
        let row = &mut self.cells[y * self.stride..(y + 1) * self.stride];
        // Complex<f32> is repr(C) with consecutive real/imaginary components.
        let samples = unsafe {
            std::slice::from_raw_parts_mut(row.as_mut_ptr().cast::<f32>(), 2 * row.len())
        };
        samples[x..x + input.len()].copy_from_slice(input);
    }
    fn read_row(&self, y: usize, x: usize, out: &mut [f32]) {
        let row = &self.cells[y * self.stride..(y + 1) * self.stride];
        let samples =
            unsafe { std::slice::from_raw_parts(row.as_ptr().cast::<f32>(), 2 * row.len()) };
        out.copy_from_slice(&samples[x..x + out.len()]);
    }
    fn multiply(&mut self, rhs: &Self) {
        for (z, w) in self.cells.iter_mut().zip(&rhs.cells) {
            *z = C {
                re: z.re * w.re - z.im * w.im,
                im: z.re * w.im + z.im * w.re,
            };
        }
    }
    fn bytes(&self) -> usize {
        size_of_val(self.cells.as_slice())
    }
}

pub(super) struct Rust2d {
    fft: Plan<f32>,
    reference_temp: usize,
    column_scratch: Vec<f32>,
    transposed: Vec<C>,
    row: Vec<C>,
}
impl Rust2d {
    pub(super) fn new(side: usize, hybrid: bool) -> Self {
        Self::optimized(side, hybrid, Variant::Reference, false, false)
    }
    pub(super) fn optimized(
        side: usize,
        hybrid: bool,
        variant: Variant,
        across_columns: bool,
        transpose_columns: bool,
    ) -> Self {
        let alg = if hybrid {
            Algorithm::Newton8
        } else {
            Algorithm::Classical
        };
        let fft = Plan::new(side, alg, variant, Cpu::Auto).unwrap();
        let column_scratch = if across_columns {
            vec![0.; fft.column_scratch_len()]
        } else {
            Vec::new()
        };
        Self {
            fft,
            reference_temp: if hybrid && variant == Variant::Reference {
                16 * size_of::<C>()
            } else {
                0
            },
            column_scratch,
            transposed: vec![
                C::default();
                if transpose_columns {
                    side * (side / 2 + 1)
                } else {
                    0
                }
            ],
            row: vec![C::default(); side],
        }
    }
    fn horizontal(&mut self, p: &mut HalfPlane, inverse: bool) {
        let n = self.row.len();
        let h = n / 2;
        for pair in p.cells.chunks_exact_mut(2 * p.stride) {
            let (a, b) = pair.split_at_mut(p.stride);
            if inverse {
                // Recombine two Hermitian spectra into the spectrum of a + i*b.
                self.row[0] = C {
                    re: a[0].re,
                    im: b[0].re,
                };
                self.row[h] = C {
                    re: a[h].re,
                    im: b[h].re,
                };
                let (lo, hi) = self.row.split_at_mut(h);
                for (((z, w), &u), &v) in lo[1..]
                    .iter_mut()
                    .zip(hi[1..].iter_mut().rev())
                    .zip(&a[1..h])
                    .zip(&b[1..h])
                {
                    *z = C {
                        re: u.re - v.im,
                        im: u.im + v.re,
                    };
                    *w = C {
                        re: u.re + v.im,
                        im: v.re - u.im,
                    };
                }
                self.fft.transform(&mut self.row, true);
                for (j, t) in self.row.as_chunks::<2>().0.iter().enumerate() {
                    a[j] = C {
                        re: t[0].re,
                        im: t[1].re,
                    };
                    b[j] = C {
                        re: t[0].im,
                        im: t[1].im,
                    };
                }
            } else {
                for (j, t) in self.row.as_chunks_mut::<2>().0.iter_mut().enumerate() {
                    t[0] = C {
                        re: a[j].re,
                        im: b[j].re,
                    };
                    t[1] = C {
                        re: a[j].im,
                        im: b[j].im,
                    };
                }
                self.fft.transform(&mut self.row, false);
                // A(k)=(Z(k)+conj(Z(-k)))/2; B(k)=(Z(k)-conj(Z(-k)))/(2i).
                for k in [0, h] {
                    a[k] = C {
                        re: self.row[k].re,
                        im: 0.,
                    };
                    b[k] = C {
                        re: self.row[k].im,
                        im: 0.,
                    };
                }
                let (lo, hi) = self.row.split_at(h);
                for (((u, v), &z), &w) in a[1..h]
                    .iter_mut()
                    .zip(&mut b[1..h])
                    .zip(&lo[1..])
                    .zip(hi[1..].iter().rev())
                {
                    *u = C {
                        re: 0.5 * (z.re + w.re),
                        im: 0.5 * (z.im - w.im),
                    };
                    *v = C {
                        re: 0.5 * (z.im + w.im),
                        im: 0.5 * (w.re - z.re),
                    };
                }
            }
        }
    }
    fn vertical(&mut self, p: &mut HalfPlane, inverse: bool) {
        if !self.column_scratch.is_empty() {
            self.fft
                .transform_columns(&mut p.cells, p.stride, &mut self.column_scratch, inverse);
            return;
        }
        if !self.transposed.is_empty() {
            let n = self.row.len();
            if inverse {
                self.fft.transform(&mut p.cells, true);
                transpose(&p.cells, &mut self.transposed, n, p.stride);
            } else {
                transpose(&p.cells, &mut self.transposed, p.stride, n);
                self.fft.transform(&mut self.transposed, false);
            }
            // Both the image and its reusable kernel keep this ordering through multiply.
            std::mem::swap(&mut p.cells, &mut self.transposed);
            return;
        }
        for k in 0..p.stride {
            for (z, line) in self.row.iter_mut().zip(p.cells.chunks_exact(p.stride)) {
                *z = line[k];
            }
            if inverse {
                self.fft.transform(&mut self.row, true);
            } else {
                self.fft.transform(&mut self.row, false);
            }
            for (&z, line) in self.row.iter().zip(p.cells.chunks_exact_mut(p.stride)) {
                line[k] = z;
            }
        }
    }
}
// Transpose small tiles so the active segments of both planes fit in L1.
fn transpose(src: &[C], dst: &mut [C], width: usize, height: usize) {
    const TILE: usize = 16;
    for y in (0..height).step_by(TILE) {
        let rows = TILE.min(height - y);
        for x in (0..width).step_by(TILE) {
            let cols = TILE.min(width - x);
            for (i, row) in src[y * width..(y + rows) * width]
                .chunks_exact(width)
                .enumerate()
            {
                for (j, &z) in row[x..x + cols].iter().enumerate() {
                    dst[(x + j) * height + y + i] = z;
                }
            }
        }
    }
}

// Independent complex sum checks both axes and the packed-row DC/Nyquist endpoints.
pub(super) fn check_spectrum() {
    let n = 16;
    let data: Vec<_> = (0..n * n)
        .map(|i| (((i * 17 + i / n * 11) % 71) as f32 - 35.) / 32.)
        .collect();
    for hybrid in [false, true] {
        for transposed in [false, true] {
            let mut p = HalfPlane::zeroed(n);
            for (y, row) in data.chunks_exact(n).enumerate() {
                p.write_row(y, 0, row);
            }
            let mut fft = if transposed {
                Rust2d::optimized(n, hybrid, Variant::Fused, false, true)
            } else {
                Rust2d::new(n, hybrid)
            };
            fft.forward(&mut p);
            for ky in 0..n {
                for kx in 0..p.stride {
                    let mut exact = Complex::<f64>::default();
                    for (i, &value) in data.iter().enumerate() {
                        let w = Complex::<f64>::cis(
                            -std::f64::consts::TAU * ((i % n) * kx + (i / n) * ky) as f64
                                / n as f64,
                        );
                        exact.re += f64::from(value) * w.re;
                        exact.im += f64::from(value) * w.im;
                    }
                    let got = p.cells[if transposed {
                        kx * n + ky
                    } else {
                        ky * p.stride + kx
                    }];
                    let err = Complex {
                        re: f64::from(got.re) - exact.re,
                        im: f64::from(got.im) - exact.im,
                    };
                    assert!(err.magnitude() < 1.2e-4, "wrong 2D bin ({ky},{kx})");
                }
            }
        }
    }
}

impl Backend for Rust2d {
    type Plane = HalfPlane;
    fn forward(&mut self, p: &mut HalfPlane) {
        self.horizontal(p, false);
        self.vertical(p, false);
    }
    fn inverse(&mut self, p: &mut HalfPlane) {
        self.vertical(p, true);
        self.horizontal(p, true);
    }
    fn fixed_bytes(&self) -> usize {
        self.fft.heap_bytes()
            + size_of_val(self.row.as_slice())
            + size_of_val(self.column_scratch.as_slice())
            + size_of_val(self.transposed.as_slice())
    }
    fn transient_bytes(&self) -> usize {
        self.reference_temp
    }
}
