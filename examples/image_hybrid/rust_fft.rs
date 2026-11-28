//! Two real rows share one complex forward transform; columns use the same leaf.
use super::{
    Backend, Grid,
    fft::{Complex, Fft},
    newton::Newton,
};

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
        for (col, &v) in (x..).zip(input) {
            let z = &mut row[col / 2];
            if col % 2 == 0 {
                z.re = v;
            } else {
                z.im = v;
            }
        }
    }
    fn read_row(&self, y: usize, x: usize, out: &mut [f32]) {
        let row = &self.cells[y * self.stride..(y + 1) * self.stride];
        for (col, v) in (x..).zip(out) {
            let z = row[col / 2];
            *v = if col % 2 == 0 { z.re } else { z.im };
        }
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
    fft: Fft<f32>,
    leaf: Option<Box<Newton<8, f32>>>,
    row: Vec<C>,
}
impl Rust2d {
    pub(super) fn new(side: usize, hybrid: bool) -> Self {
        Self {
            fft: Fft::new(side),
            leaf: hybrid.then(|| Box::new(Newton::new())),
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
                for k in 0..=h {
                    let (u, v) = (a[k], b[k]);
                    if k == 0 || k == h {
                        self.row[k] = C { re: u.re, im: v.re };
                    } else {
                        self.row[k] = C {
                            re: u.re - v.im,
                            im: u.im + v.re,
                        };
                        self.row[n - k] = C {
                            re: u.re + v.im,
                            im: v.re - u.im,
                        };
                    }
                }
                self.fft.apply(&mut self.row, true);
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
                self.fft
                    .transform(&mut self.row, false, self.leaf.as_deref());
                // A(k)=(Z(k)+conj(Z(-k)))/2; B(k)=(Z(k)-conj(Z(-k)))/(2i).
                for k in 0..=h {
                    let (z, w) = (self.row[k], self.row[(n - k) % n]);
                    a[k] = C {
                        re: 0.5 * (z.re + w.re),
                        im: 0.5 * (z.im - w.im),
                    };
                    b[k] = C {
                        re: 0.5 * (z.im + w.im),
                        im: 0.5 * (w.re - z.re),
                    };
                }
            }
        }
    }
    fn vertical(&mut self, p: &mut HalfPlane, inverse: bool) {
        for k in 0..p.stride {
            for (z, line) in self.row.iter_mut().zip(p.cells.chunks_exact(p.stride)) {
                *z = line[k];
            }
            if inverse {
                self.fft.apply(&mut self.row, true);
            } else {
                self.fft
                    .transform(&mut self.row, false, self.leaf.as_deref());
            }
            for (&z, line) in self.row.iter().zip(p.cells.chunks_exact_mut(p.stride)) {
                line[k] = z;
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
        let mut p = HalfPlane::zeroed(n);
        for (y, row) in data.chunks_exact(n).enumerate() {
            p.write_row(y, 0, row);
        }
        Rust2d::new(n, hybrid).forward(&mut p);
        for ky in 0..n {
            for kx in 0..p.stride {
                let mut exact = Complex::<f64>::default();
                for (i, &value) in data.iter().enumerate() {
                    let w = Complex::<f64>::cis(
                        -std::f64::consts::TAU * ((i % n) * kx + (i / n) * ky) as f64 / n as f64,
                    );
                    exact.re += f64::from(value) * w.re;
                    exact.im += f64::from(value) * w.im;
                }
                let got = p.cells[ky * p.stride + kx];
                let err = Complex {
                    re: f64::from(got.re) - exact.re,
                    im: f64::from(got.im) - exact.im,
                };
                assert!(err.magnitude() < 1.2e-4, "wrong 2D bin ({ky},{kx})");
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
        size_of_val(self.fft.roots.as_slice())
            + size_of_val(self.row.as_slice())
            + self.leaf.as_deref().map_or(0, size_of_val)
    }
    fn transient_bytes(&self) -> usize {
        if self.leaf.is_some() {
            16 * size_of::<C>()
        } else {
            0
        }
    }
}
