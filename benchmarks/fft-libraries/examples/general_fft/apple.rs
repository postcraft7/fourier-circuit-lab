//! Map the native vDSP 2D packed result to natural Hermitian bins, including
//! the two vertically packed endpoint columns. All conversions are timed.
use super::{C, accelerate, rotate};
use std::{ffi::c_void, ptr::NonNull};
#[repr(C)]
pub(super) struct Split<T> {
    re: *mut T,
    im: *mut T,
}
pub(super) trait Sample: accelerate::Sample {
    unsafe fn two(
        plan: *mut c_void,
        plane: &Split<Self>,
        xs: usize,
        ys: usize,
        stride: isize,
        dir: i32,
        real: bool,
    );
}
macro_rules! precision {
    ($t:ty,$real:ident,$complex:ident,$one:ident) => {
        #[link(name = "Accelerate", kind = "framework")]
        unsafe extern "C" {
            fn $one(plan: *mut c_void, data: *const Split<$t>, stride: isize, log2: usize, d: i32);
            fn $real(
                plan: *mut c_void,
                data: *const Split<$t>,
                sx: isize,
                sy: isize,
                lx: usize,
                ly: usize,
                d: i32,
            );
            fn $complex(
                plan: *mut c_void,
                data: *const Split<$t>,
                sx: isize,
                sy: isize,
                lx: usize,
                ly: usize,
                d: i32,
            );
        }
        impl Sample for $t {
            unsafe fn two(
                plan: *mut c_void,
                p: &Split<Self>,
                lx: usize,
                ly: usize,
                sy: isize,
                dir: i32,
                real: bool,
            ) {
                if ly == 0 {
                    unsafe { $one(plan, p, 1, lx, dir) };
                } else if real {
                    unsafe { $real(plan, p, 1, sy, lx, ly, dir) };
                } else {
                    unsafe { $complex(plan, p, 1, sy, lx, ly, dir) };
                }
            }
        }
    };
}
precision!(f32, vDSP_fft2d_zrip, vDSP_fft2d_zip, vDSP_fft_zip);
precision!(f64, vDSP_fft2d_zripD, vDSP_fft2d_zipD, vDSP_fft_zipD);

pub(super) struct Apple<T: Sample> {
    plan: NonNull<c_void>,
    width: usize,
    height: usize,
    real: bool,
    trans: bool,
    re: Vec<T>,
    im: Vec<T>,
    tmp: Vec<C<T>>,
}
impl<T: Sample> Drop for Apple<T> {
    fn drop(&mut self) {
        unsafe { T::destroy(self.plan.as_ptr()) };
    }
}
impl<T: Sample> Apple<T> {
    pub(super) fn new(shape: &[usize], real: bool, trans: bool) -> Option<Self> {
        let (height, width) = match *shape {
            [h, w] => (h, w),
            [w] if !real => (1, w),
            _ => return None,
        };
        if !shape.iter().all(|&s| s >= 8 && s.is_power_of_two()) {
            return None;
        }
        let plan = NonNull::new(T::create(width.max(height).ilog2() as usize)).expect("vDSP setup");
        let cols = if real { width / 2 } else { width };
        let bins = height * (cols + usize::from(real));
        Some(Self {
            plan,
            width,
            height,
            real,
            trans,
            re: vec![T::default(); cols * height],
            im: vec![T::default(); cols * height],
            tmp: vec![C::default(); if trans { bins } else { 0 }],
        })
    }
    fn run(&mut self, inv: bool) {
        let p = Split {
            re: self.re.as_mut_ptr(),
            im: self.im.as_mut_ptr(),
        };
        unsafe {
            T::two(
                self.plan.as_ptr(),
                &p,
                self.width.ilog2() as usize,
                self.height.ilog2() as usize,
                0,
                if inv { -1 } else { 1 },
                self.real,
            )
        };
    }
    pub(super) fn complex(&mut self, input: &[C<T>], out: &mut [C<T>], inv: bool) {
        let n = self.re.len();
        let factor = T::from_f64(if inv { 1. / n as f64 } else { 1. });
        for (x, y) in input.chunks_exact(n).zip(out.chunks_exact_mut(n)) {
            let src = if inv && self.trans {
                rotate(x, &mut self.tmp, self.height, true);
                &self.tmp
            } else {
                x
            };
            for ((r, i), z) in self.re.iter_mut().zip(&mut self.im).zip(src) {
                *r = z.re;
                *i = z.im;
            }
            self.run(inv);
            let dst = if !inv && self.trans {
                &mut self.tmp[..]
            } else {
                &mut *y
            };
            for ((v, &r), &i) in dst.iter_mut().zip(&self.re).zip(&self.im) {
                *v = C {
                    re: r * factor,
                    im: i * factor,
                };
            }
            if !inv && self.trans {
                rotate(&self.tmp, y, self.height, false);
            }
        }
    }
    pub(super) fn forward(&mut self, time: &[T], freq: &mut [C<T>]) {
        let w = self.width / 2;
        let h = self.height;
        let bins = (w + 1) * h;
        let half = T::from_f64(0.5);
        for (x, y) in time
            .chunks_exact(2 * w * h)
            .zip(freq.chunks_exact_mut(bins))
        {
            for ((re, im), &[a, b]) in self
                .re
                .iter_mut()
                .zip(&mut self.im)
                .zip(x.as_chunks::<2>().0)
            {
                *re = a;
                *im = b;
            }
            self.run(false);
            let dst = if self.trans {
                &mut self.tmp[..]
            } else {
                &mut *y
            };
            for ((row, re), im) in dst
                .chunks_exact_mut(w + 1)
                .zip(self.re.chunks_exact(w))
                .zip(self.im.chunks_exact(w))
            {
                for ((z, &r), &i) in row[1..w].iter_mut().zip(&re[1..]).zip(&im[1..]) {
                    *z = C {
                        re: r * half,
                        im: i * half,
                    };
                }
            }
            for (k, s) in [(0, &self.re), (w, &self.im)] {
                dst[k] = C {
                    re: s[0] * half,
                    im: T::default(),
                };
                dst[(h / 2) * (w + 1) + k] = C {
                    re: s[w] * half,
                    im: T::default(),
                };
                for j in 1..h / 2 {
                    let z = C {
                        re: s[2 * j * w] * half,
                        im: s[(2 * j + 1) * w] * half,
                    };
                    dst[j * (w + 1) + k] = z;
                    dst[(h - j) * (w + 1) + k] = C {
                        re: z.re,
                        im: -z.im,
                    };
                }
            }
            if self.trans {
                rotate(&self.tmp, y, h, false);
            }
        }
    }
    pub(super) fn inverse(&mut self, freq: &[C<T>], time: &mut [T]) {
        let w = self.width / 2;
        let h = self.height;
        let bins = (w + 1) * h;
        let norm = T::from_f64(1. / (2 * w * h) as f64);
        for (y, x) in freq
            .chunks_exact(bins)
            .zip(time.chunks_exact_mut(2 * w * h))
        {
            let src = if self.trans {
                rotate(y, &mut self.tmp, h, true);
                &self.tmp
            } else {
                y
            };
            for ((row, re), im) in src
                .chunks_exact(w + 1)
                .zip(self.re.chunks_exact_mut(w))
                .zip(self.im.chunks_exact_mut(w))
            {
                for ((&z, r), i) in row[1..w].iter().zip(&mut re[1..]).zip(&mut im[1..]) {
                    *r = z.re;
                    *i = z.im;
                }
            }
            for (k, s) in [(0, &mut self.re), (w, &mut self.im)] {
                s[0] = src[k].re;
                s[w] = src[(h / 2) * (w + 1) + k].re;
                for j in 1..h / 2 {
                    let z = src[j * (w + 1) + k];
                    s[2 * j * w] = z.re;
                    s[(2 * j + 1) * w] = z.im;
                }
            }
            self.run(true);
            for ((&re, &im), p) in self.re.iter().zip(&self.im).zip(x.as_chunks_mut::<2>().0) {
                *p = [re * norm, im * norm];
            }
        }
    }
}
