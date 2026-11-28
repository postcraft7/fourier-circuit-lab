//! C ABI for the Metal benchmark worker. The Objective-C++ caller owns distinct,
//! correctly sized input/output buffers for each call and releases every plan
//! exactly once through its matching drop function. Plans stay on one thread.

use fft_research::{
    classical_in_place,
    kernels::{Algorithm, Complex, Cpu, Fft, RealPlan},
    wht_kernel::WhtPlan,
};
use std::slice;

#[no_mangle]
pub extern "C" fn fft_plan(rows: usize) -> *mut RealPlan<f32> {
    Box::into_raw(Box::new(
        RealPlan::new(2048, rows, Algorithm::Newton8, Cpu::Auto).unwrap(),
    ))
}
#[no_mangle]
pub unsafe extern "C" fn fft_run(
    p: *mut RealPlan<f32>,
    rows: usize,
    x: *const f32,
    y: *mut Complex<f32>,
) {
    (*p).forward(
        slice::from_raw_parts(x, 2048 * rows),
        slice::from_raw_parts_mut(y, 1025 * rows),
    );
}
#[no_mangle]
pub unsafe extern "C" fn fft_drop(p: *mut RealPlan<f32>) {
    drop(Box::from_raw(p));
}

#[no_mangle]
pub unsafe extern "C" fn fft_reference(rows: usize, x: *const f32, y: *mut Complex<f64>) {
    let f = Fft::<f64>::new(2048);
    let mut z = vec![Complex::default(); 2048];
    for (input, output) in slice::from_raw_parts(x, 2048 * rows)
        .chunks_exact(2048)
        .zip(slice::from_raw_parts_mut(y, 1025 * rows).chunks_exact_mut(1025))
    {
        for (v, &t) in z.iter_mut().zip(input) {
            *v = Complex {
                re: t as f64,
                im: 0.0,
            };
        }
        f.apply(&mut z, false);
        output.copy_from_slice(&z[..1025]);
    }
}

#[no_mangle]
pub unsafe extern "C" fn wht_plan(rows: usize, x: *const u32) -> *mut WhtPlan {
    Box::into_raw(Box::new(
        WhtPlan::tune(Cpu::Auto, slice::from_raw_parts(x, 256 * rows)).unwrap(),
    ))
}
#[no_mangle]
pub unsafe extern "C" fn wht_run(p: *mut WhtPlan, rows: usize, x: *const u32, y: *mut u32) {
    (*p).transform(
        slice::from_raw_parts(x, 256 * rows),
        slice::from_raw_parts_mut(y, 256 * rows),
    )
    .unwrap();
}
#[no_mangle]
pub unsafe extern "C" fn wht_drop(p: *mut WhtPlan) {
    drop(Box::from_raw(p));
}

#[no_mangle]
pub unsafe extern "C" fn wht_reference(rows: usize, x: *const u32, y: *mut u32) {
    let dst = slice::from_raw_parts_mut(y, 256 * rows);
    dst.copy_from_slice(slice::from_raw_parts(x, 256 * rows));
    for row in dst.chunks_exact_mut(256) {
        classical_in_place(row).unwrap();
    }
}

#[allow(dead_code)]
#[path = "../../examples/audio_stft/accelerate.rs"]
mod accelerate;
use std::ffi::c_void;
#[no_mangle]
pub extern "C" fn vdsp_plan() -> *mut c_void {
    Box::into_raw(Box::new(accelerate::Vdsp::<f32>::new(2048))).cast()
}
#[no_mangle]
pub unsafe extern "C" fn vdsp_run(
    p: *mut c_void,
    rows: usize,
    x: *const f32,
    y: *mut Complex<f32>,
) {
    let p = &mut *p.cast::<accelerate::Vdsp<f32>>();
    for (src, dst) in slice::from_raw_parts(x, 2048 * rows)
        .chunks_exact(2048)
        .zip(slice::from_raw_parts_mut(y, 1025 * rows).chunks_exact_mut(1025))
    {
        p.forward(src, dst);
    }
}
#[no_mangle]
pub unsafe extern "C" fn vdsp_drop(p: *mut c_void) {
    drop(Box::from_raw(p.cast::<accelerate::Vdsp<f32>>()));
}
