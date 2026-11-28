//! Frozen Phase 5.0 measurements of the original example kernels.
#[path = "audio_stft/fft.rs"]
mod fft;
#[path = "audio_stft/newton.rs"]
mod newton;
use fft::{Complex, Fft};
use fft_research::kernels::Real;
use newton::Newton;
use std::{hint::black_box, time::Instant};

fn measure<T: Real + Into<f64>>(n: usize, hybrid: bool) {
    let fft = Fft::<T>::new(n);
    let leaf = hybrid.then(Newton::<8, T>::new);
    let rows = if n == 8 { 256 } else { 8 };
    let input: Vec<_> = (0..rows * n)
        .map(|i| Complex {
            re: T::from_f64(((i * 17 % 193) as f64 - 96.) / 128.),
            im: T::from_f64(((i * 31 % 173) as f64 - 86.) / 128.),
        })
        .collect();
    let mut work = input.clone();
    let mut ns = [0u64; 101];
    for rep in 0..117 {
        work.copy_from_slice(&input);
        let clock = Instant::now();
        for row in black_box(&mut work).chunks_exact_mut(n) {
            if n == 8
                && let Some(leaf) = &leaf
            {
                leaf.apply(row.try_into().unwrap());
            } else {
                fft.transform(row, false, leaf.as_ref());
            }
        }
        black_box(&work);
        if rep >= 16 {
            ns[rep - 16] = clock.elapsed().as_nanos() as u64;
        }
    }
    let checksum: f64 = work.iter().map(|v| v.re.into()).sum();
    println!(r#"{{"n":{n},"rows":{rows},"samples_ns":{ns:?},"checksum":{checksum}}}"#);
}
fn main() {
    let a: Vec<_> = std::env::args().skip(1).collect();
    assert_eq!(a.len(), 3);
    let n = a[2].parse().unwrap();
    assert!([8, 256, 1024, 2048].contains(&n));
    assert!(matches!(a[1].as_str(), "radix2" | "newton8"));
    match a[0].as_str() {
        "32" => measure::<f32>(n, a[1] == "newton8"),
        "64" => measure::<f64>(n, a[1] == "newton8"),
        _ => panic!("expected 32 or 64"),
    }
}
