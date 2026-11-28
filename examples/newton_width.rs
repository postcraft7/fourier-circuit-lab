//! Apply the shipped Newton leaf and a radix-2 control to the same complex rows.
#[path = "audio_stft/fft.rs"]
mod fft;
#[path = "audio_stft/newton.rs"]
mod newton;
use fft::{Complex, Fft};
use fft_research::kernels::Real;
use newton::Newton;
use std::{env, fs, io};

fn emit<T: Real + Into<f64>>(method: &str, row: &[Complex<T>]) {
    print!("{{\"method\":\"{method}\",\"bins\":[");
    for (index, z) in row.iter().enumerate() {
        if index > 0 {
            print!(",");
        }
        if z.magnitude().into().is_finite() {
            print!("[{:e},{:e}]", z.re.into(), z.im.into());
        } else {
            print!("null");
        }
    }
    println!("]}}");
}

fn check<const N: usize, T: Real + Into<f64>>(bytes: &[u8]) -> io::Result<()> {
    if bytes.is_empty() || !bytes.len().is_multiple_of(16 * N) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "expected complete complex rows",
        ));
    }
    let leaf = Newton::<N, T>::new();
    let control = Fft::<T>::new(N);
    for row in bytes.chunks_exact(16 * N) {
        let mut x = std::array::from_fn(|i| {
            let component = |offset| {
                T::from_f64(f64::from_le_bytes(
                    row[offset..offset + 8].try_into().unwrap(),
                ))
            };
            Complex {
                re: component(16 * i),
                im: component(16 * i + 8),
            }
        });
        let mut standard = x;
        control.apply(&mut standard, false);
        leaf.apply(&mut x);
        emit("radix2", &standard);
        emit("newton", &x);
    }
    Ok(())
}

fn main() -> io::Result<()> {
    let args: Vec<_> = env::args().skip(1).collect();
    let [bits, width, file] = args.as_slice() else {
        return Err(io::Error::other(
            "usage: newton_width 32|64 8|16|32|64|128 COMPLEX_ROWS_LE",
        ));
    };
    let bytes = fs::read(file)?;
    macro_rules! run {
        ($t:ty) => {
            match width.as_str() {
                "8" => check::<8, $t>(&bytes),
                "16" => check::<16, $t>(&bytes),
                "32" => check::<32, $t>(&bytes),
                "64" => check::<64, $t>(&bytes),
                "128" => check::<128, $t>(&bytes),
                _ => Err(io::Error::other("unsupported Newton width")),
            }
        };
    }
    match bits.as_str() {
        "32" => run!(f32),
        "64" => run!(f64),
        _ => Err(io::Error::other("unsupported precision")),
    }
}
