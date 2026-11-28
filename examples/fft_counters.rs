//! One warmed, single-threaded real FFT or exact Walsh schedule per process.
#[cfg(target_os = "macos")]
#[allow(dead_code)]
#[path = "audio_stft/accelerate.rs"]
mod accelerate;

#[cfg(target_os = "macos")]
mod mac {
    use super::accelerate::Vdsp;
    use fft_research::kernels::{Algorithm, Complex, Cpu, RealPlan};
    use fft_research::wht_kernel::{WhtAlgorithm, WhtPlan};
    use fft_research::{MODULUS, classical_in_place};
    use std::hint::black_box;
    use std::io;
    use std::time::{Instant, SystemTime, UNIX_EPOCH};

    // Fixed layout of struct rusage_info_v4 in the macOS SDK's sys/resource.h.
    #[repr(C)]
    #[derive(Default)]
    struct UsageV4 {
        uuid: [u8; 16],
        preceding_fields: [u64; 29],
        instructions: u64,
        cycles: u64,
        remaining_fields: [u64; 4],
    }
    #[link(name = "proc")]
    unsafe extern "C" {
        fn proc_pid_rusage(pid: i32, flavor: i32, buffer: *mut UsageV4) -> i32;
    }
    fn counters() -> io::Result<UsageV4> {
        let mut raw = UsageV4::default();
        // Flavor 4 writes one aligned rusage_info_v4 to the supplied buffer.
        if unsafe { proc_pid_rusage(std::process::id() as i32, 4, &mut raw) } != 0 {
            return Err(io::Error::last_os_error());
        }
        if raw.instructions == 0 || raw.cycles == 0 {
            return Err(io::Error::other("process hardware counters unavailable"));
        }
        Ok(raw)
    }

    fn unix_ns() -> u128 {
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    }

    #[inline(never)]
    fn counted_transform(reps: usize, mut transform: impl FnMut()) {
        for _ in 0..reps {
            transform();
        }
    }

    fn measure(
        method: &str,
        n: usize,
        rows: usize,
        reps: usize,
        mut transform: impl FnMut(),
    ) -> io::Result<()> {
        counted_transform(4, &mut transform);
        let probe_begin = counters()?;
        let probe_end = counters()?;
        let unix_start_ns = unix_ns();
        let start = Instant::now();
        let before = counters()?;
        counted_transform(reps, transform);
        let after = counters()?;
        let wall_ns = start.elapsed().as_nanos();
        let unix_end_ns = unix_ns();
        let instructions = after.instructions - before.instructions;
        let cycles = after.cycles - before.cycles;
        let probe_instructions = probe_end.instructions - probe_begin.instructions;
        let probe_cycles = probe_end.cycles - probe_begin.cycles;
        println!(
            "{{\"method\":\"{method}\",\"n\":{n},\"rows\":{rows},\"reps\":{reps},\"instructions\":{instructions},\"cycles\":{cycles},\"probe_instructions\":{probe_instructions},\"probe_cycles\":{probe_cycles},\"elapsed_ns\":{wall_ns},\"unix_start_ns\":{unix_start_ns},\"unix_end_ns\":{unix_end_ns}}}"
        );
        Ok(())
    }

    fn fft(
        method: &str,
        input: &[f64],
        reps: usize,
        mut transform: impl FnMut(&[f64], &mut [Complex]),
    ) -> io::Result<()> {
        let n = input.len();
        let mut bins = vec![Complex::default(); n / 2 + 1];
        transform(input, &mut bins);
        let dc: f64 = input.iter().sum();
        let nyquist: f64 = input.as_chunks::<2>().0.iter().map(|[a, b]| a - b).sum();
        assert!((bins[0].re - dc).abs() < 1e-12 * n as f64);
        assert!((bins[n / 2].re - nyquist).abs() < 1e-12 * n as f64);
        assert!(bins.iter().all(|z| z.re.is_finite() && z.im.is_finite()));
        measure(method, n, 1, reps, || {
            transform(black_box(input), black_box(&mut bins));
            black_box(&bins);
        })
    }

    fn noise() -> impl Iterator<Item = u32> {
        let mut seed = 984_951_u32;
        std::iter::from_fn(move || {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            Some(seed)
        })
    }

    fn wht(method: &str, rows: usize, reps: usize) -> Result<(), Box<dyn std::error::Error>> {
        let len = rows.checked_mul(256).ok_or("WHT dimensions overflow")?;
        let input: Vec<_> = noise().take(len).map(|x| x % MODULUS).collect();
        let mut output = vec![0; len];
        let algorithm = match method {
            "wht-classical" => WhtAlgorithm::Classical,
            "wht-contracted" => WhtAlgorithm::Contracted,
            _ => return Err("unknown WHT schedule".into()),
        };
        let mut plan = WhtPlan::new(algorithm, Cpu::Auto);
        plan.transform(&input, &mut output)?;
        let mut expected = input.clone();
        for chunk in expected.as_chunks_mut::<256>().0 {
            classical_in_place(chunk)?;
        }
        assert_eq!(output, expected);
        Ok(measure(method, 256, rows, reps, || {
            plan.transform(black_box(&input), black_box(&mut output))
                .unwrap();
            black_box(&output);
        })?)
    }

    pub fn run() -> Result<(), Box<dyn std::error::Error>> {
        let args: Vec<_> = std::env::args().skip(1).collect();
        let [method, n, reps] = args.as_slice() else {
            return Err("usage: fft_counters {newton8|classical|scalar|vdsp} N REPS or {wht-classical|wht-contracted} ROWS REPS".into());
        };
        let (n, reps) = (n.parse::<usize>()?, reps.parse::<usize>()?);
        if n == 0 || reps == 0 {
            return Err("size and repetition count must be positive".into());
        }
        if method.starts_with("wht-") {
            return wht(method, n, reps);
        }
        if !n.is_power_of_two() || n < 16 {
            return Err("expected a power-of-two FFT length >= 16".into());
        }
        let x: Vec<_> = noise()
            .take(n)
            .map(|s| f64::from(s) / f64::from(u32::MAX) - 0.5)
            .collect();
        let (algorithm, cpu) = match method.as_str() {
            "newton8" => (Algorithm::Newton8, Cpu::Auto),
            "classical" => (Algorithm::Classical, Cpu::Auto),
            "scalar" => (Algorithm::Newton8, Cpu::Scalar),
            "vdsp" => {
                let mut plan = Vdsp::new(n);
                return Ok(fft(method, &x, reps, |x, y| plan.forward(x, y))?);
            }
            _ => return Err("unknown FFT method".into()),
        };
        let mut plan = RealPlan::new(n, 1, algorithm, cpu)?;
        Ok(fft(method, &x, reps, |x, y| plan.forward(x, y))?)
    }
}

#[cfg(target_os = "macos")]
fn main() -> Result<(), Box<dyn std::error::Error>> {
    mac::run()
}

#[cfg(not(target_os = "macos"))]
fn main() -> std::process::ExitCode {
    eprintln!("fft_counters uses the macOS proc_pid_rusage API");
    std::process::ExitCode::FAILURE
}
