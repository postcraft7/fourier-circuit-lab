//! Read reproducible binary64 reference values rounded from the independent Decimal oracle.
use super::{Channel, Complex, Method, Sample, Stream, Transform, invalid};
use std::{
    fs,
    io::{self, Cursor, Read},
    path::Path,
};

#[derive(Default)]
struct Errors {
    squared: f64,
    norm: f64,
    peak: f64,
    reference_peak: f64,
    nonfinite: usize,
}
impl Errors {
    fn point(&mut self, delta: f64, reference: f64) {
        if !delta.is_finite() || !reference.is_finite() {
            self.nonfinite += 1;
            return;
        }
        self.squared += delta * delta;
        self.norm += reference * reference;
        self.peak = self.peak.max(delta);
        self.reference_peak = self.reference_peak.max(reference);
    }
    fn real(&mut self, actual: f64, reference: f64) {
        self.point((actual - reference).abs(), reference.abs());
    }
    fn json(&self, tol: f64) -> String {
        let rel = if self.norm == 0.0 {
            None
        } else {
            Some((self.squared / self.norm).sqrt())
        };
        let finite = self.nonfinite == 0 && self.squared.is_finite() && self.norm.is_finite();
        let pass = finite
            && self.peak <= tol * self.reference_peak.max(1.)
            && rel.map_or(self.peak == 0., |r| r <= tol);
        let ratio = rel
            .filter(|v| v.is_finite())
            .map_or_else(|| "null".into(), |v| format!("{v:e}"));
        format!(
            r#"{{"max_abs":{:e},"reference_max_abs":{:e},"relative_l2":{},"nonfinite":{},"pass":{}}}"#,
            self.peak, self.reference_peak, ratio, self.nonfinite, pass
        )
    }
}

struct Fixture(Cursor<Vec<u8>>);
impl Fixture {
    fn bytes<const N: usize>(&mut self) -> io::Result<[u8; N]> {
        let mut out = [0; N];
        self.0.read_exact(&mut out)?;
        Ok(out)
    }
    fn integer(&mut self) -> io::Result<usize> {
        Ok(u32::from_le_bytes(self.bytes()?) as usize)
    }
    fn doubles(&mut self, n: usize) -> io::Result<Vec<f64>> {
        (0..n)
            .map(|_| Ok(f64::from_le_bytes(self.bytes()?)))
            .collect()
    }
}
pub(super) fn fixture<T: Sample>(method: Method, n: usize, path: &Path) -> io::Result<()> {
    let mut f = Fixture(Cursor::new(fs::read(path)?));
    if f.bytes::<4>()? != *b"FCL1" || f.integer()? != n || f.integer()? != T::BITS {
        return Err(invalid("wrong precision or size in reference fixture"));
    }
    let count = f.integer()?;
    let length = f.integer()?;
    let h = n / 4;
    if count != 9 || length != 7 * h + 13 {
        return Err(invalid("invalid reference dimensions"));
    }
    let mut fft = Transform::<T>::new(n, method);
    let mut time = vec![T::default(); n];
    let mut bins = vec![Complex::default(); n / 2 + 1];
    let tol = if T::BITS == 32 { 2e-5 } else { 2e-11 };
    for _ in 0..count {
        let len = f.bytes::<1>()?[0] as usize;
        let mut name = vec![0; len];
        f.0.read_exact(&mut name)?;
        let name = std::str::from_utf8(&name).map_err(|_| invalid("invalid case label"))?;
        if !name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_') {
            return Err(invalid("invalid case label"));
        }
        let input = f.doubles(n)?;
        let want = f.doubles(2 * bins.len())?;
        let rounded: Vec<_> = input.iter().copied().map(T::from_f64).collect();
        fft.forward(&rounded, &mut bins);
        let mut forward = Errors::default();
        for (z, pair) in bins.iter().zip(want.as_chunks::<2>().0) {
            forward.point(
                (z.re.into() - pair[0]).hypot(z.im.into() - pair[1]),
                pair[0].hypot(pair[1]),
            );
        }
        fft.inverse(&bins, &mut time);
        let mut roundtrip = Errors::default();
        for (&x, &r) in time.iter().zip(&input) {
            roundtrip.real(x.into(), r);
        }
        for (z, pair) in bins.iter_mut().zip(want.as_chunks::<2>().0) {
            *z = Complex {
                re: T::from_f64(pair[0]),
                im: T::from_f64(pair[1]),
            };
        }
        fft.inverse(&bins, &mut time);
        let mut inverse = Errors::default();
        for (&x, &r) in time.iter().zip(&input) {
            inverse.real(x.into(), r);
        }
        println!(
            r#"{{"case":"{name}","forward":{},"inverse_reference":{},"roundtrip":{}}}"#,
            forward.json(tol),
            inverse.json(tol),
            roundtrip.json(tol)
        );
    }
    let input = f.doubles(length)?;
    let want = f.doubles(length)?;
    let mut stream = Stream::new(n, fft);
    let mut state = Channel::new(n);
    let mut block = vec![T::default(); h];
    let mut waveform = Errors::default();
    let mut magnitudes = Errors::default();
    for i in 0..length.div_ceil(h) + 3 {
        for (j, v) in block.iter_mut().enumerate() {
            *v = T::from_f64(*input.get(i * h + j).unwrap_or(&0.));
        }
        stream.block(&mut state, &block);
        for (&v, r) in state.amplitudes.iter().zip(f.doubles(n / 2 + 1)?) {
            magnitudes.real(v.into(), r);
        }
        if i >= 3 {
            let start = (i - 3) * h;
            for (&v, &r) in state.output.iter().zip(&want[start..]) {
                waveform.real(v.into(), r);
            }
        }
    }
    if f.0.position() != f.0.get_ref().len() as u64 {
        return Err(invalid("extra reference data"));
    }
    println!(
        r#"{{"case":"finite_clip","waveform":{},"magnitudes":{}}}"#,
        waveform.json(tol),
        magnitudes.json(tol)
    );
    Ok(())
}
