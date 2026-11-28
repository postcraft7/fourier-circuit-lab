//! Exact Walsh–Hadamard research transforms over F_998244353.
//!
//! All public transforms accept canonical residues in [0, MODULUS). The
//! transform order is the natural binary character order and the forward
//! transform is unnormalized.
pub mod kernels;
mod square;
pub mod wht_kernel;

pub use square::{FIXED_ROW_LEN, FIXED_ROWS, FixedPlan};

pub const MODULUS: u32 = 998_244_353;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    InvalidLength,
    NoncanonicalInput,
    InsufficientScratch,
    CountOverflow,
}

impl std::fmt::Display for Error {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let message = match self {
            Self::InvalidLength => "invalid transform dimensions",
            Self::NoncanonicalInput => "input contains a noncanonical field element",
            Self::InsufficientScratch => "scratch slice is too short",
            Self::CountOverflow => "operation count does not fit in u64",
        };
        formatter.write_str(message)
    }
}

impl std::error::Error for Error {}

/// Source-level scalar field operations, separate from timing and gate counts.
/// Each branch-based add, subtract, or half has one modular correction site.
/// Each multiplication below uses one remainder expression. Integer address
/// arithmetic, the validation scan, and memory traffic are excluded.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OperationCounts {
    pub additions: u64,
    pub subtractions: u64,
    pub multiplications: u64,
    pub modular_remainders: u64,
    pub modular_corrections: u64,
    pub halvings: u64,
    pub pair_transforms: u64,
    pub axis_calls: u64,
}

#[inline]
fn add(left: u32, right: u32) -> u32 {
    let sum = left + right;
    if sum >= MODULUS { sum - MODULUS } else { sum }
}

#[inline]
fn sub(left: u32, right: u32) -> u32 {
    if left >= right {
        left - right
    } else {
        left + MODULUS - right
    }
}

#[inline]
fn mul(left: u32, right: u32) -> u32 {
    ((u64::from(left) * u64::from(right)) % u64::from(MODULUS)) as u32
}

fn pow(mut base: u32, mut exponent: u32) -> u32 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = mul(result, base);
        }
        base = mul(base, base);
        exponent >>= 1;
    }
    result
}

fn validate_residues(values: &[u32]) -> Result<(), Error> {
    if values.iter().any(|&value| value >= MODULUS) {
        return Err(Error::NoncanonicalInput);
    }
    Ok(())
}

/// Direct parity sum with a signed accumulator and one modular reduction per
/// output. For pointer widths up to 64 bits, every possible sum fits in i128.
pub fn direct(input: &[u32], output: &mut [u32]) -> Result<(), Error> {
    if !input.len().is_power_of_two() || output.len() != input.len() {
        return Err(Error::InvalidLength);
    }
    validate_residues(input)?;

    for (frequency, result) in output.iter_mut().enumerate() {
        let mut sum = 0_i128;
        for (index, &value) in input.iter().enumerate() {
            if (index & frequency).count_ones() & 1 == 0 {
                sum += i128::from(value);
            } else {
                sum -= i128::from(value);
            }
        }
        *result = sum.rem_euclid(i128::from(MODULUS)) as u32;
    }
    Ok(())
}

pub fn classical_in_place(values: &mut [u32]) -> Result<(), Error> {
    if !values.len().is_power_of_two() {
        return Err(Error::InvalidLength);
    }
    validate_residues(values)?;

    let mut stride = 1;
    while stride < values.len() {
        for block in values.chunks_exact_mut(2 * stride) {
            let (left, right) = block.split_at_mut(stride);
            for (left, right) in left.iter_mut().zip(right) {
                let (a, b) = (*left, *right);
                *left = add(a, b);
                *right = sub(a, b);
            }
        }
        stride *= 2;
    }
    Ok(())
}

pub fn inverse_classical_in_place(values: &mut [u32]) -> Result<(), Error> {
    classical_in_place(values)?;
    let size = (values.len() as u64 % u64::from(MODULUS)) as u32;
    let normalization = pow(size, MODULUS - 2);
    for value in values {
        *value = mul(*value, normalization);
    }
    Ok(())
}

pub fn classical_counts(len: usize) -> Result<OperationCounts, Error> {
    if !len.is_power_of_two() {
        return Err(Error::InvalidLength);
    }
    let axes = u64::from(len.ilog2());
    let butterflies = (len as u64 / 2)
        .checked_mul(axes)
        .ok_or(Error::CountOverflow)?;
    Ok(OperationCounts {
        additions: butterflies,
        subtractions: butterflies,
        modular_corrections: butterflies.checked_mul(2).ok_or(Error::CountOverflow)?,
        axis_calls: axes,
        ..OperationCounts::default()
    })
}
