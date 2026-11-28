//! Positive-characteristic packing in E[z]/z^r [X]/(X^a-1).
use super::circuit::{Circuit, ONE, Wire, ZERO};
use fft_research::MODULUS as P;
use std::collections::BTreeMap;

type Scalar = [Wire; 2];
const Z: Scalar = [ZERO, ZERO];
fn base(x: Wire) -> Scalar {
    [x, ZERO]
}
fn add(c: &mut Circuit, x: Scalar, y: Scalar) -> Scalar {
    [c.add(x[0], y[0]), c.add(x[1], y[1])]
}
fn times(c: &mut Circuit, x: Scalar, y: Scalar) -> Scalar {
    let ac = c.product(x[0], y[0]);
    if x[1] == ZERO && y[1] == ZERO {
        return base(ac);
    }
    let ad = c.product(x[0], y[1]);
    let bc = c.product(x[1], y[0]);
    let bd = c.product(x[1], y[1]);
    // u^2 = -1-u in the quadratic extension.
    let minus_bd = c.scale(bd, P - 1);
    let cross = c.add(ad, bc);
    [c.add(ac, minus_bd), c.add(cross, minus_bd)]
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Ord, PartialOrd)]
pub struct BoxSize {
    pub degree: usize,
    pub addresses: usize,
    pub jets: usize,
}
#[derive(Default)]
pub struct Calls {
    pub boxes: BTreeMap<(usize, usize, BoxSize), usize>,
    pub direct: BTreeMap<(usize, usize, usize), usize>, // (depth, operand length, degree)
}
fn schoolbook(c: &mut Circuit, x: &[Scalar], y: &[Scalar]) -> Vec<Scalar> {
    let mut out = vec![Z; x.len() + y.len() - 1];
    for (i, &a) in x.iter().enumerate() {
        for (j, &b) in y.iter().enumerate() {
            let product = times(c, a, b);
            out[i + j] = add(c, out[i + j], product);
        }
    }
    out
}

struct Axis {
    powers: Vec<Scalar>,
    inverse_len: u32,
    first: usize,
}
impl Axis {
    fn new(c: &mut Circuit, s: BoxSize) -> Self {
        let n = s.addresses;
        let generator = match (s.degree, n) {
            (2, 3) => {
                assert_eq!(P % 3, 2);
                [ZERO, ONE]
            }
            (1, 7 | 119) => base(Wire::constant(c.setup.root(n))),
            _ => panic!("unsupported packing axis"),
        };
        let mut powers = Vec::with_capacity(n);
        let mut value = base(ONE);
        for j in 0..n {
            if j != 0 {
                assert_ne!(value, base(ONE));
            }
            powers.push(value);
            value = times(c, value, generator);
        }
        assert_eq!(value, base(ONE));
        Self {
            powers,
            inverse_len: c.setup.inv(n as u32),
            first: if n == 119 { 7 } else { 1 },
        }
    }
    fn apply(&self, c: &mut Circuit, input: &[Scalar], inverse: bool) -> Vec<Scalar> {
        let n = self.powers.len();
        assert_eq!(input.len(), n);
        let twiddle = |i: usize| self.powers[if inverse { (n - i % n) % n } else { i % n }];
        // Cooley–Tukey j=first*l+t, k=u+(n/first)*v. Small prime kernels are dense.
        let first = self.first;
        let second = n / first;
        let mut inner = vec![Z; n];
        for t in 0..first {
            for u in 0..second {
                let mut sum = Z;
                for l in 0..second {
                    let term = times(c, input[first * l + t], twiddle(first * l * u));
                    sum = add(c, sum, term);
                }
                inner[t * second + u] = sum;
            }
        }
        let mut out = vec![Z; n];
        for (k, result) in out.iter_mut().enumerate() {
            let mut sum = Z;
            for t in 0..first {
                let term = times(c, inner[t * second + k % second], twiddle(t * k));
                sum = add(c, sum, term);
            }
            *result = if inverse {
                times(c, sum, base(Wire::constant(self.inverse_len)))
            } else {
                sum
            };
        }
        out
    }
}

// With e=1 or 2 the input power radix ceil(e/2) is one. Both inputs are over K.
pub fn convolution(
    c: &mut Circuit,
    x: &[Wire],
    y: &[Wire],
    levels: &[BoxSize],
    depth: usize,
    calls: &mut Calls,
) -> Vec<Wire> {
    let n = x.len();
    assert_eq!(y.len(), n);
    let Some((&s, children)) = levels.split_first() else {
        *calls.direct.entry((depth, n, 1)).or_default() += 1;
        let mut out = vec![ZERO; 2 * n - 1];
        for (i, &a) in x.iter().enumerate() {
            for (j, &b) in y.iter().enumerate() {
                let term = c.product(a, b);
                out[i + j] = c.add(out[i + j], term);
            }
        }
        return out;
    };
    let volume = s.degree * s.jets * s.addresses;
    assert!((8 * n..=9 * n).contains(&volume));
    *calls.boxes.entry((depth, n, s)).or_default() += 1;
    let r = s.jets.div_ceil(2);
    assert!((n - 1) / r < s.addresses.div_ceil(2));
    let axis = Axis::new(c, s);
    let transform = |c: &mut Circuit, values: &[Wire]| {
        let mut layers = vec![vec![Z; s.addresses]; r];
        for (i, &v) in values.iter().enumerate() {
            layers[i % r][i / r] = base(v);
        }
        layers
            .iter()
            .map(|layer| axis.apply(c, layer, false))
            .collect::<Vec<_>>()
    };
    let left = transform(c, x);
    let right = transform(c, y);
    let mut products = vec![vec![Z; s.addresses]; 2 * r - 1];
    for k in 0..s.addresses {
        let column: Vec<Scalar> = if s.degree == 1 {
            let a: Vec<_> = left.iter().map(|row| row[k][0]).collect();
            let b: Vec<_> = right.iter().map(|row| row[k][0]).collect();
            convolution(c, &a, &b, children, depth + 1, calls)
                .into_iter()
                .map(base)
                .collect()
        } else {
            assert!(children.is_empty());
            *calls.direct.entry((depth + 1, r, s.degree)).or_default() += 1;
            let a: Vec<_> = left.iter().map(|row| row[k]).collect();
            let b: Vec<_> = right.iter().map(|row| row[k]).collect();
            schoolbook(c, &a, &b)
        };
        for (row, v) in products.iter_mut().zip(column) {
            row[k] = v;
        }
    }
    let mut out = vec![ZERO; 2 * n - 1];
    for (z, layer) in products.iter().enumerate() {
        for (j, value) in axis.apply(c, layer, true).into_iter().enumerate() {
            for (a, term) in value.into_iter().take(s.degree).enumerate() {
                if let Some(dest) = out.get_mut(a + z + r * j) {
                    *dest = c.add(*dest, term);
                }
            }
        }
    }
    out
}
