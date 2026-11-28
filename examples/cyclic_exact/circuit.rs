//! Build an input-independent straight-line program. Source 0 denotes the constant 1.
use fft_research::MODULUS as P;

#[derive(Default, Debug, Clone, Copy)]
pub struct Ops {
    pub add: u64,
    pub sub: u64,
    pub mul: u64,
    pub inversions: u64,
}
impl Ops {
    pub fn add(&mut self, a: u32, b: u32) -> u32 {
        self.add += 1;
        let sum = a + b;
        if sum >= P { sum - P } else { sum }
    }
    pub fn sub(&mut self, a: u32, b: u32) -> u32 {
        self.sub += 1;
        if a >= b { a - b } else { a + P - b }
    }
    pub fn mul(&mut self, a: u32, b: u32) -> u32 {
        self.mul += 1;
        (u64::from(a) * u64::from(b) % u64::from(P)) as u32
    }
    pub fn pow(&mut self, mut base: u32, mut exponent: u32) -> u32 {
        let mut value = 1;
        while exponent != 0 {
            if exponent & 1 != 0 {
                value = self.mul(value, base);
            }
            exponent >>= 1;
            if exponent != 0 {
                base = self.mul(base, base);
            }
        }
        value
    }
    pub fn inv(&mut self, x: u32) -> u32 {
        assert_ne!(x, 0);
        self.inversions += 1;
        self.pow(x, P - 2)
    }
    pub fn root(&mut self, n: usize) -> u32 {
        let order = n as u32;
        assert!((P - 1).is_multiple_of(order));
        let w = self.pow(3, (P - 1) / order);
        assert_eq!(self.pow(w, order), 1);
        for divisor in 1..order {
            if order.is_multiple_of(divisor) {
                assert_ne!(self.pow(w, divisor), 1);
            }
        }
        w
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Wire {
    pub source: u32,
    pub factor: u32,
}
impl Wire {
    pub const fn constant(factor: u32) -> Self {
        Self { source: 0, factor }
    }
}
pub const ZERO: Wire = Wire::constant(0);
pub const ONE: Wire = Wire::constant(1);

pub struct Circuit {
    pub n: usize,
    pub gates: Vec<[Wire; 2]>,
    pub setup: Ops,
}
impl Circuit {
    pub fn new(n: usize) -> Self {
        Self {
            n,
            gates: Vec::new(),
            setup: Ops::default(),
        }
    }
    pub fn inputs(&self) -> Vec<Wire> {
        (1..=self.n as u32)
            .map(|source| Wire { source, factor: 1 })
            .collect()
    }
    pub fn add(&mut self, a: Wire, b: Wire) -> Wire {
        if a == ZERO {
            return b;
        }
        if b == ZERO {
            return a;
        }
        if a.source == 0 && b.source == 0 {
            return Wire::constant(self.setup.add(a.factor, b.factor));
        }
        // All dynamic expressions in a prescribed-coefficient DFT are homogeneous.
        assert!(a.source != 0 && b.source != 0);
        self.gates.push([a, b]);
        Wire {
            source: (self.n + self.gates.len()).try_into().unwrap(),
            factor: 1,
        }
    }
    pub fn scale(&mut self, x: Wire, by: u32) -> Wire {
        if x == ZERO || by == 0 {
            return ZERO;
        }
        if by == 1 {
            return x;
        }
        let factor = if x.factor == 1 {
            by
        } else {
            self.setup.mul(x.factor, by)
        };
        Wire {
            source: x.source,
            factor,
        }
    }
    pub fn product(&mut self, a: Wire, b: Wire) -> Wire {
        if a.source == 0 {
            self.scale(b, a.factor)
        } else {
            assert_eq!(b.source, 0);
            self.scale(a, b.factor)
        }
    }

    pub fn apply(
        &self,
        outputs: &[Wire],
        input: &[u32],
        arena: &mut [u32],
        result: &mut [u32],
    ) -> Ops {
        assert_eq!(input.len(), self.n);
        assert_eq!(result.len(), outputs.len());
        assert_eq!(arena.len(), self.n + 1 + self.gates.len());
        let mut ops = Ops::default();
        arena[0] = 1;
        arena[1..=self.n].copy_from_slice(input);
        for (i, &[a, b]) in self.gates.iter().enumerate() {
            let left = magnitude(a, arena, &mut ops);
            let right = magnitude(b, arena, &mut ops);
            arena[self.n + 1 + i] = match (a.factor == P - 1, b.factor == P - 1) {
                (false, false) => ops.add(left, right),
                (false, true) => ops.sub(left, right),
                (true, false) => ops.sub(right, left),
                (true, true) => {
                    let sum = ops.add(left, right);
                    ops.sub(0, sum)
                }
            };
        }
        for (&wire, y) in outputs.iter().zip(result) {
            let v = magnitude(wire, arena, &mut ops);
            *y = if wire.factor == P - 1 {
                ops.sub(0, v)
            } else {
                v
            };
        }
        ops
    }
}
fn magnitude(w: Wire, arena: &[u32], ops: &mut Ops) -> u32 {
    match w.factor {
        0 => 0,
        1 => arena[w.source as usize],
        a if a == P - 1 => arena[w.source as usize],
        a => ops.mul(arena[w.source as usize], a),
    }
}
