//! Compile and verify bounded exact cyclic DFTs over F_998244353.
#[path = "cyclic_exact/circuit.rs"]
mod circuit;
#[path = "cyclic_exact/packing.rs"]
mod packing;
use circuit::{Circuit, Ops, Wire, ZERO};
use fft_research::MODULUS as P;
use packing::{BoxSize, Calls};
use std::mem::size_of_val;

fn powers(c: &mut Circuit, w: u32, n: usize) -> Vec<u32> {
    let mut p = vec![1; n];
    for j in 1..n {
        p[j] = c.setup.mul(p[j - 1], w);
    }
    p
}

fn radix2(c: &mut Circuit, x: &mut [Wire], inverse: bool) {
    let n = x.len();
    assert!(n.is_power_of_two() && n >= 2);
    let mut w = c.setup.root(n);
    if inverse {
        w = c.setup.inv(w);
    }
    let table = powers(c, w, n / 2);
    for j in 0..n {
        let k = j.reverse_bits() >> (usize::BITS - n.ilog2());
        if j < k {
            x.swap(j, k);
        }
    }
    let mut width = 2;
    while width <= n {
        for block in x.chunks_exact_mut(width) {
            let (left, right) = block.split_at_mut(width / 2);
            for (j, (u, v)) in left.iter_mut().zip(right).enumerate() {
                let a = *u;
                let b = c.scale(*v, table[j * (n / width)]);
                *u = c.add(a, b);
                let neg = c.scale(b, P - 1);
                *v = c.add(a, neg);
            }
        }
        width *= 2;
    }
    if inverse {
        let scale = c.setup.inv(n as u32);
        for a in x {
            *a = c.scale(*a, scale);
        }
    }
}

fn cyclic_fixed(c: &mut Circuit, mut a: Vec<Wire>, mut b: Vec<Wire>) -> Vec<Wire> {
    radix2(c, &mut a, false);
    radix2(c, &mut b, false);
    for (v, k) in a.iter_mut().zip(b) {
        *v = c.product(*v, k);
    }
    radix2(c, &mut a, true);
    a
}

fn classic(c: &mut Circuit, mut input: Vec<Wire>) -> Vec<Wire> {
    let n = input.len();
    if n.is_power_of_two() {
        radix2(c, &mut input, false);
        return input;
    }
    // Bluestein: 2jk = j^2+k^2-(j-k)^2, with cyclic padding >=2n-1.
    let m = (2 * n - 1).next_power_of_two();
    let w = c.setup.root(2 * n);
    let p = powers(c, w, 2 * n);
    let mut a = vec![ZERO; m];
    let mut b = vec![ZERO; m];
    for j in 0..n {
        let index = j * j % (2 * n);
        a[j] = c.scale(input[j], p[index]);
        b[j] = Wire::constant(p[(2 * n - index) % (2 * n)]);
        if j != 0 {
            b[m - j] = b[j];
        }
    }
    let y = cyclic_fixed(c, a, b);
    (0..n).map(|k| c.scale(y[k], p[k * k % (2 * n)])).collect()
}

#[derive(Clone, Copy)]
enum Path<'a> {
    Classic,
    DirectNewton,
    PaddedNewton,
    Packed(&'a [BoxSize]),
}

fn build(n: usize, path: Path<'_>) -> (Circuit, Vec<Wire>, Calls) {
    let mut c = Circuit::new(n);
    let mut calls = Calls::default();
    let mut row = c.inputs();
    if matches!(path, Path::Classic) {
        let y = classic(&mut c, row);
        return (c, y, calls);
    }
    let w = c.setup.root(n);
    let p = powers(&mut c, w, n);
    let mut h = vec![1; n];
    let mut column = vec![Wire::constant(1); n];
    let mut middle = vec![1; n];
    let mut sign_power = 1;
    for j in 1..n {
        let difference = c.setup.sub(1, p[j]);
        h[j] = c.setup.mul(h[j - 1], difference);
        let inv = c.setup.inv(h[j]);
        column[j] = Wire::constant(inv);
        let previous = c.setup.mul(sign_power, p[j - 1]);
        sign_power = c.setup.sub(0, previous);
        middle[j] = c.setup.mul(sign_power, inv);
    }
    let diagonal = |c: &mut Circuit, x: &mut [Wire], d: &[u32]| {
        for (v, &s) in x.iter_mut().zip(d) {
            *v = c.scale(*v, s);
        }
    };
    diagonal(&mut c, &mut row, &h);
    for upper in [true, false] {
        if upper {
            row.reverse();
        }
        row = match path {
            Path::DirectNewton => (0..n)
                .map(|i| {
                    let mut acc = ZERO;
                    for j in 0..=i {
                        let term = c.product(row[j], column[i - j]);
                        acc = c.add(acc, term);
                    }
                    acc
                })
                .collect(),
            Path::PaddedNewton => {
                let m = (2 * n - 1).next_power_of_two();
                let mut b = column.clone();
                row.resize(m, ZERO);
                b.resize(m, ZERO);
                let mut v = cyclic_fixed(&mut c, row, b);
                v.truncate(n);
                v
            }
            Path::Packed(levels) => {
                let mut v = packing::convolution(&mut c, &row, &column, levels, 0, &mut calls);
                v.truncate(n);
                v
            }
            Path::Classic => unreachable!(),
        };
        if upper {
            row.reverse();
            diagonal(&mut c, &mut row, &middle);
        } else {
            diagonal(&mut c, &mut row, &h);
        }
    }
    (c, row, calls)
}

// Remove unused full-product tails and unused padding by backtracking from the n outputs.
fn prune(c: &mut Circuit, outputs: &mut [Wire]) {
    let mut ids = vec![0u32; 1 + c.n + c.gates.len()];
    for w in outputs.iter() {
        ids[w.source as usize] = 1;
    }
    for (i, gate) in c.gates.iter().enumerate().rev() {
        if ids[c.n + 1 + i] != 0 {
            for w in gate {
                ids[w.source as usize] = 1;
            }
        }
    }
    for (i, id) in ids.iter_mut().take(c.n + 1).enumerate() {
        *id = i as u32;
    }
    let mut kept = 0;
    for i in 0..c.gates.len() {
        if ids[c.n + 1 + i] == 0 {
            continue;
        }
        ids[c.n + 1 + i] = (c.n + 1 + kept) as u32;
        c.gates[kept] = c.gates[i].map(|w| Wire {
            source: ids[w.source as usize],
            ..w
        });
        kept += 1;
    }
    c.gates.truncate(kept);
    c.gates.shrink_to_fit();
    for w in outputs {
        w.source = ids[w.source as usize];
    }
}

// Oracle uses a separate modular power implementation and direct dot products in u128.
fn modpow(mut a: u64, mut b: usize) -> u32 {
    let mut v = 1;
    while b != 0 {
        if b % 2 == 1 {
            v = v * a % u64::from(P);
        }
        a = a * a % u64::from(P);
        b /= 2;
    }
    v as u32
}
fn direct(x: &[u32], table: &[u32]) -> Vec<u32> {
    let n = x.len();
    (0..n)
        .map(|k| {
            let sum: u128 = x
                .iter()
                .enumerate()
                .map(|(j, &v)| u128::from(v) * u128::from(table[j * k % n]))
                .sum();
            (sum % u128::from(P)) as u32
        })
        .collect()
}
// An in-place numeric baseline shares each twiddle product between both butterfly outputs.
fn native(x: &[u32], table: &[u32]) -> (Vec<u32>, Ops) {
    let n = x.len();
    let mut ops = Ops::default();
    if !n.is_power_of_two() {
        let out = (0..n)
            .map(|k| {
                let mut sum = x[0];
                for j in 1..n {
                    let w = table[j * k % n];
                    let v = if w == 1 { x[j] } else { ops.mul(w, x[j]) };
                    sum = ops.add(sum, v);
                }
                sum
            })
            .collect();
        return (out, ops);
    }
    let mut out = x.to_vec();
    let mut j = 0;
    for i in 1..n {
        let mut bit = n / 2;
        while j & bit != 0 {
            j ^= bit;
            bit /= 2;
        }
        j ^= bit;
        if i < j {
            out.swap(i, j);
        }
    }
    let mut width = 2;
    while width <= n {
        for block in out.chunks_exact_mut(width) {
            let (left, right) = block.split_at_mut(width / 2);
            for (k, (a, b)) in left.iter_mut().zip(right).enumerate() {
                let v = if k == 0 {
                    *b
                } else {
                    ops.mul(*b, table[k * (n / width)])
                };
                let u = *a;
                *a = ops.add(u, v);
                *b = ops.sub(u, v);
            }
        }
        width *= 2;
    }
    (out, ops)
}
fn check(c: &Circuit, out: &[Wire]) -> (u32, Ops, usize, Ops, Ops) {
    let n = c.n;
    let root = modpow(3, (P as usize - 1) / n);
    let t: Vec<_> = (0..n).map(|j| modpow(root.into(), j)).collect();
    let mut native_setup = Ops::default();
    let native_root = native_setup.root(n);
    let mut native_table = vec![1; n];
    for j in 1..n {
        native_table[j] = native_setup.mul(native_table[j - 1], native_root);
    }
    assert_eq!(native_table, t);
    assert_eq!(t.iter().filter(|&&v| v == 1).count(), 1);
    assert_eq!(modpow(root.into(), n), 1);
    let mut arena = vec![0; 1 + n + c.gates.len()];
    let mut y = vec![0; n];
    let mut counts = Ops::default();
    let mut native_counts = Ops::default();
    for i in 0..n {
        let mut x = vec![0; n];
        x[i] = 1;
        counts = c.apply(out, &x, &mut arena, &mut y);
        let (conventional, counts_native) = native(&x, &native_table);
        native_counts = counts_native;
        assert_eq!(y, conventional);
        for (k, &v) in y.iter().enumerate() {
            assert_eq!(v, t[i * k % n]);
        }
    }
    let mut seed = 0x12dd_ff22u32;
    for case in 0..6 {
        let x: Vec<_> = (0..n)
            .map(|j| match case {
                0 => 0,
                1 => P - 1,
                2 => {
                    if j % 2 == 0 {
                        1
                    } else {
                        P - 1
                    }
                }
                _ => {
                    seed ^= seed << 13;
                    seed ^= seed >> 17;
                    seed ^= seed << 5;
                    seed % P
                }
            })
            .collect();
        c.apply(out, &x, &mut arena, &mut y);
        assert_eq!(y, direct(&x, &t));
        assert_eq!(y, native(&x, &native_table).0);
    }
    (
        root,
        counts,
        size_of_val(arena.as_slice()),
        native_counts,
        native_setup,
    )
}
const TOP: BoxSize = BoxSize {
    degree: 1,
    addresses: 119,
    jets: 18,
};
const INNER: BoxSize = BoxSize {
    degree: 1,
    addresses: 7,
    jets: 11,
};

fn report(n: usize, name: &str, path: Path<'_>) {
    let (mut c, mut out, calls) = build(n, path);
    let emitted = c.gates.len();
    prune(&mut c, &mut out);
    let (root, ops, arena, native_counts, native_setup) = check(&c, &out);
    let groups=calls.boxes.iter().map(|(&(depth,len,s),&count)|{
        let r=s.jets.div_ceil(2);
        format!(r#"{{"depth":{depth},"operand":{len},"e":{},"r":{},"addresses":{},"calls":{count},"padding_slots_per_operand":{},"recurrence_6er":{},"child_operand":{r},"aux_forward_live":{},"aux_forward_fixed":{},"aux_inverse":{}}}"#,
            s.degree,s.jets,s.addresses,s.degree*s.jets*s.addresses-len,6*s.degree*s.jets,count*r,count*r,count*(2*r-1))
    }).collect::<Vec<_>>().join(",");
    let leaves = calls
        .direct
        .iter()
        .map(|(&(depth, len, e), &count)| {
            format!(r#"{{"depth":{depth},"operand":{len},"degree":{e},"calls":{count}}}"#)
        })
        .collect::<Vec<_>>()
        .join(",");
    let (m, f_live, f_fixed, inv) = match path {
        Path::Classic if n.is_power_of_two() => (n, 1, 0, 0),
        Path::Classic => ((2 * n - 1).next_power_of_two(), 1, 1, 1),
        Path::PaddedNewton => ((2 * n - 1).next_power_of_two(), 2, 2, 2),
        _ => (0, 0, 0, 0),
    };
    println!(
        r#"{{"n":{n},"path":"{name}","root":{root},"basis_checked":{n},"other_inputs":6,"emitted_gates":{emitted},"gates":{},"online_add":{},"online_sub":{},"online_mul":{},"setup_add":{},"setup_sub":{},"setup_mul":{},"setup_inv_included":{},"arena_bytes":{arena},"input_output_bytes":{},"plan_bytes":{},"native_add":{},"native_sub":{},"native_mul":{},"native_setup_mul":{},"native_table_bytes":{},"radix_length":{m},"radix_forward_live":{f_live},"radix_forward_fixed":{f_fixed},"radix_inverse":{inv},"boxes":[{groups}],"direct_leaves":[{leaves}]}}"#,
        c.gates.len(),
        ops.add,
        ops.sub,
        ops.mul,
        c.setup.add,
        c.setup.sub,
        c.setup.mul,
        c.setup.inversions,
        8 * n,
        c.gates.capacity() * size_of::<[Wire; 2]>() + out.capacity() * size_of::<Wire>(),
        native_counts.add,
        native_counts.sub,
        native_counts.mul,
        native_setup.mul,
        4 * n
    );
}
// Enumerate only the packing axes supplied by Axis::new. At the outer
// level require strict descent in the proof's 6er call. At the inner
// level allow an occupied operand to shrink even if the proof cannot apply.
fn candidate_boxes(n: usize) -> impl Iterator<Item = BoxSize> {
    [(2, 3), (1, 7), (1, 119)]
        .into_iter()
        .flat_map(move |(degree, addresses)| {
            let plane = degree * addresses;
            ((8 * n).div_ceil(plane)..=9 * n / plane)
                .filter(move |&jets| {
                    jets.div_ceil(2) < n && (n - 1) / jets.div_ceil(2) < addresses.div_ceil(2)
                })
                .map(move |jets| BoxSize {
                    degree,
                    addresses,
                    jets,
                })
        })
}
fn screen_recursion() {
    let n = 256;
    report(n, "classical", Path::Classic);
    for outer in candidate_boxes(n).filter(|s| 6 * s.degree * s.jets < n) {
        let name = format!("outer-{}-{}-{}", outer.degree, outer.jets, outer.addresses);
        report(n, &name, Path::Packed(&[outer]));
        for inner in candidate_boxes(outer.jets.div_ceil(2)) {
            let name = format!(
                "{name}-inner-{}-{}-{}",
                inner.degree, inner.jets, inner.addresses
            );
            report(n, &name, Path::Packed(&[outer, inner]));
        }
    }
}

fn main() {
    match std::env::args().skip(1).collect::<Vec<_>>().as_slice() {
        [] => original_cases(),
        [arg] if arg == "--screen-recursion" => screen_recursion(),
        _ => {
            eprintln!("usage: cyclic_exact [--screen-recursion]");
            std::process::exit(2)
        }
    }
}

fn original_cases() {
    for n in [7, 16, 32, 256] {
        report(n, "classical", Path::Classic);
        report(n, "newton-direct", Path::DirectNewton);
        report(n, "newton-radix2", Path::PaddedNewton);
        if n == 256 {
            report(n, "packed", Path::Packed(&[TOP]));
            report(n, "packed-recursive", Path::Packed(&[TOP, INNER]));
            let extension = BoxSize {
                degree: 2,
                addresses: 3,
                jets: 12,
            };
            report(
                n,
                "packed-recursive-extension",
                Path::Packed(&[TOP, extension]),
            );
        } else {
            let s = BoxSize {
                degree: 2,
                addresses: 3,
                jets: (8 * n).div_ceil(6),
            };
            report(n, "packed-extension", Path::Packed(&[s]));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn whole_polynomial_before_newton_truncation() {
        for (n, levels) in [
            (
                7,
                vec![BoxSize {
                    degree: 2,
                    addresses: 3,
                    jets: 10,
                }],
            ),
            (256, vec![TOP, INNER]),
        ] {
            let mut c = Circuit::new(n);
            let x = c.inputs();
            let kernel: Vec<_> = (0..n).map(|i| Wire::constant((i * i + 1) as u32)).collect();
            let mut out =
                packing::convolution(&mut c, &x, &kernel, &levels, 0, &mut Calls::default());
            prune(&mut c, &mut out);
            let input: Vec<_> = (0..n).map(|i| P - 1 - i as u32).collect();
            let mut got = vec![0; 2 * n - 1];
            c.apply(&out, &input, &mut vec![0; 1 + n + c.gates.len()], &mut got);
            let mut expected = vec![0u128; 2 * n - 1];
            for (i, &v) in input.iter().enumerate() {
                for (j, k) in kernel.iter().enumerate() {
                    expected[i + j] += u128::from(v) * u128::from(k.factor);
                }
            }
            for (v, sum) in got.into_iter().zip(expected) {
                assert_eq!(u128::from(v), sum % u128::from(P));
            }
        }
    }
    #[test]
    fn all_forward_paths_match_every_basis() {
        original_cases();
    }
}
