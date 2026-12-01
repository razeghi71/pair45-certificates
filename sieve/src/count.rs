//! Point counts and the group order #J(F_p).

use crate::ff::{Fp, SqTable};
use crate::jac::{Div, Jac};
use rustc_hash::FxHashMap;

/// The curve C: y² = x⁵ − 125x³ + 2500x + 15625 as [f0..f4].
pub const FC: [i64; 5] = [15625, 2500, 0, -125, 0];

pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        // splitmix64
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// Values f(0), f(1), ..., f(p-1) by finite differences (degree 5); calls `g(x, f(x))`.
pub fn for_each_fx<G: FnMut(u64, u64)>(jac: &Jac, mut g: G) {
    let fp = &jac.fp;
    let p = fp.p;
    let n = 6usize.min(p as usize);
    let mut d = [0u64; 6];
    for i in 0..n {
        d[i] = jac.eval_f(i as u64);
    }
    if (p as usize) <= 6 {
        for x in 0..p {
            g(x, d[x as usize]);
        }
        return;
    }
    for k in 1..6 {
        for i in (k..6).rev() {
            d[i] = fp.sub(d[i], d[i - 1]);
        }
    }
    // d[0] = f(0), d[k] = k-th forward difference at 0
    for x in 0..p {
        g(x, d[0]);
        d[0] = fp.add(d[0], d[1]);
        d[1] = fp.add(d[1], d[2]);
        d[2] = fp.add(d[2], d[3]);
        d[3] = fp.add(d[3], d[4]);
        d[4] = fp.add(d[4], d[5]);
    }
}

/// #C(F_p) (one point at infinity).
pub fn count_points(jac: &Jac, sq: &SqTable) -> u64 {
    let mut n = 1u64;
    for_each_fx(jac, |_, v| {
        if v == 0 {
            n += 1;
        } else if sq.is_sq(v) {
            n += 2;
        }
    });
    n
}

/// A random affine point (as P − ∞); the zero class if none is found (tiny p only).
pub fn random_point(jac: &Jac, rng: &mut Rng) -> Div {
    let fp = &jac.fp;
    for _ in 0..(64 * fp.p + 64) {
        let x = rng.below(fp.p);
        let v = jac.eval_f(x);
        if v == 0 {
            continue;
        }
        if let Some(y) = fp.sqrt(v) {
            let y = if rng.next() & 1 == 1 { y } else { fp.neg(y) };
            return jac.point(x, y);
        }
    }
    Div::ZERO
}

pub fn random_div(jac: &Jac, rng: &mut Rng) -> Div {
    let a = random_point(jac, rng);
    let b = random_point(jac, rng);
    jac.add(&a, &b)
}

/// All a2 in [lo, hi] with (n0 + a2)·D = 0, by baby-step giant-step. None if D has small order.
fn bsgs_candidates(jac: &Jac, d: &Div, n0: i128, lo: i64, hi: i64) -> Option<Vec<i64>> {
    let p = jac.p();
    let w = (hi - lo + 1) as u64;
    let s = ((w as f64).sqrt().ceil() as u64).max(1);
    let mut table: FxHashMap<u128, u64> = FxHashMap::default();
    table.reserve(s as usize);
    let mut cur = Div::ZERO;
    for j in 0..s {
        if table.insert(cur.key(p), j).is_some() {
            return None; // order of D ≤ s
        }
        cur = jac.add(&cur, d);
    }
    let step = cur; // s·D
    let start = n0 + lo as i128;
    assert!(start > 0);
    let mut g = jac.mul_u128(d, start as u128);
    let mut out = vec![];
    let mut i = 0u64;
    while i * s < w {
        let ng = jac.neg(&g);
        if let Some(&j) = table.get(&ng.key(p)) {
            let a2 = lo + (i * s + j) as i64;
            if a2 <= hi {
                out.push(a2);
            }
        }
        g = jac.add(&g, &step);
        i += 1;
    }
    Some(out)
}

pub struct Order {
    pub a1: i64,
    pub a2: i64,
    pub n: u64,
}

pub fn twist(p: u64) -> Jac {
    let fp = Fp::new(p);
    let mut d = 2u64;
    while fp.legendre(d) != -1 {
        d += 1;
    }
    let d2 = fp.mul(d, d);
    let d4 = fp.mul(d2, d2);
    let d5 = fp.mul(d4, d);
    let c3 = fp.mul(fp.from_i64(-125), d2);
    let c1 = fp.mul(2500, d4);
    let c0 = fp.mul(15625 % p, d5);
    Jac::new(p, &[c0 as i64, c1 as i64, 0, c3 as i64, 0])
}

/// #J(F_p) from a1 (point count) and a BSGS search for a2, confirmed on the quadratic twist.
pub fn group_order(jac: &Jac, sq: &SqTable, rng: &mut Rng) -> Option<Order> {
    let p = jac.p() as i64;
    let a1 = count_points(jac, sq) as i64 - p - 1;
    let pf = p as f64;
    let lo = (2.0 * pf.sqrt() * (a1.abs() as f64) - 2.0 * pf).floor() as i64 - 2;
    let hi = (a1 * a1) / 4 + 2 * p + 2;
    let n0 = 1 + a1 as i128 + (p as i128) * (a1 as i128) + (p as i128) * (p as i128);
    let mut cands: Option<Vec<i64>> = None;
    let mut tries = 0;
    let mut good = 0;
    while tries < 12 && good < 3 {
        tries += 1;
        let d = random_div(jac, rng);
        let c = match bsgs_candidates(jac, &d, n0, lo, hi) {
            Some(c) => c,
            None => continue,
        };
        good += 1;
        cands = Some(match cands {
            None => c,
            Some(prev) => prev.into_iter().filter(|x| c.contains(x)).collect(),
        });
        if cands.as_ref().unwrap().len() <= 1 && good >= 2 {
            break;
        }
    }
    let mut cands = cands?;
    // twist: #J^t = 1 − a1 + a2 − p a1 + p²
    let tj = twist(jac.p());
    let mut k = 0;
    while k < 4 && !cands.is_empty() {
        let dt = random_div(&tj, rng);
        cands.retain(|&a2| {
            let nt = 1 - a1 as i128 + a2 as i128 - (p as i128) * (a1 as i128) + (p as i128) * (p as i128);
            tj.mul_u128(&dt, nt as u128).is_zero()
        });
        k += 1;
    }
    if cands.len() != 1 {
        return None;
    }
    let a2 = cands[0];
    let n = (n0 + a2 as i128) as u64;
    Some(Order { a1, a2, n })
}

/// Order of D given a multiple n with known factorisation.
pub fn order_of(jac: &Jac, d: &Div, n: u64, fac: &[(u64, u32)]) -> u64 {
    let mut o = n;
    for &(l, e) in fac {
        for _ in 0..e {
            if jac.mul_u64(d, o / l).is_zero() {
                o /= l;
            } else {
                break;
            }
        }
    }
    o
}
