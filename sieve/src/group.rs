//! Enumeration of a finite subgroup ⟨g₁,…,g_r⟩ ⊂ J(F_p) with digit vectors and relations,
//! and Hermite normal forms of small integer lattices.

use crate::jac::{Div, Jac};
use rustc_hash::FxHashMap;

/// H = ⟨g₁..g_r⟩ enumerated in mixed-radix order: element number
/// n = i₁ + k₁(i₂ + k₂(i₃ + …)) is Σ i_j g_j with 0 ≤ i_j < k_j.
/// rel[j] = k_j e_j − Σ_{i<j} c_i e_i is a relation; together they generate all relations.
pub struct Sub {
    pub elems: Vec<Div>,
    pub index: FxHashMap<u128, u32>,
    pub k: Vec<u64>,
    pub rel: Vec<Vec<i64>>,
}

impl Sub {
    pub fn len(&self) -> usize {
        self.elems.len()
    }
    pub fn digits(&self, mut n: u64) -> Vec<i64> {
        let mut d = vec![0i64; self.k.len()];
        for (j, &kj) in self.k.iter().enumerate() {
            d[j] = (n % kj) as i64;
            n /= kj;
        }
        d
    }
    pub fn lookup(&self, p: u64, x: &Div) -> Option<u32> {
        self.index.get(&x.key(p)).copied()
    }
}

/// Enumerate ⟨gens⟩; None if its size would exceed `cap`.
pub fn enumerate(jac: &Jac, gens: &[Div], cap: usize) -> Option<Sub> {
    let p = jac.p();
    let r = gens.len();
    let mut elems = vec![Div::ZERO];
    let mut index: FxHashMap<u128, u32> = FxHashMap::default();
    index.insert(Div::ZERO.key(p), 0);
    let mut ks = vec![];
    let mut rel = vec![];
    for j in 0..r {
        let g = gens[j];
        let size0 = elems.len();
        // smallest k ≥ 1 with k g ∈ H_{j-1}
        let mut cur = g;
        let mut k: u64 = 1;
        let hit;
        loop {
            if let Some(&n) = index.get(&cur.key(p)) {
                hit = n;
                break;
            }
            k += 1;
            if (k as usize).saturating_mul(size0) > cap {
                return None;
            }
            cur = jac.add(&cur, &g);
        }
        // relation k e_j − digits(hit)
        let mut rv = vec![0i64; r];
        {
            let mut n = hit as u64;
            for (i, &ki) in ks.iter().enumerate() {
                rv[i] = -((n % ki) as i64);
                n /= ki;
            }
        }
        rv[j] = k as i64;
        rel.push(rv);
        ks.push(k);
        if k > 1 {
            elems.reserve(size0 * (k as usize - 1));
            index.reserve(size0 * (k as usize - 1));
            for i in 1..k as usize {
                for h in 0..size0 {
                    let e = jac.add(&elems[(i - 1) * size0 + h], &g);
                    let n = elems.len() as u32;
                    elems.push(e);
                    index.insert(e.key(p), n);
                }
            }
        }
    }
    Some(Sub { elems, index, k: ks, rel })
}

/// Size of ⟨gens⟩ ⊂ (a group killed by l^e), by enumeration with cap. None if > cap.
pub fn subgroup_size(jac: &Jac, gens: &[Div], cap: usize) -> Option<usize> {
    let nz: Vec<Div> = gens.iter().copied().filter(|g| !g.is_zero()).collect();
    if nz.is_empty() {
        return Some(1);
    }
    enumerate(jac, &nz, cap).map(|s| s.len())
}

fn egcd(a: i128, b: i128) -> (i128, i128, i128) {
    // returns (g, x, y) with g = a x + b y, g ≥ 0
    let (mut r0, mut r1) = (a, b);
    let (mut x0, mut x1) = (1i128, 0i128);
    let (mut y0, mut y1) = (0i128, 1i128);
    while r1 != 0 {
        let q = r0.div_euclid(r1);
        let t = r0 - q * r1;
        r0 = r1;
        r1 = t;
        let t = x0 - q * x1;
        x0 = x1;
        x1 = t;
        let t = y0 - q * y1;
        y0 = y1;
        y1 = t;
    }
    if r0 < 0 {
        (-r0, -x0, -y0)
    } else {
        (r0, x0, y0)
    }
}

/// Upper-triangular HNF basis (n×n, positive diagonal, 0 ≤ above-diagonal entries < diagonal)
/// of the lattice spanned by `rows` together with d·Z^n. If d is a multiple of the determinant
/// of the lattice spanned by `rows` (full rank), this is the HNF of that lattice. Entries in
/// columns not yet processed are reduced mod d (adding vectors of d·Z^n).
pub fn hnf_mod(rows: &[Vec<i128>], n: usize, d: i128) -> Vec<Vec<i128>> {
    let mut m: Vec<Vec<i128>> = rows.iter().map(|r| r.iter().map(|&x| x.rem_euclid(d)).collect()).collect();
    let mut basis: Vec<Vec<i128>> = vec![];
    for c in 0..n {
        // pivot starts as d·e_c; fold every row with a nonzero entry in column c into it
        let mut piv: Vec<i128> = vec![0; n];
        piv[c] = d;
        let mut rest = Vec::with_capacity(m.len());
        for row in m.into_iter() {
            if row[c] == 0 {
                rest.push(row);
                continue;
            }
            let (g, x, y) = egcd(piv[c], row[c]);
            let a = piv[c] / g;
            let b = row[c] / g;
            let mut np = vec![0i128; n];
            let mut nr = vec![0i128; n];
            for k in (c + 1)..n {
                np[k] = (x * piv[k] + y * row[k]).rem_euclid(d);
                nr[k] = (a * row[k] - b * piv[k]).rem_euclid(d);
            }
            np[c] = g;
            piv = np;
            if nr.iter().any(|&t| t != 0) {
                rest.push(nr);
            }
        }
        m = rest;
        basis.push(piv);
    }
    // reduce above-diagonal entries, column by column
    for i in 0..n {
        for j in 0..i {
            let q = basis[j][i].div_euclid(basis[i][i]);
            if q != 0 {
                for k in i..n {
                    basis[j][k] -= q * basis[i][k];
                }
            }
        }
    }
    basis
}

/// Canonical representative of v modulo the lattice with upper-triangular HNF basis h.
pub fn reduce_hnf(h: &[Vec<i128>], v: &mut [i128]) {
    let n = v.len();
    for i in 0..n {
        let q = v[i].div_euclid(h[i][i]);
        if q != 0 {
            for k in i..n {
                v[k] -= q * h[i][k];
            }
        }
    }
}
