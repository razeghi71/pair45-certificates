//! Full-rank sublattices of Z⁴ with big-integer entries, kept in upper-triangular HNF.

use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, ToPrimitive, Zero};

#[derive(Clone, Debug)]
pub struct Lat {
    pub b: Vec<Vec<BigInt>>, // rows, upper triangular HNF
}

fn modp(a: &BigInt, d: &BigInt) -> BigInt {
    a.mod_floor(d)
}

/// HNF (upper triangular) of the lattice spanned by `rows` + d·Z^n.
pub fn hnf_big(rows: &[Vec<BigInt>], n: usize, d: &BigInt) -> Vec<Vec<BigInt>> {
    let mut m: Vec<Vec<BigInt>> = rows.iter().map(|r| r.iter().map(|x| modp(x, d)).collect()).collect();
    let mut basis = vec![];
    for c in 0..n {
        let mut piv = vec![BigInt::zero(); n];
        piv[c] = d.clone();
        let mut rest = vec![];
        for row in m.into_iter() {
            if row[c].is_zero() {
                rest.push(row);
                continue;
            }
            let eg = piv[c].extended_gcd(&row[c]);
            let (g, x, y) = (eg.gcd, eg.x, eg.y);
            let a = &piv[c] / &g;
            let bq = &row[c] / &g;
            let mut np = vec![BigInt::zero(); n];
            let mut nr = vec![BigInt::zero(); n];
            for k in (c + 1)..n {
                np[k] = modp(&(&x * &piv[k] + &y * &row[k]), d);
                nr[k] = modp(&(&a * &row[k] - &bq * &piv[k]), d);
            }
            np[c] = g.abs();
            if g.is_negative() {
                for k in (c + 1)..n {
                    np[k] = modp(&(-&np[k]), d);
                }
            }
            piv = np;
            if nr.iter().any(|t| !t.is_zero()) {
                rest.push(nr);
            }
        }
        m = rest;
        basis.push(piv);
    }
    for i in 0..n {
        for j in 0..i {
            let q = basis[j][i].div_floor(&basis[i][i]);
            if !q.is_zero() {
                for k in i..n {
                    let t = &q * &basis[i][k];
                    basis[j][k] -= t;
                }
            }
        }
    }
    basis
}

impl Lat {
    pub fn scalar(bv: &BigInt) -> Lat {
        let mut b = vec![vec![BigInt::zero(); 4]; 4];
        for i in 0..4 {
            b[i][i] = bv.clone();
        }
        Lat { b }
    }
    pub fn index(&self) -> BigInt {
        let mut d = BigInt::one();
        for i in 0..4 {
            d *= &self.b[i][i];
        }
        d
    }
    pub fn log10_index(&self) -> f64 {
        let d = self.index();
        let bits = d.bits() as f64;
        let shift = if bits > 60.0 { bits as u64 - 60 } else { 0 };
        let top = (&d >> shift).to_f64().unwrap();
        top.log10() + shift as f64 * 2f64.log10()
    }
    /// Is every row of `other` in this lattice? (Exact division by the triangular basis.)
    pub fn contains(&self, other: &Lat) -> bool {
        for row in &other.b {
            let mut v = row.clone();
            for i in 0..4 {
                let (qt, r) = v[i].div_rem(&self.b[i][i]);
                if !r.is_zero() {
                    return false;
                }
                for k in i..4 {
                    let t = &qt * &self.b[i][k];
                    v[k] -= t;
                }
            }
            if v.iter().any(|x| !x.is_zero()) {
                return false;
            }
        }
        true
    }
    /// Entries of row j reduced mod m.
    pub fn row_mod(&self, j: usize, m: u64) -> [u64; 4] {
        let mb = BigInt::from(m);
        let mut out = [0u64; 4];
        for k in 0..4 {
            out[k] = self.b[j][k].mod_floor(&mb).to_u64().unwrap();
        }
        out
    }
    /// The sublattice {Σ c_j b_j : c ∈ R}, R given by a 4×4 basis with determinant `det_r`.
    pub fn sublattice(&self, r: &[Vec<i128>], det_r: u64) -> Lat {
        let mut rows = vec![];
        for i in 0..4 {
            let mut row = vec![BigInt::zero(); 4];
            for j in 0..4 {
                if r[i][j] == 0 {
                    continue;
                }
                let c = BigInt::from(r[i][j]);
                for k in 0..4 {
                    row[k] += &c * &self.b[j][k];
                }
            }
            rows.push(row);
        }
        let d = self.index() * BigInt::from(det_r);
        Lat { b: hnf_big(&rows, 4, &d) }
    }
    pub fn to_string(&self) -> String {
        self.b.iter().map(|r| r.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")).collect::<Vec<_>>().join("\n")
    }
    pub fn from_string(s: &str) -> Lat {
        let b: Vec<Vec<BigInt>> = s
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(|l| l.split_whitespace().map(|t| t.parse::<BigInt>().unwrap()).collect())
            .collect();
        assert!(b.len() == 4 && b.iter().all(|r| r.len() == 4));
        Lat { b }
    }
}
