//! Curve data shared by both sieve stages: basis images, known points, allowed set A_q.

use crate::count::{group_order, Rng, FC};
use crate::factor::factor;
use crate::ff::{Fp, SqTable};
use crate::jac::{Div, Jac};

pub const XS: [i64; 4] = [-10, -5, 0, 5];

/// A rational point (xn/xd, yn/yd) of C with its vector v ∈ Z⁴ (j(P) = Σ v_k D_k).
#[derive(Clone, Copy, Debug)]
pub struct Pt {
    pub xn: i64,
    pub xd: i64,
    pub yn: i64,
    pub yd: i64,
    pub v: [i64; 4],
}

const fn ip(x: i64, y: i64, v: [i64; 4]) -> Pt {
    Pt { xn: x, xd: 1, yn: y, yd: 1, v }
}

/// Known integral points of D, as points (X, Y) of C with their vectors w ∈ Z⁴.
pub const WPTS: [Pt; 12] = [
    ip(-10, 125, [1, 0, 0, 0]),
    ip(-5, 125, [0, 1, 0, 0]),
    ip(0, 125, [0, 0, 1, 0]),
    ip(5, 125, [0, 0, 0, 1]),
    ip(-10, -125, [-1, 0, 0, 0]),
    ip(-5, -125, [0, -1, 0, 0]),
    ip(0, -125, [0, 0, -1, 0]),
    ip(5, -125, [0, 0, 0, -1]),
    ip(10, 125, [-1, -1, -1, -1]),
    ip(10, -125, [1, 1, 1, 1]),
    ip(15, 625, [1, 0, 2, 2]),
    ip(35, 6875, [-1, 1, 1, -1]),
];

/// Integral points of C that are not images of points of D (4Y/125 + 5 not a square).
pub const C_ONLY: [Pt; 2] = [ip(15, -625, [-1, 0, -2, -2]), ip(35, -6875, [1, -1, -1, 1])];

/// Non-integral rational points of C (vectors found by `mwsieve findvec`, checked at every prime).
pub const C_RAT: [Pt; 4] = [
    Pt { xn: -31, xd: 4, yn: 5207, yd: 32, v: RAT_V[0] },
    Pt { xn: -31, xd: 4, yn: -5207, yd: 32, v: RAT_V[1] },
    Pt { xn: 100, xd: 9, yn: 49375, yd: 243, v: RAT_V[2] },
    Pt { xn: 100, xd: 9, yn: -49375, yd: 243, v: RAT_V[3] },
];
pub const RAT_V: [[i64; 4]; 4] = [[2, 2, 4, 2], [-2, -2, -4, -2], [0, 2, 1, 2], [0, -2, -1, -2]];

/// Run configuration. Production: square condition with d = 1, W = WPTS, the 5 classes mod 2.
/// Positive controls (`--control c1|c2|c3`) change the allowed set A_q, W and the start.
pub struct Config {
    pub name: &'static str,
    /// 0: no square condition; d ≠ 0: require d·(4Y/125 + 5) to be a square or 0
    pub sqd: i64,
    pub w: Vec<Pt>,
    /// points that must survive Stage A but are not in W
    pub probes: Vec<Pt>,
    pub start16: bool,
    pub qmin_a: u64,
}

static CFG: std::sync::OnceLock<Config> = std::sync::OnceLock::new();

pub fn set_control(name: &str) {
    let c = match name {
        "prod" => Config { name: "prod", sqd: 1, w: WPTS.to_vec(), probes: vec![], start16: false, qmin_a: 3 },
        // C alone: all known rational points of C in W
        "c1" => Config {
            name: "c1",
            sqd: 0,
            w: WPTS.iter().chain(C_ONLY.iter()).chain(C_RAT.iter()).copied().collect(),
            probes: vec![],
            start16: true,
            qmin_a: 5,
        },
        // C alone, but W = points of D only: the other points of C must survive (no closing)
        "c2" => Config {
            name: "c2",
            sqd: 0,
            w: WPTS.to_vec(),
            probes: C_ONLY.iter().chain(C_RAT.iter()).copied().collect(),
            start16: true,
            qmin_a: 5,
        },
        // twisted square condition d = −15: (15, −625) satisfies it, none of WPTS does
        "c3" => Config { name: "c3", sqd: -15, w: vec![C_ONLY[0]], probes: vec![], start16: true, qmin_a: 3 },
        _ => panic!("unknown control {}", name),
    };
    CFG.set(c).ok().expect("config set twice");
}

pub fn cfg() -> &'static Config {
    CFG.get_or_init(|| Config { name: "prod", sqd: 1, w: WPTS.to_vec(), probes: vec![], start16: false, qmin_a: 3 })
}

/// The square condition on t = 4Y/125 + 5 under the current configuration (sq: table of squares).
#[inline]
pub fn t_ok_table(fp: &Fp, sq: &SqTable, t: u64) -> bool {
    match cfg().sqd {
        0 => true,
        d => sq.is_sq(fp.mul(fp.from_i64(d), t)),
    }
}

pub const BAD: [u64; 4] = [2, 5, 29, 1009];

pub fn basis_images(jac: &Jac) -> [Div; 4] {
    let fp = &jac.fp;
    let mut out = [Div::ZERO; 4];
    for k in 0..4 {
        out[k] = jac.point(fp.from_i64(XS[k]), fp.from_i64(125));
    }
    out
}

pub fn combo(jac: &Jac, db: &[Div; 4], c: &[i64; 4]) -> Div {
    let mut s = Div::ZERO;
    for k in 0..4 {
        if c[k] != 0 {
            s = jac.add(&s, &jac.mul_i64(&db[k], c[k]));
        }
    }
    s
}

/// Is the class `s` equal to P − ∞ with P ∈ A_q (affine, square condition of the configuration)?
#[inline]
pub fn in_allowed(fp: &Fp, inv125: u64, s: &Div) -> bool {
    if s.deg != 1 {
        return false;
    }
    let y = s.v0;
    let t = fp.add(fp.mul(4, fp.mul(y, inv125)), 5 % fp.p);
    match cfg().sqd {
        0 => true,
        d => fp.legendre(fp.mul(fp.from_i64(d), t)) >= 0,
    }
}

/// Reduction of a rational point mod q (None if q divides a denominator).
pub fn reduce_pt(jac: &Jac, p: &Pt) -> Option<Div> {
    let fp = &jac.fp;
    let q = fp.p as i64;
    if p.xd % q == 0 || p.yd % q == 0 {
        return None;
    }
    let x = fp.mul(fp.from_i64(p.xn), fp.inv(fp.from_i64(p.xd)));
    let y = fp.mul(fp.from_i64(p.yn), fp.inv(fp.from_i64(p.yd)));
    Some(jac.point(x, y))
}

pub struct PrimeData {
    pub q: u64,
    pub m: u64,
    pub fac: Vec<(u64, u32)>,
    pub db: [Div; 4],
    pub w: Vec<Div>,
    pub probes: Vec<Div>,
}

/// Group order, factorisation, D̃_k, W̃, with the checks m·D̃_k = 0 and Σ w_k D̃_k = point(w).
pub fn prime_data(q: u64, seed: u64) -> Result<PrimeData, &'static str> {
    if BAD.contains(&q) {
        return Err("bad");
    }
    let jac = Jac::new(q, &FC);
    let fp = jac.fp;
    let sq = SqTable::new(&fp);
    let mut rng = Rng(seed ^ q.wrapping_mul(0x9E3779B97F4A7C15));
    let o = group_order(&jac, &sq, &mut rng).ok_or("order")?;
    let db = basis_images(&jac);
    for d in &db {
        if !jac.mul_u64(d, o.n).is_zero() {
            return Err("m·D != 0");
        }
    }
    let mut w = vec![];
    let mut probes = vec![];
    for (list, out) in [(&cfg().w, &mut w), (&cfg().probes, &mut probes)] {
        for p in list.iter() {
            let pt = reduce_pt(&jac, p).ok_or("denominator")?;
            if combo(&jac, &db, &p.v) != pt {
                panic!("MW relation mismatch at q={} for point {:?}", q, p);
            }
            out.push(pt);
        }
    }
    Ok(PrimeData { q, m: o.n, fac: factor(o.n), db, w, probes })
}

pub fn primes_between(a: u64, b: u64) -> Vec<u64> {
    // simple segmented-free sieve up to b
    let n = b as usize + 1;
    let mut is = vec![true; n];
    is[0] = false;
    if n > 1 {
        is[1] = false;
    }
    let mut i = 2;
    while i * i < n {
        if is[i] {
            let mut j = i * i;
            while j < n {
                is[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (a as usize..n).filter(|&k| is[k]).map(|k| k as u64).filter(|q| !BAD.contains(q)).collect()
}

