//! Independent Stage-A Mordell–Weil sieve for Y^2 = X^5 - 125X^3 + 2500X + 15625, sharing no code with sieve/.
//! Run in this directory: `cargo run --release -- 5 rerun.log` (inputs group_orders_magma.txt, lift_order.txt;
//! START16=1 for 16 start cosets, CONTROL=1 for curve C without square condition). Expected: "S==W:true" from lift 6 on.
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::io::Write;

// ---------------------------------------------------------------- F_p polynomials
const CAP: usize = 14;
#[derive(Clone, Copy)]
struct Poly { c: [u64; CAP], d: i32 }
#[derive(Clone, Copy)]
struct Fp { p: u64 }
impl Fp {
    fn red(&self, a: u64) -> u64 { a % self.p }
    fn mul(&self, a: u64, b: u64) -> u64 { a * b % self.p }
    fn add(&self, a: u64, b: u64) -> u64 { let s = a + b; if s >= self.p { s - self.p } else { s } }
    fn sub(&self, a: u64, b: u64) -> u64 { if a >= b { a - b } else { a + self.p - b } }
    fn pow(&self, mut a: u64, mut e: u64) -> u64 { let mut r = 1; a %= self.p; while e > 0 { if e & 1 == 1 { r = self.mul(r, a); } a = self.mul(a, a); e >>= 1; } r }
    fn inv(&self, a: u64) -> u64 { assert!(a % self.p != 0); self.pow(a, self.p - 2) }
}
impl Poly {
    fn zero() -> Poly { Poly { c: [0; CAP], d: -1 } }
    fn cst(a: u64) -> Poly { let mut p = Poly::zero(); p.c[0] = a; p.norm(); p }
    fn norm(&mut self) { let mut d = CAP as i32 - 1; while d >= 0 && self.c[d as usize] == 0 { d -= 1; } self.d = d; }
    fn lead(&self) -> u64 { self.c[self.d as usize] }
}
fn padd(f: &Fp, a: &Poly, b: &Poly) -> Poly { let mut r = Poly::zero(); for i in 0..CAP { r.c[i] = f.add(a.c[i], b.c[i]); } r.norm(); r }
fn psub(f: &Fp, a: &Poly, b: &Poly) -> Poly { let mut r = Poly::zero(); for i in 0..CAP { r.c[i] = f.sub(a.c[i], b.c[i]); } r.norm(); r }
fn pneg(f: &Fp, a: &Poly) -> Poly { psub(f, &Poly::zero(), a) }
fn pscale(f: &Fp, a: &Poly, s: u64) -> Poly { let mut r = Poly::zero(); for i in 0..CAP { r.c[i] = f.mul(a.c[i], s); } r.norm(); r }
fn pmul(f: &Fp, a: &Poly, b: &Poly) -> Poly {
    let mut r = Poly::zero();
    if a.d < 0 || b.d < 0 { return r; }
    assert!((a.d + b.d) < CAP as i32, "degree overflow");
    let mut acc = [0u64; CAP];
    for i in 0..=a.d as usize { if a.c[i] == 0 { continue; } for j in 0..=b.d as usize { acc[i + j] += a.c[i] * b.c[j]; } }
    for i in 0..CAP { r.c[i] = f.red(acc[i]); }
    r.norm(); r
}
fn pdivrem(f: &Fp, a: &Poly, b: &Poly) -> (Poly, Poly) {
    assert!(b.d >= 0);
    let mut q = Poly::zero(); let mut r = *a;
    let il = f.inv(b.lead());
    while r.d >= b.d {
        let s = (r.d - b.d) as usize; let c = f.mul(r.lead(), il);
        q.c[s] = c;
        for j in 0..=b.d as usize { r.c[s + j] = f.sub(r.c[s + j], f.mul(c, b.c[j])); }
        r.norm();
    }
    q.norm(); (q, r)
}
fn pmod(f: &Fp, a: &Poly, b: &Poly) -> Poly { pdivrem(f, a, b).1 }
fn pdiv_exact(f: &Fp, a: &Poly, b: &Poly) -> Poly { let (q, r) = pdivrem(f, a, b); assert!(r.d < 0, "inexact division"); q }
/// returns (g monic, s, t) with s a + t b = g
fn pxgcd(f: &Fp, a: &Poly, b: &Poly) -> (Poly, Poly, Poly) {
    let (mut r0, mut r1) = (*a, *b);
    let (mut s0, mut s1) = (Poly::cst(1), Poly::zero());
    let (mut t0, mut t1) = (Poly::zero(), Poly::cst(1));
    while r1.d >= 0 {
        let (q, r) = pdivrem(f, &r0, &r1);
        let s2 = psub(f, &s0, &pmul(f, &q, &s1));
        let t2 = psub(f, &t0, &pmul(f, &q, &t1));
        r0 = r1; r1 = r; s0 = s1; s1 = s2; t0 = t1; t1 = t2;
    }
    if r0.d < 0 { return (r0, s0, t0); }
    let il = f.inv(r0.lead());
    (pscale(f, &r0, il), pscale(f, &s0, il), pscale(f, &t0, il))
}

// ---------------------------------------------------------------- Jacobian (Mumford, Cantor)
#[derive(Clone, Copy)]
struct Div { u: Poly, v: Poly }
struct Jac { f: Fp, fx: Poly }
impl Jac {
    fn new(p: u64) -> Jac {
        let f = Fp { p };
        let mut fx = Poly::zero();
        let co: [i64; 6] = [15625, 2500, 0, -125, 0, 1];
        for i in 0..6 { fx.c[i] = (co[i].rem_euclid(p as i64)) as u64; }
        fx.norm();
        Jac { f, fx }
    }
    fn zero(&self) -> Div { Div { u: Poly::cst(1), v: Poly::zero() } }
    fn is_zero(&self, a: &Div) -> bool { a.u.d == 0 }
    fn point(&self, x: u64, y: u64) -> Div {
        let mut u = Poly::zero(); u.c[1] = 1; u.c[0] = self.f.sub(0, x % self.f.p); u.norm();
        Div { u, v: Poly::cst(y % self.f.p) }
    }
    fn valid(&self, a: &Div) -> bool {
        let f = &self.f;
        a.u.d <= 2 && a.u.lead() == 1 && a.v.d < a.u.d && pmod(f, &psub(f, &self.fx, &pmul(f, &a.v, &a.v)), &a.u).d < 0
    }
    fn add(&self, a: &Div, b: &Div) -> Div {
        let f = &self.f;
        let (d0, h1, h2) = pxgcd(f, &a.u, &b.u);
        let (d, c1, c2) = pxgcd(f, &d0, &padd(f, &a.v, &b.v));
        let (s1, s2, s3) = (pmul(f, &c1, &h1), pmul(f, &c1, &h2), c2);
        let dd = pmul(f, &d, &d);
        let mut u = pdiv_exact(f, &pmul(f, &a.u, &b.u), &dd);
        let num = padd(f, &padd(f, &pmul(f, &s1, &pmul(f, &a.u, &b.v)), &pmul(f, &s2, &pmul(f, &b.u, &a.v))),
                       &pmul(f, &s3, &padd(f, &pmul(f, &a.v, &b.v), &self.fx)));
        let mut v = pmod(f, &pdiv_exact(f, &num, &d), &u);
        while u.d > 2 {
            let nu = pdiv_exact(f, &psub(f, &self.fx, &pmul(f, &v, &v)), &u);
            v = pmod(f, &pneg(f, &v), &nu);
            u = nu;
        }
        let il = f.inv(u.lead());
        u = pscale(f, &u, il);
        v = pmod(f, &v, &u);
        Div { u, v }
    }
    fn neg(&self, a: &Div) -> Div { Div { u: a.u, v: pneg(&self.f, &a.v) } }
    fn mul(&self, a: &Div, mut n: u64) -> Div {
        let mut r = self.zero(); let mut b = *a;
        while n > 0 { if n & 1 == 1 { r = self.add(&r, &b); } n >>= 1; if n > 0 { b = self.add(&b, &b); } }
        r
    }
    fn key(&self, a: &Div) -> u128 {
        let mut k: u128 = a.u.d as u128;
        for i in 0..2 { k = (k << 20) | a.u.c[i] as u128; }
        for i in 0..2 { k = (k << 20) | a.v.c[i] as u128; }
        k
    }
}

// ---------------------------------------------------------------- integer lattices (row HNF)
type M4 = [[i64; 4]; 4];
/// HNF (upper triangular rows, 0 <= entries above... reduced) of the lattice generated by rows `g`.
fn hnf(g: &[[i64; 4]]) -> M4 {
    let mut rows: Vec<[i128; 4]> = g.iter().map(|r| [r[0] as i128, r[1] as i128, r[2] as i128, r[3] as i128]).collect();
    let mut h = [[0i64; 4]; 4];
    let mut out: Vec<[i128; 4]> = vec![];
    for col in 0..4 {
        // gcd-combine all rows on this column
        loop {
            let nz: Vec<usize> = (0..rows.len()).filter(|&i| rows[i][col] != 0).collect();
            if nz.len() <= 1 { break; }
            let piv = *nz.iter().min_by_key(|&&i| rows[i][col].abs()).unwrap();
            for &i in &nz { if i == piv { continue; }
                let qd = rows[i][col].div_euclid(rows[piv][col]);
                for k in 0..4 { rows[i][k] -= qd * rows[piv][k]; } }
        }
        let pos = (0..rows.len()).find(|&i| rows[i][col] != 0).expect("lattice not full rank");
        let mut r = rows.remove(pos);
        if r[col] < 0 { for k in 0..4 { r[k] = -r[k]; } }
        out.push(r);
    }
    // reduce entries above the diagonal
    for j in 0..4 { for i in j + 1..4 {
        let qd = out[j][i].div_euclid(out[i][i]);
        for k in 0..4 { out[j][k] -= qd * out[i][k]; } } }
    for i in 0..4 { for k in 0..4 { h[i][k] = out[i][k] as i64; } }
    h
}
fn reduce(h: &M4, v: &mut [i64; 4]) { for i in 0..4 { let qd = v[i].div_euclid(h[i][i]); if qd != 0 { for k in i..4 { v[k] -= qd * h[i][k]; } } } }
fn code(h: &M4, v: &[i64; 4]) -> u64 { let mut w = *v; reduce(h, &mut w); let mut c = 0u64; let mut r = 1u64; for i in 0..4 { c += w[i] as u64 * r; r *= h[i][i] as u64; } c }
fn decode(h: &M4, mut c: u64) -> [i64; 4] { let mut v = [0i64; 4]; for i in 0..4 { let r = h[i][i] as u64; v[i] = (c % r) as i64; c /= r; } v }
fn size(h: &M4) -> u64 { (0..4).map(|i| h[i][i] as u64).product() }

// ---------------------------------------------------------------- per-prime tables
struct Comp { li: usize, l: u64, hn: Vec<M4> /* hn[b] = HNF(Lambda_l + l^b Z^4), b = 0..=E */ }
struct QT { q: u64, comps: Vec<Comp>, tuples: Vec<u32> /* ncomps codes per tuple, at level E */, npts: usize, ndrop: usize }

fn lpow(l: u64, b: u32) -> i64 { (l as i64).pow(b) }

/// enumerate <g_1..g_4>; returns (map key -> coefficient vector, relations) or None if > cap
fn enumerate(j: &Jac, g: &[Div; 4], cap: usize) -> Option<(FxHashMap<u128, [i64; 4]>, Vec<[i64; 4]>)> {
    let mut map: FxHashMap<u128, [i64; 4]> = FxHashMap::default();
    let mut elts: Vec<(Div, [i64; 4])> = vec![(j.zero(), [0; 4])];
    map.insert(j.key(&j.zero()), [0; 4]);
    let mut rels = vec![];
    for t in 0..4 {
        let base = elts.clone();
        let mut cur = g[t]; let mut k = 1i64;
        loop {
            if let Some(c) = map.get(&j.key(&cur)) {
                let mut r = [0i64; 4]; for s in 0..4 { r[s] = -c[s]; } r[t] += k; rels.push(r); break;
            }
            for (e, c) in &base {
                let nd = j.add(e, &cur); let mut cc = *c; cc[t] += k;
                map.insert(j.key(&nd), cc); elts.push((nd, cc));
            }
            if elts.len() > cap { return None; }
            cur = j.add(&cur, &g[t]); k += 1;
        }
    }
    Some((map, rels))
}

fn factor_small(mut m: u64, lps: &[u64]) -> Vec<(usize, u32)> {
    let mut out = vec![];
    for (i, &l) in lps.iter().enumerate() { let mut e = 0; while m % l == 0 { m /= l; e += 1; } if e > 0 { out.push((i, e)); } }
    out
}

fn base_divs(j: &Jac) -> [Div; 4] { let xs: [i64; 4] = [-10, -5, 0, 5]; let p = j.f.p as i64; [0, 1, 2, 3].map(|k| j.point(xs[k].rem_euclid(p) as u64, 125)) }

struct Pre { q: u64, m: u64, comps: Vec<(usize, u32, Vec<M4>, FxHashMap<u128, [i64; 4]>)>, total: f64 }

fn prep(q: u64, m: u64, lps: &[u64], ex: &[u32], cap: usize) -> Result<Pre, String> {
    let j = Jac::new(q);
    let db = base_divs(&j);
    for d in &db { if !j.is_zero(&j.mul(d, m)) { return Err(format!("q={} m*D != 0", q)); } }
    let mut comps = vec![]; let mut total = 1f64;
    for (li, e) in factor_small(m, lps) {
        let l = lps[li]; let le = l.pow(e); let cof = m / le;
        let d: [Div; 4] = [0, 1, 2, 3].map(|k| j.mul(&db[k], cof));
        if d.iter().all(|x| j.is_zero(x)) { continue; }
        let (map, rels) = match enumerate(&j, &d, cap) { Some(x) => x, None => continue };
        let mut hn = vec![];
        for b in 0..=ex[li] {
            let mut g = rels.clone(); for i in 0..4 { let mut r = [0i64; 4]; r[i] = lpow(l, b); g.push(r); }
            hn.push(hnf(&g));
        }
        total *= size(&hn[ex[li] as usize]) as f64;
        comps.push((li, e, hn, map));
    }
    Ok(Pre { q, m, comps, total })
}

fn control() -> bool { std::env::var("CONTROL").is_ok() }
fn points(pre: Pre, lps: &[u64]) -> QT {
    let q = pre.q; let j = Jac::new(q); let f = j.f;
    let mut sq = vec![u64::MAX; q as usize];
    for y in 0..q { sq[(y * y % q) as usize] = y; }
    let mb: u64 = pre.comps.iter().map(|c| lps[c.0].pow(c.1)).product();
    let cof_all = pre.m / mb;
    let i125 = f.inv(125);
    // self-check: class of phi_q(a) computed through the point path equals the class of a
    let db = base_divs(&j);
    let mut seed = q.wrapping_mul(0x9E3779B97F4A7C15) | 1;
    for _ in 0..3 {
        let mut a = [0i64; 4]; let mut dq = j.zero();
        for k in 0..4 { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; a[k] = (seed % 1000003) as i64; dq = j.add(&dq, &j.mul(&db[k], a[k] as u64)); }
        let yp = j.mul(&dq, cof_all);
        for (li, e, hn, map) in &pre.comps {
            let le = lps[*li].pow(*e);
            let z = j.mul(&yp, mb / le);
            let c = map.get(&j.key(&z)).expect("phi(a) not in G");
            let h = &hn[hn.len() - 1];
            assert_eq!(code(h, c), code(h, &a), "class map self-check failed q={}", q);
        }
    }
    let mut set: FxHashSet<Vec<u32>> = FxHashSet::default();
    let (mut npts, mut ndrop) = (0, 0);
    for x in 0..q {
        let fx = { let mut s = 0u64; for i in (0..6).rev() { s = f.add(f.mul(s, x), j.fx.c[i]); } s };
        let y = sq[fx as usize]; if y == u64::MAX { continue; }
        let ys: Vec<u64> = if y == 0 { vec![0] } else { vec![y, q - y] };
        for yy in ys {
            let t = f.add(f.mul(4, f.mul(yy, i125)), 5 % q);
            if !control() && sq[t as usize] == u64::MAX { continue; }
            npts += 1;
            let p = j.point(x, yy);
            let yp = j.mul(&p, cof_all);
            let mut tup = Vec::with_capacity(pre.comps.len()); let mut ok = true;
            for (li, e, hn, map) in &pre.comps {
                let z = j.mul(&yp, mb / lps[*li].pow(*e));
                match map.get(&j.key(&z)) { Some(c) => tup.push(code(&hn[hn.len() - 1], c) as u32), None => { ok = false; break; } }
            }
            if ok { set.insert(tup); } else { ndrop += 1; }
        }
    }
    let comps: Vec<Comp> = pre.comps.into_iter().map(|(li, _, hn, _)| Comp { li, l: lps[li], hn }).collect();
    let mut tuples = vec![]; for t in set { tuples.extend(t); }
    QT { q, comps, tuples, npts, ndrop }
}

// ---------------------------------------------------------------- sieve state and lifting
type Res = Vec<[i64; 4]>; // per prime l, a vector mod l^cur

fn modinv(a: i64, l: i64) -> i64 { let mut r = 1i64; let mut b = a.rem_euclid(l); let mut e = l - 2; while e > 0 { if e & 1 == 1 { r = r * b % l; } b = b * b % l; e >>= 1; } r }

struct Test<'a> { qt: &'a QT, ci: usize, keys: FxHashMap<u64, Vec<u32>> /* partial -> allowed codes of comp ci at level b */ }

fn full_codes(qt: &QT, cur: &[u32], ti: usize) -> Vec<u64> {
    // codes of tuple ti at current levels, per comp
    let nc = qt.comps.len();
    (0..nc).map(|c| { let comp = &qt.comps[c]; let he = &comp.hn[comp.hn.len() - 1];
        let v = decode(he, qt.tuples[ti * nc + c] as u64); code(&comp.hn[cur[comp.li] as usize], &v) }).collect()
}
fn partial_key(qt: &QT, cur: &[u32], codes: &[u64], skip: usize) -> u64 {
    let mut k = 0u64; let mut r = 1u64;
    for (c, comp) in qt.comps.iter().enumerate() { if c == skip { continue; } k += codes[c] * r; r *= size(&comp.hn[cur[comp.li] as usize]); }
    k
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.get(1).map(|s| s.as_str()) == Some("val") {
        for a in &args[2..] { let q: u64 = a.parse().unwrap(); let j = Jac::new(q); let db = base_divs(&j);
            let c: [i64; 4] = [3, 5, -7, 11]; let mut s = j.zero();
            for k in 0..4 { let d = if c[k] < 0 { j.neg(&db[k]) } else { db[k] }; s = j.add(&s, &j.mul(&d, c[k].unsigned_abs())); }
            let t = j.add(&db[0], &db[1]); let t = j.add(&t, &t);
            assert!(j.valid(&s) && j.valid(&t));
            let fmt = |d: &Div| format!("{} {} {} {} {}", d.u.d, d.u.c[0], d.u.c[1], d.v.c[0], d.v.c[1]);
            println!("{} | {} | {}", q, fmt(&s), fmt(&t)); }
        return;
    }
    let lps: Vec<u64> = (2..200u64).filter(|&n| (2..n).all(|d| n % d != 0)).collect();
    let target: Vec<(u64, u32)> = vec![(2,8),(3,5),(5,3),(7,3),(11,2),(13,2),(17,2),(19,2),(23,2),(29,1),(31,2),(37,2)];
    let ex: Vec<u32> = lps.iter().map(|&l| target.iter().find(|t| t.0 == l).map_or(1, |t| t.1)).collect();
    let ratio: f64 = args.get(1).map_or(5.0, |s| s.parse().unwrap());
    let mut log = std::fs::File::create(args.get(2).map_or("stage_a.log", |s| s.as_str())).unwrap();
    let t0 = std::time::Instant::now();
    macro_rules! say { ($($a:tt)*) => {{ let s = format!($($a)*); println!("{}", s); writeln!(log, "{}", s).unwrap(); log.flush().unwrap(); }} }
    // group orders m = #J(F_q) from Magma (#Jacobian); checked here against an own point count
    // (Weil bounds on s2 given s1) and against m*R = 0 for random divisors R (and m*D_k = 0 in prep).
    let mut qm: Vec<(u64, u64)> = vec![];
    for line in std::fs::read_to_string(args.get(3).map_or("group_orders_magma.txt", |s| s.as_str())).unwrap().lines() {
        let w: Vec<u64> = line.split_whitespace().map(|s| s.parse().unwrap()).collect();
        if control() && w[0] <= 3 { continue; }
        qm.push((w[0], w[1]));
    }
    say!("# {} primes with #J; B exps {:?}; ratio {}", qm.len(), ex, ratio);
    let bad: usize = qm.par_iter().filter(|&&(q, m)| {
        let f = Fp { p: q }; let j = Jac::new(q);
        let mut sqr = vec![u64::MAX; q as usize]; for y in 0..q { sqr[(y * y % q) as usize] = y; }
        let mut n: i64 = 1; let mut pts = vec![];
        for x in 0..q { let mut s = 0u64; for i in (0..6).rev() { s = f.add(f.mul(s, x), j.fx.c[i]); }
            if s == 0 { n += 1 } else if sqr[s as usize] != u64::MAX { n += 2; if pts.len() < 8 { pts.push((x, sqr[s as usize])); } } }
        let (qi, mi) = (q as i64, m as i64);
        let s1 = qi + 1 - n; let s2 = mi - 1 + s1 + qi * s1 - qi * qi;
        let sq = (q as f64).sqrt();
        let weil = (s1.abs() as f64) <= 4.0 * sq && (s2 as f64) <= (s1 * s1) as f64 / 4.0 + 2.0 * qi as f64 && (s2 as f64) >= 2.0 * sq * s1.abs() as f64 - 2.0 * qi as f64;
        let mut killed = true;
        for w in pts.windows(2) { let r = j.add(&j.point(w[0].0, w[0].1), &j.point(w[1].0, w[1].1)); if !j.is_zero(&j.mul(&r, m)) { killed = false; } }
        !(weil && killed)
    }).count();
    say!("# order checks (point count + Weil bounds + m*R = 0) failures: {}", bad);
    assert_eq!(bad, 0);
    let cap = 1usize << 21;
    let mut qts: Vec<QT> = qm.par_iter().filter_map(|&(q, m)| {
        let p = prep(q, m, &lps, &ex, cap).unwrap();
        if p.comps.is_empty() || p.total < ratio * p.q as f64 { None } else { Some(points(p, &lps)) } }).collect();
    qts.sort_by_key(|t| t.q);
    say!("# useful primes: {} (t={:.1}s)", qts.len(), t0.elapsed().as_secs_f64());
    let ntup: usize = qts.iter().map(|t| t.tuples.len() / t.comps.len().max(1)).sum();
    say!("# tables built: {} classes, t={:.1}s", ntup, t0.elapsed().as_secs_f64());
    // known residues W
    let mut w: Vec<[i64; 4]> = vec![[1,0,0,0],[-1,0,0,0],[0,1,0,0],[0,-1,0,0],[0,0,1,0],[0,0,-1,0],[0,0,0,1],[0,0,0,-1],[1,1,1,1],[-1,-1,-1,-1],[1,0,2,2],[-1,1,1,-1]];
    if control() { w.extend_from_slice(&[[-1,0,-2,-2],[1,-1,-1,1],[2,2,4,2],[-2,-2,-4,-2],[0,2,1,2],[0,-2,-1,-2]]); say!("# CONTROL: no square condition, q >= 7, 16 start cosets, {} rational points of C must survive", w.len()); }
    // W residues accepted by every prime at level E (sanity)
    for qt in &qts { let nc = qt.comps.len(); let set: FxHashSet<Vec<u32>> = (0..qt.tuples.len() / nc).map(|i| qt.tuples[i*nc..(i+1)*nc].to_vec()).collect();
        for wv in &w { let t: Vec<u32> = qt.comps.iter().map(|c| code(&c.hn[c.hn.len()-1], wv) as u32).collect(); assert!(set.contains(&t), "W rejected at q={}", qt.q); } }
    say!("# all W accepted at every prime");
    // lift order
    let order: Vec<(u64, u32)> = std::fs::read_to_string("lift_order.txt").unwrap().lines().take(67)
        .map(|l| { let w: Vec<u64> = l.split_whitespace().map(|s| s.parse().unwrap()).collect(); (w[0], w[1] as u32) }).collect();
    let nl = lps.len();
    let mut cur = vec![0u32; nl]; cur[0] = 1;
    let starts: Vec<[i64; 4]> = if control() || std::env::var("START16").is_ok() { (0..16).map(|i| [i & 1, (i >> 1) & 1, (i >> 2) & 1, (i >> 3) & 1]).collect() } else { vec![[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,1,1,1]] };
    let mut s: Vec<Res> = starts.iter().map(|v| { let mut r = vec![[0i64; 4]; nl]; r[0] = *v; r }).collect();
    for (step, &(l, b)) in order.iter().enumerate() {
        let tl = std::time::Instant::now();
        let li = lps.iter().position(|&x| x == l).unwrap();
        assert_eq!(cur[li] + 1, b);
        let mut newcur = cur.clone(); newcur[li] = b;
        // tests: primes whose l-component changes between levels b-1 and b
        let tests: Vec<Test> = qts.par_iter().filter_map(|qt| {
            let ci = qt.comps.iter().position(|c| c.li == li)?;
            if size(&qt.comps[ci].hn[b as usize]) == size(&qt.comps[ci].hn[b as usize - 1]) { return None; }
            let nc = qt.comps.len();
            let mut keys: FxHashMap<u64, Vec<u32>> = FxHashMap::default();
            for ti in 0..qt.tuples.len() / nc {
                let cs = full_codes(qt, &newcur, ti);
                keys.entry(partial_key(qt, &newcur, &cs, ci)).or_default().push(cs[ci] as u32);
            }
            for v in keys.values_mut() { v.sort_unstable(); v.dedup(); }
            Some(Test { qt, ci, keys })
        }).collect();
        let pl = lpow(l, b - 1); let plb = lpow(l, b); let ll = l as i64;
        let newres: Vec<Res> = s.par_iter().flat_map_iter(|a| {
            // per test: allowed set of codes of the lifted comp, given the other components of a
            let mut per: Vec<(&Test, FxHashSet<u32>, &M4)> = vec![];
            for t in &tests {
                let qt = t.qt;
                let cs: Vec<u64> = qt.comps.iter().map(|c| code(&c.hn[newcur[c.li] as usize], &a[c.li])).collect();
                let pk = partial_key(qt, &newcur, &cs, t.ci);
                let al: FxHashSet<u32> = t.keys.get(&pk).map_or(FxHashSet::default(), |v| v.iter().copied().collect());
                per.push((t, al, &qt.comps[t.ci].hn[b as usize]));
            }
            let mut found: Vec<Res> = vec![];
            if per.iter().any(|p| p.1.is_empty()) { return found.into_iter(); }
            per.sort_by(|x, y| ((x.1.len() as f64) / size(x.2) as f64).partial_cmp(&((y.1.len() as f64) / size(y.2) as f64)).unwrap());
            let check = |v: &[i64; 4]| per.iter().all(|(_, al, h)| al.contains(&(code(h, v) as u32)));
            if b == 1 && ll >= 41 {
                // linear method: class at level 1 is given by linear forms mod l (rows of HNF with diag l are l*e_i)
                // collect independent forms from the most selective tests
                let mut sys: Vec<([i64; 4], usize, usize)> = vec![]; // (form, test index, digit position)
                let mut ech: Vec<([i64; 4], usize)> = vec![]; // echelon (row, pivot col)
                let mut chosen: Vec<usize> = vec![];
                for (pi, (_, _, h)) in per.iter().enumerate() {
                    if ech.len() == 4 { break; }
                    let pos: Vec<usize> = (0..4).filter(|&i| h[i][i] == ll).collect();
                    // form for digit at position p: coefficient of e_k = reduced coordinate p of e_k
                    let forms: Vec<[i64; 4]> = pos.iter().map(|&p| { let mut fm = [0i64; 4]; for k in 0..4 { let mut e = [0i64; 4]; e[k] = 1; reduce(h, &mut e); fm[k] = e[p].rem_euclid(ll); } fm }).collect();
                    // independence test
                    let mut tmp = ech.clone(); let mut okind = true;
                    for fm in &forms { let mut r = *fm;
                        for (er, pc) in &tmp { if r[*pc] != 0 { let c = r[*pc]; for k in 0..4 { r[k] = (r[k] - c * er[k]).rem_euclid(ll); } } }
                        match (0..4).find(|&k| r[k] != 0) { None => { okind = false; break; }
                            Some(pc) => { let iv = modinv(r[pc], ll); for k in 0..4 { r[k] = r[k] * iv % ll; }
                                for (er, _) in tmp.iter_mut() { if er[pc] != 0 { let c = er[pc]; for k in 0..4 { er[k] = (er[k] - c * r[k]).rem_euclid(ll); } } }
                                tmp.push((r, pc)); } } }
                    if !okind { continue; }
                    ech = tmp; chosen.push(pi);
                    for (fi, fm) in forms.iter().enumerate() { sys.push((*fm, pi, pos[fi])); }
                }
                let rk = sys.len();
                let free: Vec<usize> = (0..4).filter(|k| !ech.iter().any(|(_, pc)| pc == k)).collect();
                // enumerate allowed digit combinations of the chosen tests x free coordinates; solve
                let lists: Vec<Vec<Vec<i64>>> = chosen.iter().map(|&pi| { let (_, al, h) = &per[pi];
                    al.iter().map(|&c| { let v = decode(h, c as u64); (0..4).filter(|&i| h[i][i] == ll).map(|i| v[i]).collect() }).collect() }).collect();
                // matrix of the system: rows = sys forms; solve A v = rhs mod l via Gauss on augmented matrix each time (small)
                let nfree = free.len(); let nfa = (ll as u64).pow(nfree as u32);
                let mut idx = vec![0usize; lists.len()];
                loop {
                    let mut rhs: Vec<i64> = vec![]; for (ci, lst) in lists.iter().enumerate() { rhs.extend_from_slice(&lst[idx[ci]]); }
                    for fa in 0..nfa {
                        let mut fv = [0i64; 4]; let mut z = fa; for &k in &free { fv[k] = (z % ll as u64) as i64; z /= ll as u64; }
                        // augmented rows: form . v = rhs, with free coords substituted
                        let mut m: Vec<[i64; 5]> = (0..rk).map(|r| { let fm = sys[r].0; let mut row = [0i64; 5];
                            let mut sfree = 0i64; for &k in &free { sfree += fm[k] * fv[k]; }
                            for k in 0..4 { row[k] = if free.contains(&k) { 0 } else { fm[k] }; } row[4] = (rhs[r] - sfree).rem_euclid(ll); row }).collect();
                        let mut v = fv; let mut piv_of = vec![usize::MAX; rk]; let mut rr = 0;
                        for col in 0..4 { if free.contains(&col) { continue; }
                            let pr = (rr..rk).find(|&r| m[r][col] != 0).expect("singular");
                            m.swap(rr, pr); let iv = modinv(m[rr][col], ll); for k in 0..5 { m[rr][k] = m[rr][k] * iv % ll; }
                            for r in 0..rk { if r != rr && m[r][col] != 0 { let c = m[r][col]; for k in 0..5 { m[r][k] = (m[r][k] - c * m[rr][k]).rem_euclid(ll); } } }
                            piv_of[rr] = col; rr += 1; }
                        for r in 0..rk { v[piv_of[r]] = m[r][4]; }
                        if check(&v) { let mut na = a.clone(); na[li] = v; found.push(na); }
                    }
                    // next combination
                    let mut c = 0; loop { if c == lists.len() { return found.into_iter(); } idx[c] += 1; if idx[c] < lists[c].len() { break; } idx[c] = 0; c += 1; }
                    if lists.is_empty() { return found.into_iter(); }
                }
            } else {
                for t in 0..(ll * ll * ll * ll) {
                    let tv = [t % ll, (t / ll) % ll, (t / (ll * ll)) % ll, t / (ll * ll * ll)];
                    let mut v = [0i64; 4]; for k in 0..4 { v[k] = (a[li][k] + pl * tv[k]).rem_euclid(plb); }
                    if check(&v) { let mut na = a.clone(); na[li] = v; found.push(na); }
                }
                found.into_iter()
            }
        }).collect();
        cur = newcur; s = newres;
        // compare with W mod B
        let red = |r: &Res| -> Vec<[i64; 4]> { (0..nl).map(|i| { let m = lpow(lps[i], cur[i]); [0, 1, 2, 3].map(|k| r[i][k].rem_euclid(m)) }).collect() };
        let wset: FxHashSet<Vec<[i64; 4]>> = w.iter().map(|wv| red(&vec![*wv; nl])).collect();
        let sset: FxHashSet<Vec<[i64; 4]>> = s.iter().map(|r| red(r)).collect();
        let logb: f64 = (0..nl).map(|i| cur[i] as f64 * (lps[i] as f64).log10()).sum();
        say!("lift {:2} l={} to {}: tests={} #S={} (distinct {}) #Wmod={} allW={} S==W:{} log10B={:.2} dt={:.1}s",
            step + 1, l, b, tests.len(), s.len(), sset.len(), wset.len(), wset.is_subset(&sset), sset == wset, logb, tl.elapsed().as_secs_f64());
        assert!(wset.is_subset(&sset), "known residue lost");
    }
    let bnum: Vec<String> = (0..nl).filter(|&i| cur[i] > 0).map(|i| format!("{}^{}", lps[i], cur[i])).collect();
    say!("# final B = {}  total t={:.1}s", bnum.join("*"), t0.elapsed().as_secs_f64());
}
