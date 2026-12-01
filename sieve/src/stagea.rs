//! Stage A: Mordell–Weil sieve on residues a mod B (BMSST §10), using for each prime q the
//! ℓ-primary parts G_ℓ = ⟨(m/ℓ^e)·D̃_k⟩ of G = φ_q(Z⁴) for ℓ | B.

use crate::common::{cfg, prime_data, primes_between, t_ok_table};
use crate::count::{for_each_fx, FC};
use crate::ff::SqTable;
use crate::group::{enumerate, hnf_mod, reduce_hnf};
use crate::jac::{Div, Jac};
use rayon::prelude::*;
use rustc_hash::FxHashSet;
use std::io::Write;
use std::time::Instant;

type Mat = Vec<Vec<i128>>;

/// One ℓ-component of a prime q.
pub struct Comp {
    pub li: usize, // index of ℓ in the list of primes dividing B
    pub l: u64,
    pub bmax: u32,
    /// hnf[b] = HNF of Λ_ℓ + ℓ^b Z⁴ for b = 0..=bmax (Λ_ℓ = relations of the d_k)
    pub hnf: Vec<Mat>,
    pub size: Vec<u64>, // size[b] = [Z⁴ : Λ_ℓ + ℓ^b Z⁴]
}

pub struct QData {
    pub q: u64,
    pub comps: Vec<Comp>,
    /// distinct allowed classes at the max level, as mixed-radix codes over the comps
    pub codes: Vec<u64>,
    pub npts_raw: usize,
}

fn lpow(l: u64, b: u32) -> i128 {
    (l as i128).pow(b)
}

fn ident() -> Mat {
    (0..4).map(|i| (0..4).map(|j| if i == j { 1 } else { 0 }).collect()).collect()
}

fn diag_prod(h: &Mat) -> u64 {
    (0..4).map(|i| h[i][i] as u64).product()
}

fn comp_code(h: &Mat, v: &mut [i128; 4]) -> u64 {
    reduce_hnf(h, v);
    let mut code: u64 = 0;
    let mut mul: u64 = 1;
    for i in 0..4 {
        code += v[i] as u64 * mul;
        mul *= h[i][i] as u64;
    }
    code
}

fn decode(h: &Mat, mut code: u64) -> [i128; 4] {
    let mut v = [0i128; 4];
    for i in 0..4 {
        let r = h[i][i] as u64;
        v[i] = (code % r) as i128;
        code /= r;
    }
    v
}

/// Precompute the Stage-A data of q, or None if the prime is useless for this B.
pub fn qdata(q: u64, lprimes: &[u64], bmax: &[u32], cap: usize, min_ratio: f64) -> Option<QData> {
    let pd = prime_data(q, 11).ok()?;
    let jac = Jac::new(q, &FC);
    let fp = jac.fp;
    let m = pd.m;
    let mut comps: Vec<Comp> = vec![];
    let mut tables = vec![];
    let mut mb: u64 = 1;
    let mut les = vec![];
    for (li, &l) in lprimes.iter().enumerate() {
        let e = match pd.fac.iter().find(|f| f.0 == l) {
            Some(f) => f.1,
            None => continue,
        };
        let le = l.pow(e);
        let cof = m / le;
        let d: Vec<Div> = pd.db.iter().map(|x| jac.mul_u64(x, cof)).collect();
        if d.iter().all(|x| x.is_zero()) {
            continue;
        }
        let sub = match enumerate(&jac, &d, cap) {
            Some(s) => s,
            None => continue,
        };
        let rel: Mat = sub.rel.iter().map(|r| r.iter().map(|&x| x as i128).collect()).collect();
        let mut hnf = vec![ident()];
        let mut size = vec![1u64];
        for b in 1..=bmax[li] {
            let h = hnf_mod(&rel, 4, lpow(l, b));
            size.push(diag_prod(&h));
            hnf.push(h);
        }
        comps.push(Comp { li, l, bmax: bmax[li], hnf, size });
        tables.push(sub);
        mb *= le;
        les.push(le);
    }
    if comps.is_empty() {
        return None;
    }
    let total: f64 = comps.iter().map(|c| c.size[c.bmax as usize] as f64).product();
    if total < min_ratio * q as f64 {
        return None;
    }
    let sq = SqTable::new(&fp);
    let inv125 = fp.inv(125 % q);
    let five = 5 % q;
    let cof_all = m / mb;
    let mut radix = vec![];
    let mut mul = 1u64;
    for c in &comps {
        radix.push(mul);
        mul *= c.size[c.bmax as usize];
    }
    // self-check of the class map: for random a ∈ Z⁴, the class of φ_q(a) obtained through the
    // same path as the points (cofactor, table lookup, HNF) must equal the class of a itself
    {
        let mut rng = crate::count::Rng(q ^ 0xA5A5);
        for _ in 0..4 {
            let a: [i64; 4] = [0, 1, 2, 3].map(|_| (rng.below(1 << 30)) as i64);
            let dq = crate::common::combo(&jac, &pd.db, &a);
            let yp = jac.mul_u64(&dq, cof_all);
            for (ci, c) in comps.iter().enumerate() {
                let z = jac.mul_u64(&yp, mb / les[ci]);
                let n = tables[ci].lookup(q, &z).expect("φ_q(a) not in G: bug");
                let dg = tables[ci].digits(n as u64);
                let h = &c.hnf[c.bmax as usize];
                let mut v1 = [dg[0] as i128, dg[1] as i128, dg[2] as i128, dg[3] as i128];
                let mut v2 = [a[0] as i128, a[1] as i128, a[2] as i128, a[3] as i128];
                assert_eq!(comp_code(h, &mut v1), comp_code(h, &mut v2), "class map check failed at q={}", q);
            }
        }
    }
    let mut codes: Vec<u64> = vec![];
    let mut raw = 0usize;
    for_each_fx(&jac, |x, v| {
        if !sq.is_sq(v) {
            return;
        }
        let y = fp.sqrt(v).unwrap();
        let ys: &[u64] = if y == 0 { &[0] } else { &[y, q - y] };
        for &yy in ys {
            let t = fp.add(fp.mul(4, fp.mul(yy, inv125)), five);
            if !t_ok_table(&fp, &sq, t) {
                continue;
            }
            raw += 1;
            let yp = jac.mul_u64(&jac.point(x, yy), cof_all);
            let mut code = 0u64;
            let mut ok = true;
            for (ci, c) in comps.iter().enumerate() {
                let z = jac.mul_u64(&yp, mb / les[ci]);
                let n = match tables[ci].lookup(q, &z) {
                    Some(n) => n,
                    None => {
                        ok = false; // P ∉ G = φ_q(Z⁴): cannot be the image of a point
                        break;
                    }
                };
                let dg = tables[ci].digits(n as u64);
                let mut vv = [dg[0] as i128, dg[1] as i128, dg[2] as i128, dg[3] as i128];
                code += comp_code(&c.hnf[c.bmax as usize], &mut vv) * radix[ci];
            }
            if ok {
                codes.push(code);
            }
        }
    });
    codes.sort_unstable();
    codes.dedup();
    Some(QData { q, comps, codes, npts_raw: raw })
}

/// Residues: per prime ℓ | B, a vector mod ℓ^{cur_ℓ}; flattened 4 u32 per ℓ.
pub struct State {
    pub lprimes: Vec<u64>,
    pub cur: Vec<u32>,
    pub res: Vec<Vec<u32>>,
}

struct Test {
    qi: usize,
    ci: usize, // index of the lifted comp
    hnfs: Vec<Mat>,
    radix: Vec<u64>,
    allowed: FxHashSet<u64>,
    sel: f64,
}

fn level_codes(qd: &QData, cur: &[u32]) -> (Vec<Mat>, Vec<u64>, u64, FxHashSet<u64>) {
    let hnfs: Vec<Mat> = qd.comps.iter().map(|c| c.hnf[cur[c.li] as usize].clone()).collect();
    let mut radix = vec![];
    let mut mul: u64 = 1;
    for h in &hnfs {
        radix.push(mul);
        mul *= diag_prod(h);
    }
    let maxh: Vec<&Mat> = qd.comps.iter().map(|c| &c.hnf[c.bmax as usize]).collect();
    let mut allowed = FxHashSet::default();
    for &code0 in &qd.codes {
        let mut code0 = code0;
        let mut code = 0u64;
        for (ci, h) in hnfs.iter().enumerate() {
            let r = diag_prod(maxh[ci]);
            let mut v = decode(maxh[ci], code0 % r);
            code0 /= r;
            code += comp_code(h, &mut v) * radix[ci];
        }
        allowed.insert(code);
    }
    (hnfs, radix, mul, allowed)
}

fn res_code(t: &Test, qd: &QData, a: &[u32]) -> u64 {
    let mut code = 0;
    for (ci, c) in qd.comps.iter().enumerate() {
        if ci == t.ci {
            continue;
        }
        let o = 4 * c.li;
        let mut v = [a[o] as i128, a[o + 1] as i128, a[o + 2] as i128, a[o + 3] as i128];
        code += comp_code(&t.hnfs[ci], &mut v) * t.radix[ci];
    }
    code
}

/// Estimated log10 of the selectivity gained by q when ℓ (index li) goes to exponent b.
fn est_gain(qd: &QData, cur: &[u32], li: usize, b: u32) -> f64 {
    let c = match qd.comps.iter().find(|c| c.li == li) {
        Some(c) => c,
        None => return 0.0,
    };
    if b > c.bmax || c.size[b as usize] == c.size[b as usize - 1] {
        return 0.0;
    }
    let n = qd.codes.len() as f64;
    let s0: f64 = qd.comps.iter().map(|c| c.size[(cur[c.li].min(c.bmax)) as usize] as f64).product();
    let s1 = s0 / c.size[b as usize - 1] as f64 * c.size[b as usize] as f64;
    let info = |s: f64| {
        let a = s * (1.0 - (-n / s).exp());
        (s / a).log10()
    };
    info(s1) - info(s0)
}

fn lift(st: &State, qds: &[QData], li: usize, log: &mut std::fs::File) -> Vec<Vec<u32>> {
    let l = st.lprimes[li];
    let b = st.cur[li] + 1;
    let mut newcur = st.cur.clone();
    newcur[li] = b;
    let mut tests: Vec<Test> = qds
        .par_iter()
        .enumerate()
        .filter_map(|(qi, qd)| {
            let ci = qd.comps.iter().position(|c| c.li == li)?;
            let c = &qd.comps[ci];
            if b > c.bmax || c.size[b as usize] == c.size[b as usize - 1] {
                return None;
            }
            let (hnfs, radix, total, allowed) = level_codes(qd, &newcur);
            let sel = allowed.len() as f64 / total as f64;
            if sel >= 0.999 {
                return None;
            }
            Some(Test { qi, ci, hnfs, radix, allowed, sel })
        })
        .collect();
    tests.sort_by(|a, b| a.sel.partial_cmp(&b.sel).unwrap());
    let logsel: f64 = tests.iter().map(|t| -t.sel.log10()).sum();
    writeln!(log, "  lift l={} to {}: {} tests, sum log10(1/sel)={:.2}, 4log10(l)={:.2}", l, b, tests.len(), logsel, 4.0 * (l as f64).log10()).unwrap();
    log.flush().unwrap();
    let step = lpow(l, b - 1) as u64;
    let lb = lpow(l, b) as u64;
    st.res
        .par_iter()
        .flat_map_iter(|a| {
            let parts: Vec<u64> = tests.iter().map(|t| res_code(t, &qds[t.qi], a)).collect();
            let o = 4 * li;
            let base = [a[o] as u64, a[o + 1] as u64, a[o + 2] as u64, a[o + 3] as u64];
            let mut found = vec![];
            for t0 in 0..l {
                let v0 = ((base[0] + step * t0) % lb) as i128;
                for t1 in 0..l {
                    let v1 = ((base[1] + step * t1) % lb) as i128;
                    for t2 in 0..l {
                        let v2 = ((base[2] + step * t2) % lb) as i128;
                        for t3 in 0..l {
                            let v = [v0, v1, v2, ((base[3] + step * t3) % lb) as i128];
                            let mut ok = true;
                            for (ti, t) in tests.iter().enumerate() {
                                let mut vv = v;
                                let code = parts[ti] + comp_code(&t.hnfs[t.ci], &mut vv) * t.radix[t.ci];
                                if !t.allowed.contains(&code) {
                                    ok = false;
                                    break;
                                }
                            }
                            if ok {
                                let mut na = a.clone();
                                for k in 0..4 {
                                    na[o + k] = v[k] as u32;
                                }
                                found.push(na);
                            }
                        }
                    }
                }
            }
            found.into_iter()
        })
        .collect()
}

pub fn w_residue(st: &State, w: &[i64; 4]) -> Vec<u32> {
    let mut a = vec![0u32; 4 * st.lprimes.len()];
    for (li, &l) in st.lprimes.iter().enumerate() {
        let m = lpow(l, st.cur[li]) as i64;
        for k in 0..4 {
            a[4 * li + k] = w[k].rem_euclid(m) as u32;
        }
    }
    a
}

pub struct AParams {
    pub qmax: u64,
    pub lprimes: Vec<u64>,
    pub bmax: Vec<u32>,
    pub cap: usize,
    pub min_ratio: f64,
    pub maxwork: f64,
    pub maxgrowth: f64,
    pub ratio: bool,
    pub order: Option<Vec<u64>>,
    pub log: String,
    pub out: String,
}

pub fn write_state(st: &State, path: &str) {
    let mut s = format!(
        "{}\n{}\n",
        st.lprimes.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" "),
        st.cur.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")
    );
    for a in &st.res {
        s += &a.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ");
        s += "\n";
    }
    std::fs::write(path, s).unwrap();
}

pub fn run(p: &AParams) -> State {
    let mut log = std::fs::OpenOptions::new().create(true).append(true).open(&p.log).unwrap();
    let t0 = Instant::now();
    let primes = primes_between(cfg().qmin_a, p.qmax);
    writeln!(log, "# control={} sqd={} #W={} #probes={} start16={}", cfg().name, cfg().sqd, cfg().w.len(), cfg().probes.len(), cfg().start16).unwrap();
    writeln!(log, "# stage A: {} primes q <= {}, B primes {:?} exps {:?}", primes.len(), p.qmax, p.lprimes, p.bmax).unwrap();
    log.flush().unwrap();
    let qds: Vec<QData> = primes.par_iter().filter_map(|&q| qdata(q, &p.lprimes, &p.bmax, p.cap, p.min_ratio)).collect();
    let tot: usize = qds.iter().map(|d| d.codes.len()).sum();
    writeln!(log, "# qdata: {} useful primes, {} classes stored, t={:.1}s", qds.len(), tot, t0.elapsed().as_secs_f64()).unwrap();
    log.flush().unwrap();
    let nl = p.lprimes.len();
    let i2 = p.lprimes.iter().position(|&l| l == 2).expect("2 | B");
    let mut st = State { lprimes: p.lprimes.clone(), cur: vec![0; nl], res: vec![] };
    st.cur[i2] = 1;
    // local information (paper, Section 4): a mod 2 ∈ {e1, e2, e3, e4, (1,1,1,1)}
    let starts: Vec<[u32; 4]> = if cfg().start16 {
        (0..16u32).map(|i| [i & 1, (i >> 1) & 1, (i >> 2) & 1, (i >> 3) & 1]).collect()
    } else {
        vec![[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, 1, 1, 1]]
    };
    for c in starts {
        let mut a = vec![0u32; 4 * nl];
        a[4 * i2..4 * i2 + 4].copy_from_slice(&c);
        st.res.push(a);
    }
    let mut step = 0usize;
    loop {
        // greedy: the lift with the smallest estimated growth, among affordable ones
        let mut best: Option<(f64, f64, usize)> = None;
        for li in 0..nl {
            let b = st.cur[li] + 1;
            if b > p.bmax[li] {
                continue;
            }
            let l = st.lprimes[li] as f64;
            let work = st.res.len() as f64 * l.powi(4);
            if work > p.maxwork {
                continue;
            }
            let gain: f64 = qds.iter().map(|qd| est_gain(qd, &st.cur, li, b)).sum();
            let growth = 4.0 * l.log10() - gain;
            // default: smallest estimated growth; --ratio: largest gain per digit of B
            let score = if p.ratio { -gain / l.log10() } else { growth };
            if best.map_or(true, |(s, _, _)| score < s) {
                best = Some((score, growth, li));
            }
        }
        let (growth, li) = if let Some(ord) = &p.order {
            // fixed lift order (used for the positive controls)
            if step >= ord.len() || st.res.len() > 2_000_000 {
                break;
            }
            let li = st.lprimes.iter().position(|&l| l == ord[step]).expect("order prime not in B");
            step += 1;
            (0.0, li)
        } else {
            match best {
                Some((_, g, li)) => (g, li),
                None => break,
            }
        };
        if growth > p.maxgrowth || st.res.len() > 2_000_000 {
            writeln!(log, "  stop: best est. growth {:.2}, #S={}", growth, st.res.len()).unwrap();
            break;
        }
        writeln!(log, "  choose l={} (est. log10 growth {:.2})", st.lprimes[li], growth).unwrap();
        let newres = lift(&st, &qds, li, &mut log);
        st.cur[li] += 1;
        st.res = newres;
        let wset: FxHashSet<Vec<u32>> = cfg().w.iter().map(|w| w_residue(&st, &w.v)).collect();
        let sset: FxHashSet<&Vec<u32>> = st.res.iter().collect();
        let allw = wset.iter().all(|w| sset.contains(w));
        let pset: FxHashSet<Vec<u32>> = cfg().probes.iter().map(|w| w_residue(&st, &w.v)).collect();
        let allp = pset.iter().all(|w| sset.contains(w));
        assert!(allp, "a probe point was sieved out: soundness bug");
        if !pset.is_empty() {
            writeln!(log, "  probes: {} distinct residues, all survive", pset.len()).unwrap();
        }
        let logb: f64 = st.lprimes.iter().zip(&st.cur).map(|(&l, &b)| b as f64 * (l as f64).log10()).sum();
        writeln!(log, "B: l={} log10B={:.2} #S={} #Wmod={} allW={} t={:.1}s exps={:?}", st.lprimes[li], logb, st.res.len(), wset.len(), allw, t0.elapsed().as_secs_f64(), st.cur).unwrap();
        log.flush().unwrap();
        assert!(allw, "a known point was sieved out: bug");
        if st.res.len() == wset.len() {
            // S = W mod B exactly: checkpoint
            write_state(&st, &p.out);
        }
    }
    write_state(&st, &format!("{}.last", p.out));
    st
}

/// Spot check data: random residues a mod B (B from a Stage-A state file) that some prime
/// q ≤ qlimit rejects at the final level. Prints "q l1:b1,l2:b2,... a1 a2 a3 a4" (0 ≤ a_k < B)
/// for an independent check in gp (verify_stage_a.gp).
pub fn spot(p: &AParams, state_file: &str, n: usize, qlo: u64, qlimit: u64) {
    use num_bigint::BigInt;
    let s = std::fs::read_to_string(state_file).unwrap();
    let mut lines = s.lines();
    let lp: Vec<u64> = lines.next().unwrap().split_whitespace().map(|t| t.parse().unwrap()).collect();
    let cur: Vec<u32> = lines.next().unwrap().split_whitespace().map(|t| t.parse().unwrap()).collect();
    assert_eq!(lp, p.lprimes);
    let primes = primes_between(3, qlimit);
    let qds: Vec<QData> = primes.par_iter().filter_map(|&q| qdata(q, &p.lprimes, &p.bmax, p.cap, p.min_ratio)).collect();
    let levels: Vec<(Vec<Mat>, Vec<u64>, u64, FxHashSet<u64>)> = qds.iter().map(|qd| level_codes(qd, &cur)).collect();
    let mut rng = crate::count::Rng(2026);
    let mut bmod = BigInt::from(1u32);
    for (l, e) in lp.iter().zip(&cur) {
        bmod *= BigInt::from(*l).pow(*e);
    }
    let mut found = 0;
    while found < n {
        let a: Vec<u32> = (0..lp.len() * 4)
            .map(|i| {
                let m = lpow(lp[i / 4], cur[i / 4]) as u64;
                (rng.below(m.max(1))) as u32
            })
            .collect();
        // first rejecting prime
        let mut rej = vec![];
        for (qi, qd) in qds.iter().enumerate() {
            if qd.q < qlo {
                continue;
            }
            let (hnfs, radix, _, allowed) = &levels[qi];
            let mut code = 0u64;
            for (ci, c) in qd.comps.iter().enumerate() {
                let o = 4 * c.li;
                let mut v = [a[o] as i128, a[o + 1] as i128, a[o + 2] as i128, a[o + 3] as i128];
                code += comp_code(&hnfs[ci], &mut v) * radix[ci];
            }
            if !allowed.contains(&code) {
                rej.push(qi);
            }
        }
        let rej = if rej.is_empty() { None } else { Some(rej[rng.below(rej.len() as u64) as usize]) };
        let qi = match rej {
            Some(x) => x,
            None => continue,
        };
        // CRT to integers mod B
        let mut ints = vec![BigInt::from(0u32); 4];
        for k in 0..4 {
            let mut x = BigInt::from(0u32);
            let mut mm = BigInt::from(1u32);
            for (li, &l) in lp.iter().enumerate() {
                if cur[li] == 0 {
                    continue;
                }
                let ml = BigInt::from(l).pow(cur[li]);
                // x ≡ x mod mm, x ≡ a mod ml
                let target = BigInt::from(a[4 * li + k]);
                use num_integer::Integer;
                let eg = mm.extended_gcd(&ml);
                let t = ((&target - &x) * eg.x).mod_floor(&ml);
                x = x + &mm * t;
                mm *= &ml;
            }
            ints[k] = x;
        }
        let qd = &qds[qi];
        let comps: Vec<String> = qd.comps.iter().map(|c| format!("{}:{}", c.l, cur[c.li])).filter(|s| !s.ends_with(":0")).collect();
        println!("{} {} {} {} {} {}", qd.q, comps.join(","), ints[0], ints[1], ints[2], ints[3]);
        found += 1;
    }
    let _ = bmod;
}

/// Positive/negative control: for every Stage-A prime q (max level of every component), test the
/// residue of every known rational point of C directly against q's allowed set. Prints, per
/// point, the number of primes that accept / reject it.
pub fn checkw(p: &AParams) {
    use crate::common::{C_ONLY, C_RAT, WPTS};
    let primes = primes_between(cfg().qmin_a, p.qmax);
    let qds: Vec<QData> = primes.par_iter().filter_map(|&q| qdata(q, &p.lprimes, &p.bmax, p.cap, p.min_ratio)).collect();
    let pts: Vec<crate::common::Pt> = WPTS.iter().chain(C_ONLY.iter()).chain(C_RAT.iter()).copied().collect();
    println!("# control={} sqd={} primes used={}", cfg().name, cfg().sqd, qds.len());
    for pt in &pts {
        let (mut acc, mut rej, mut skip, mut wrong) = (0usize, vec![], 0usize, 0usize);
        for qd in &qds {
            let q = qd.q as i64;
            if pt.xd % q == 0 || pt.yd % q == 0 {
                skip += 1;
                continue;
            }
            let maxh: Vec<&Mat> = qd.comps.iter().map(|c| &c.hnf[c.bmax as usize]).collect();
            let mut code = 0u64;
            let mut mul = 1u64;
            for (ci, h) in maxh.iter().enumerate() {
                let mut v = [pt.v[0] as i128, pt.v[1] as i128, pt.v[2] as i128, pt.v[3] as i128];
                code += comp_code(h, &mut v) * mul;
                mul *= diag_prod(maxh[ci]);
            }
            if qd.codes.binary_search(&code).is_ok() {
                acc += 1;
            } else {
                rej.push(qd.q);
                // a rejection is only legitimate if P̃ itself violates the square condition
                let fp = crate::ff::Fp::new(qd.q);
                let y = fp.mul(fp.from_i64(pt.yn), fp.inv(fp.from_i64(pt.yd)));
                let t = fp.add(fp.mul(4, fp.mul(y, fp.inv(125 % qd.q))), 5 % qd.q);
                let ok = match cfg().sqd {
                    0 => true,
                    d => fp.legendre(fp.mul(fp.from_i64(d), t)) >= 0,
                };
                if ok {
                    wrong += 1;
                }
            }
        }
        println!(
            "{}/{} {}/{} v={:?}: accepted by {} primes, rejected by {} {:?}, skipped {}, WRONG rejections (P̃ ∈ A_q) {}",
            pt.xn, pt.xd, pt.yn, pt.yd, pt.v, acc, rej.len(), &rej[..rej.len().min(8)], skip, wrong
        );
    }
}
