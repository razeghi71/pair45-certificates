//! Stage B: BMSST Lemma 11.1 (with the subgroup refinement), applied prime by prime.

use crate::common::{in_allowed, prime_data, primes_between, PrimeData};
use crate::count::FC;
use crate::group::{enumerate, hnf_mod, subgroup_size};
use crate::jac::{Div, Jac};
use crate::lattice::Lat;
use rayon::prelude::*;
use std::io::Write;
use std::time::Instant;

pub enum Outcome {
    Skip(&'static str),
    NoGain(u64),
    Gain { r: Vec<Vec<i128>>, h: u64, gain: u64, nbad: usize },
}

/// Exact #⟨gens⟩ if ≤ hmax (via ℓ-primary parts), else None.
fn h_size(jac: &Jac, pd: &PrimeData, gens: &[Div; 4], hmax: u64) -> Option<u64> {
    let mut total: u64 = 1;
    // largest primes first: they reject most primes after 4 scalar multiplications
    for &(l, e) in pd.fac.iter().rev() {
        let le = l.pow(e);
        let cof = pd.m / le;
        let proj: Vec<Div> = gens.iter().map(|g| jac.mul_u64(g, cof)).collect();
        if proj.iter().all(|g| g.is_zero()) {
            continue;
        }
        let s = if e == 1 {
            l
        } else {
            let cap = (hmax / total) as usize;
            if cap < l as usize {
                return None;
            }
            subgroup_size(jac, &proj, cap)? as u64
        };
        total = total.checked_mul(s)?;
        if total > hmax {
            return None;
        }
    }
    Some(total)
}

pub fn try_prime(pd: &PrimeData, lat: &Lat, hfactor: u64) -> Outcome {
    let q = pd.q;
    let jac = Jac::new(q, &FC);
    let fp = jac.fp;
    let mut gens = [Div::ZERO; 4];
    for j in 0..4 {
        let c = lat.row_mod(j, pd.m);
        let mut s = Div::ZERO;
        for k in 0..4 {
            if c[k] != 0 {
                s = jac.add(&s, &jac.mul_u64(&pd.db[k], c[k]));
            }
        }
        gens[j] = s;
    }
    // criterion III (relaxed): 12 (#H − 1) ≤ hfactor·q
    let hmax = hfactor * q / 12 + 1;
    let h = match h_size(&jac, pd, &gens, hmax) {
        Some(h) => h,
        None => return Outcome::Skip("H large"),
    };
    if h == 1 {
        return Outcome::Skip("H trivial");
    }
    let sub = match enumerate(&jac, &gens, h as usize) {
        Some(s) => s,
        None => return Outcome::Skip("enum"),
    };
    assert_eq!(sub.len() as u64, h);
    let inv125 = fp.inv(125 % q);
    let mut bad: Vec<u64> = vec![];
    for (n, hh) in sub.elems.iter().enumerate().skip(1) {
        for w in &pd.w {
            let s = jac.add(w, hh);
            if in_allowed(&fp, inv125, &s) {
                bad.push(n as u64);
                break;
            }
        }
    }
    let mut rows: Vec<Vec<i128>> = sub.rel.iter().map(|r| r.iter().map(|&x| x as i128).collect()).collect();
    for &n in &bad {
        rows.push(sub.digits(n).iter().map(|&x| x as i128).collect());
    }
    let r = hnf_mod(&rows, 4, h as i128);
    let det: i128 = (0..4).map(|i| r[i][i]).product();
    let gain = det as u64;
    if gain == 1 {
        return Outcome::NoGain(h);
    }
    Outcome::Gain { r, h, gain, nbad: bad.len() }
}

/// Independent re-check of one step L → L_new at q: L_new ⊂ L, [L : L_new] = gain,
/// K = ⟨bad⟩ (enumerated directly) has #H = gain·#K, and φ_q(L_new) ⊂ K.
fn verify_step(pd: &PrimeData, old: &Lat, new: &Lat, gain: u64) {
    let q = pd.q;
    let jac = Jac::new(q, &FC);
    let fp = jac.fp;
    let img = |lat: &Lat| -> [Div; 4] {
        let mut g = [Div::ZERO; 4];
        for j in 0..4 {
            let c = lat.row_mod(j, pd.m);
            let mut s = Div::ZERO;
            for k in 0..4 {
                s = jac.add(&s, &jac.mul_u64(&pd.db[k], c[k]));
            }
            g[j] = s;
        }
        g
    };
    let h = enumerate(&jac, &img(old), usize::MAX).unwrap();
    let inv125 = fp.inv(125 % q);
    let bad: Vec<Div> = h
        .elems
        .iter()
        .skip(1)
        .filter(|hh| pd.w.iter().any(|w| in_allowed(&fp, inv125, &jac.add(w, hh))))
        .copied()
        .collect();
    let k = enumerate(&jac, &bad, usize::MAX).unwrap();
    assert_eq!(h.len() as u64, gain * k.len() as u64, "verify: #H != gain·#K at q={}", q);
    for g in img(new).iter() {
        assert!(k.lookup(q, g).is_some(), "verify: φ_q(L_new) ⊄ K at q={}", q);
    }
    assert!(new.index() == old.index() * num_bigint::BigInt::from(gain), "verify: index at q={}", q);
    assert!(old.contains(new), "verify: L_new ⊄ L at q={}", q);
}

pub struct Params {
    pub qmin: u64,
    pub qmax: u64,
    pub batch: usize,
    pub hfactor: u64,
    pub target_log10: f64,
    pub ckpt: String,
    pub log: String,
}

pub fn run(mut lat: Lat, p: &Params) -> Lat {
    let primes = primes_between(p.qmin, p.qmax);
    let mut log = std::fs::OpenOptions::new().create(true).append(true).open(&p.log).unwrap();
    let t0 = Instant::now();
    let mut nsucc = 0usize;
    let mut stats = std::collections::BTreeMap::<&'static str, usize>::new();
    writeln!(log, "# stage B start: qmin={} qmax={} log10 index={:.3}", p.qmin, p.qmax, lat.log10_index()).unwrap();
    for chunk in primes.chunks(p.batch) {
        let lat0 = lat.clone();
        let res: Vec<(u64, Option<PrimeData>, &'static str)> = chunk
            .par_iter()
            .map(|&q| match prime_data(q, 7) {
                Err(e) => (q, None, e),
                Ok(pd) => match try_prime(&pd, &lat0, p.hfactor) {
                    Outcome::Gain { .. } => (q, Some(pd), "gain"),
                    Outcome::NoGain(_) => (q, None, "IV fails"),
                    Outcome::Skip(s) => (q, None, s),
                },
            })
            .collect();
        for (q, pd, tag) in res {
            *stats.entry(tag).or_insert(0) += 1;
            if let Some(pd) = pd {
                match try_prime(&pd, &lat, p.hfactor) {
                    Outcome::Gain { r, h, gain, nbad } => {
                        let new = lat.sublattice(&r, gain);
                        verify_step(&pd, &lat, &new, gain);
                        lat = new;
                        std::fs::OpenOptions::new()
                            .create(true)
                            .append(true)
                            .open(format!("{}.trace", p.log))
                            .unwrap()
                            .write_all(format!("q {} gain {}\n{}\n", q, gain, lat.to_string()).as_bytes())
                            .unwrap();
                        nsucc += 1;
                        writeln!(
                            log,
                            "q={} m={} #H={} bad={} gain={} log10index={:.3} t={:.1}s",
                            q,
                            pd.m,
                            h,
                            nbad,
                            gain,
                            lat.log10_index(),
                            t0.elapsed().as_secs_f64()
                        )
                        .unwrap();
                    }
                    _ => {
                        writeln!(log, "q={} gain lost after earlier updates", q).unwrap();
                    }
                }
            }
        }
        let last = *chunk.last().unwrap();
        std::fs::write(&p.ckpt, format!("{}\n{}\n", last, lat.to_string())).unwrap();
        writeln!(
            log,
            "# batch to q={} successes={} log10index={:.3} t={:.1}s stats={:?}",
            last,
            nsucc,
            lat.log10_index(),
            t0.elapsed().as_secs_f64(),
            stats
        )
        .unwrap();
        log.flush().unwrap();
        if lat.log10_index() >= p.target_log10 {
            break;
        }
    }
    lat
}
