/// B = Π ℓ^{cur_ℓ} from a Stage-A state file; checks that its residues are exactly W mod B.
fn stagea_modulus(path: &str) -> BigInt {
    let s = std::fs::read_to_string(path).unwrap();
    let mut lines = s.lines();
    let lp: Vec<u64> = lines.next().unwrap().split_whitespace().map(|t| t.parse().unwrap()).collect();
    let cur: Vec<u32> = lines.next().unwrap().split_whitespace().map(|t| t.parse().unwrap()).collect();
    let res: std::collections::BTreeSet<Vec<u64>> = lines
        .filter(|l| !l.trim().is_empty())
        .map(|l| l.split_whitespace().map(|t| t.parse().unwrap()).collect())
        .collect();
    let mut b = BigInt::from(1u32);
    for (l, e) in lp.iter().zip(&cur) {
        b *= BigInt::from(*l).pow(*e);
    }
    let wres: std::collections::BTreeSet<Vec<u64>> = common::cfg()
        .w
        .iter()
        .map(|w| {
            let mut a = vec![];
            for (l, e) in lp.iter().zip(&cur) {
                let m = (*l as i64).pow(*e);
                for k in 0..4 {
                    a.push(w.v[k].rem_euclid(m) as u64);
                }
            }
            a
        })
        .collect();
    assert!(res == wres, "Stage-A residues are not exactly W mod B");
    eprintln!("Stage A: B has {} digits; residues = W mod B ({} classes)", b.to_string().len(), res.len());
    b
}

fn findvec() {
    // vectors of the non-integral rational points of C, by search in [-R, R]^4 at several primes
    let r = 8i64;
    let primes = [101u64, 103, 107, 109, 113, 127, 131, 137];
    for p in common::C_RAT.iter() {
        let mut cands: Vec<[i64; 4]> = vec![];
        for (pi, &q) in primes.iter().enumerate() {
            let jac = Jac::new(q, &FC);
            let db = basis_images(&jac);
            let target = common::reduce_pt(&jac, p).unwrap();
            if pi == 0 {
                for a in -r..=r {
                    for b in -r..=r {
                        for c in -r..=r {
                            for d in -r..=r {
                                if common::combo(&jac, &db, &[a, b, c, d]) == target {
                                    cands.push([a, b, c, d]);
                                }
                            }
                        }
                    }
                }
            } else {
                cands.retain(|v| common::combo(&jac, &db, v) == target);
            }
        }
        println!("{}/{} {}/{}: {:?}", p.xn, p.xd, p.yn, p.yd, cands);
    }
}

mod common;
mod count;
mod factor;
mod ff;
mod group;
mod jac;
mod lattice;
mod stagea;
mod stageb;

use common::basis_images;
use count::{group_order, Rng, FC};
use ff::{Fp, SqTable};
use jac::{Div, Jac};
use num_bigint::BigInt;

fn fmt_div(d: &Div) -> String {
    format!("{} {} {} {} {}", d.deg, d.u1, d.u0, d.v1, d.v0)
}

fn validate(primes: &[u64]) {
    let mut rng = Rng(12345);
    for &p in primes {
        let jac = Jac::new(p, &FC);
        let fp = Fp::new(p);
        let sq = SqTable::new(&fp);
        let o = group_order(&jac, &sq, &mut rng);
        let db = basis_images(&jac);
        let s = common::combo(&jac, &db, &[3, 5, -7, 11]);
        let t = jac.dbl(&jac.add(&db[0], &db[1]));
        let mut bad = 0;
        for _ in 0..200 {
            let a = count::random_div(&jac, &mut rng);
            let b = count::random_div(&jac, &mut rng);
            if jac.add(&a, &b) != jac.add_generic(&a, &b) || jac.dbl(&a) != jac.add_generic(&a, &a) {
                bad += 1;
            }
            if !jac.is_valid(&jac.add(&a, &b)) {
                bad += 1;
            }
        }
        match o {
            Some(o) => {
                let killed = db.iter().all(|d| jac.mul_u64(d, o.n).is_zero());
                println!("{} {} {} {} | {} | {} | bad={} killed={}", p, o.a1, o.a2, o.n, fmt_div(&s), fmt_div(&t), bad, killed)
            }
            None => println!("{} NONE | {} | {} | bad={}", p, fmt_div(&s), fmt_div(&t), bad),
        }
    }
}

fn arg<T: std::str::FromStr>(args: &[String], key: &str, default: T) -> T {
    for w in args.windows(2) {
        if w[0] == key {
            return w[1].parse().ok().unwrap();
        }
    }
    default
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if let Some(n) = args.windows(2).find(|w| w[0] == "--threads").map(|w| w[1].parse::<usize>().unwrap()) {
        rayon::ThreadPoolBuilder::new().num_threads(n).build_global().unwrap();
    }
    if let Some(c) = args.windows(2).find(|w| w[0] == "--control").map(|w| w[1].clone()) {
        common::set_control(&c);
    }
    match args.get(1).map(|s| s.as_str()) {
        Some("findvec") => findvec(),
        Some("orders") => {
            // orders qmin qmax: print q m factorisation for all good q
            use rayon::prelude::*;
            let a: u64 = args[2].parse().unwrap();
            let b: u64 = args[3].parse().unwrap();
            let ps = common::primes_between(a, b);
            let out: Vec<String> = ps
                .par_iter()
                .map(|&q| match common::prime_data(q, 3) {
                    Ok(pd) => format!(
                        "{} {} {}",
                        q,
                        pd.m,
                        pd.fac.iter().map(|(l, e)| format!("{}^{}", l, e)).collect::<Vec<_>>().join("*")
                    ),
                    Err(e) => format!("{} FAIL {}", q, e),
                })
                .collect();
            for l in out {
                println!("{}", l);
            }
        }
        Some("validate") => {
            let ps: Vec<u64> = args[2..].iter().map(|s| s.parse().unwrap()).collect();
            validate(&ps);
        }
        Some("stagea") => {
            // --B "2:8,3:5,5:3,..." --qmax N
            let bspec: String = arg(&args, "--B", "2:6,3:3,5:2,7:2".to_string());
            let mut lprimes = vec![];
            let mut bmax = vec![];
            for part in bspec.split(',') {
                let mut it = part.split(':');
                lprimes.push(it.next().unwrap().parse::<u64>().unwrap());
                bmax.push(it.next().unwrap().parse::<u32>().unwrap());
            }
            let p = stagea::AParams {
                qmax: arg(&args, "--qmax", 20000u64),
                lprimes,
                bmax,
                cap: arg(&args, "--cap", 1usize << 22),
                min_ratio: arg(&args, "--minratio", 2.0f64),
                maxwork: arg(&args, "--maxwork", 2e10f64),
                maxgrowth: arg(&args, "--maxgrowth", 1.0f64),
                ratio: args.iter().any(|a| a == "--ratio"),
                order: args.windows(2).find(|w| w[0] == "--order").map(|w| w[1].split(',').map(|t| t.parse().unwrap()).collect()),
                log: arg(&args, "--log", "stagea.log".to_string()),
                out: arg(&args, "--out", "stagea.out".to_string()),
            };
            let spot: String = arg(&args, "--spot", String::new());
            if args.iter().any(|a| a == "--checkw") {
                stagea::checkw(&p);
            } else if spot.is_empty() {
                stagea::run(&p);
            } else {
                stagea::spot(&p, &spot, arg(&args, "--n", 20usize), arg(&args, "--qlo", 3u64), arg(&args, "--qlimit", 3000u64));
            }
        }
        Some("stageb") => {
            // start from B·Z⁴ (--B decimal) or a checkpoint (--resume file)
            let resume: String = arg(&args, "--resume", String::new());
            let (lat, qmin) = if !resume.is_empty() {
                let s = std::fs::read_to_string(&resume).unwrap();
                let (first, rest) = s.split_once('\n').unwrap();
                (lattice::Lat::from_string(rest), first.trim().parse::<u64>().unwrap() + 1)
            } else {
                let afile: String = arg(&args, "--afile", String::new());
                let b: BigInt = if !afile.is_empty() {
                    stagea_modulus(&afile)
                } else {
                    arg(&args, "--B", "1".to_string()).parse().unwrap()
                };
                (lattice::Lat::scalar(&b), arg(&args, "--qmin", 3u64))
            };
            let p = stageb::Params {
                qmin,
                qmax: arg(&args, "--qmax", 1_000_000u64),
                batch: arg(&args, "--batch", 2000usize),
                hfactor: arg(&args, "--hfactor", 4u64),
                target_log10: arg(&args, "--target", 1075.0f64),
                ckpt: arg(&args, "--ckpt", "stageb.ckpt".to_string()),
                log: arg(&args, "--log", "stageb.log".to_string()),
            };
            let lat = stageb::run(lat, &p);
            println!("final log10 index {:.3}", lat.log10_index());
        }
        _ => eprintln!("usage: mwsieve validate p... | stagea ... | stageb ..."),
    }
}
