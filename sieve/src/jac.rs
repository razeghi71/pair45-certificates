//! Jacobian of a genus-2 curve `y² = f(x)`, `f` monic of degree 5, over F_p.
//! Elements in Mumford form `(u, v)`: `u` monic, `deg v < deg u ≤ 2`, `u | v² − f`.
//! Generic Cantor composition + reduction, with fast paths for the generic cases of
//! addition (deg u₁ = deg u₂ = 2, coprime) and doubling (deg u = 2, gcd(u, v) = 1).

use crate::ff::Fp;

const N: usize = 12;

#[derive(Clone, Copy, Debug)]
pub struct Poly {
    pub c: [u64; N],
    pub d: i32, // -1 for the zero polynomial
}

impl Poly {
    pub fn zero() -> Self {
        Poly { c: [0; N], d: -1 }
    }
    pub fn constant(a: u64) -> Self {
        let mut p = Poly::zero();
        if a != 0 {
            p.c[0] = a;
            p.d = 0;
        }
        p
    }
    pub fn from_coeffs(cs: &[u64]) -> Self {
        let mut p = Poly::zero();
        for (i, &a) in cs.iter().enumerate() {
            p.c[i] = a;
        }
        p.norm(cs.len() as i32 - 1);
        p
    }
    #[inline]
    fn norm(&mut self, mut d: i32) {
        while d >= 0 && self.c[d as usize] == 0 {
            d -= 1;
        }
        self.d = d;
    }
    #[inline]
    pub fn lead(&self) -> u64 {
        if self.d < 0 { 0 } else { self.c[self.d as usize] }
    }
}

pub fn padd(fp: &Fp, a: &Poly, b: &Poly) -> Poly {
    let mut r = Poly::zero();
    let d = a.d.max(b.d);
    for i in 0..=(d.max(-1)) as i64 {
        let i = i as usize;
        if d < 0 {
            break;
        }
        r.c[i] = fp.add(a.c[i], b.c[i]);
    }
    r.norm(d);
    r
}

pub fn psub(fp: &Fp, a: &Poly, b: &Poly) -> Poly {
    let mut r = Poly::zero();
    let d = a.d.max(b.d);
    if d >= 0 {
        for i in 0..=d as usize {
            r.c[i] = fp.sub(a.c[i], b.c[i]);
        }
    }
    r.norm(d);
    r
}

pub fn pneg(fp: &Fp, a: &Poly) -> Poly {
    let mut r = *a;
    if a.d >= 0 {
        for i in 0..=a.d as usize {
            r.c[i] = fp.neg(a.c[i]);
        }
    }
    r
}

pub fn pscale(fp: &Fp, a: &Poly, s: u64) -> Poly {
    let mut r = Poly::zero();
    if a.d >= 0 && s != 0 {
        for i in 0..=a.d as usize {
            r.c[i] = fp.mul(a.c[i], s);
        }
        r.d = a.d;
    }
    r
}

pub fn pmul(fp: &Fp, a: &Poly, b: &Poly) -> Poly {
    let mut r = Poly::zero();
    if a.d < 0 || b.d < 0 {
        return r;
    }
    let d = a.d + b.d;
    assert!((d as usize) < N);
    for i in 0..=a.d as usize {
        if a.c[i] == 0 {
            continue;
        }
        for j in 0..=b.d as usize {
            r.c[i + j] = fp.add(r.c[i + j], fp.mul(a.c[i], b.c[j]));
        }
    }
    r.norm(d);
    r
}

/// Division with remainder by a nonzero polynomial.
pub fn pdivrem(fp: &Fp, a: &Poly, b: &Poly) -> (Poly, Poly) {
    assert!(b.d >= 0);
    let mut r = *a;
    let mut q = Poly::zero();
    if a.d < b.d {
        return (q, r);
    }
    let il = fp.inv(b.lead());
    let qd = a.d - b.d;
    let mut i = a.d;
    while i >= b.d {
        let coef = fp.mul(r.c[i as usize], il);
        let k = (i - b.d) as usize;
        q.c[k] = coef;
        if coef != 0 {
            for j in 0..=b.d as usize {
                r.c[k + j] = fp.sub(r.c[k + j], fp.mul(coef, b.c[j]));
            }
        }
        i -= 1;
    }
    q.norm(qd);
    r.norm(b.d - 1);
    (q, r)
}

pub fn pmod(fp: &Fp, a: &Poly, b: &Poly) -> Poly {
    pdivrem(fp, a, b).1
}

pub fn pmonic(fp: &Fp, a: &Poly) -> Poly {
    if a.d < 0 {
        return *a;
    }
    let l = a.lead();
    if l == 1 {
        return *a;
    }
    pscale(fp, a, fp.inv(l))
}

/// Extended gcd: returns (g monic, s, t) with g = s a + t b. If both zero, g = 0.
pub fn pxgcd(fp: &Fp, a: &Poly, b: &Poly) -> (Poly, Poly, Poly) {
    let (mut r0, mut r1) = (*a, *b);
    let (mut s0, mut s1) = (Poly::constant(1), Poly::zero());
    let (mut t0, mut t1) = (Poly::zero(), Poly::constant(1));
    while r1.d >= 0 {
        let (q, r2) = pdivrem(fp, &r0, &r1);
        let s2 = psub(fp, &s0, &pmul(fp, &q, &s1));
        let t2 = psub(fp, &t0, &pmul(fp, &q, &t1));
        r0 = r1;
        r1 = r2;
        s0 = s1;
        s1 = s2;
        t0 = t1;
        t1 = t2;
    }
    if r0.d < 0 {
        return (r0, s0, t0);
    }
    let il = fp.inv(r0.lead());
    (pscale(fp, &r0, il), pscale(fp, &s0, il), pscale(fp, &t0, il))
}

/// Divisor class in Mumford form. deg 2: u = x² + u1 x + u0, v = v1 x + v0;
/// deg 1: u = x + u0, v = v0 (u1 = v1 = 0); deg 0: zero.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Div {
    pub deg: u8,
    pub u1: u64,
    pub u0: u64,
    pub v1: u64,
    pub v0: u64,
}

impl Div {
    pub const ZERO: Div = Div { deg: 0, u1: 0, u0: 0, v1: 0, v0: 0 };
    #[inline]
    pub fn is_zero(&self) -> bool {
        self.deg == 0
    }
    /// Injective 128-bit key for p < 2^32 - 2.
    #[inline]
    pub fn key(&self, p: u64) -> u128 {
        let u1 = match self.deg {
            2 => self.u1,
            1 => p,
            _ => p + 1,
        };
        (u1 as u128) << 96 | (self.u0 as u128) << 64 | (self.v1 as u128) << 32 | self.v0 as u128
    }
    fn to_polys(&self) -> (Poly, Poly) {
        match self.deg {
            0 => (Poly::constant(1), Poly::zero()),
            1 => (Poly::from_coeffs(&[self.u0, 1]), Poly::from_coeffs(&[self.v0])),
            _ => (Poly::from_coeffs(&[self.u0, self.u1, 1]), Poly::from_coeffs(&[self.v0, self.v1])),
        }
    }
    fn from_polys(u: &Poly, v: &Poly) -> Div {
        debug_assert!(u.lead() == 1 && u.d <= 2 && v.d < u.d.max(0) + if u.d == 0 { 0 } else { 0 });
        match u.d {
            0 => Div::ZERO,
            1 => Div { deg: 1, u1: 0, u0: u.c[0], v1: 0, v0: v.c[0] },
            2 => Div { deg: 2, u1: u.c[1], u0: u.c[0], v1: v.c[1], v0: v.c[0] },
            _ => panic!("unreduced"),
        }
    }
}

#[derive(Clone)]
pub struct Jac {
    pub fp: Fp,
    pub f: Poly, // monic degree 5
}

impl Jac {
    /// `fc` = [f0, f1, f2, f3, f4] as signed integers; f is x^5 + f4 x^4 + ... + f0.
    pub fn new(p: u64, fc: &[i64; 5]) -> Self {
        let fp = Fp::new(p);
        let mut cs = [0u64; 6];
        for i in 0..5 {
            cs[i] = fp.from_i64(fc[i]);
        }
        cs[5] = 1;
        Jac { fp, f: Poly::from_coeffs(&cs) }
    }
    pub fn p(&self) -> u64 {
        self.fp.p
    }
    #[inline]
    pub fn eval_f(&self, x: u64) -> u64 {
        let fp = &self.fp;
        let mut r = 0u64;
        for i in (0..=5).rev() {
            r = fp.add(fp.mul(r, x), self.f.c[i]);
        }
        r
    }
    /// The class of P − ∞ for an affine point P = (x, y).
    pub fn point(&self, x: u64, y: u64) -> Div {
        debug_assert!(self.fp.sqr(y) == self.eval_f(x));
        Div { deg: 1, u1: 0, u0: self.fp.neg(x), v1: 0, v0: y }
    }
    pub fn neg(&self, a: &Div) -> Div {
        Div { deg: a.deg, u1: a.u1, u0: a.u0, v1: self.fp.neg(a.v1), v0: self.fp.neg(a.v0) }
    }
    /// Check Mumford conditions (debug / validation).
    pub fn is_valid(&self, a: &Div) -> bool {
        let fp = &self.fp;
        let (u, v) = a.to_polys();
        let r = pmod(fp, &psub(fp, &pmul(fp, &v, &v), &self.f), &u);
        r.d < 0
    }

    /// Generic Cantor: composition then reduction.
    pub fn add_generic(&self, a: &Div, b: &Div) -> Div {
        let fp = &self.fp;
        let (u1, v1) = a.to_polys();
        let (u2, v2) = b.to_polys();
        let (d0, e1, e2) = pxgcd(fp, &u1, &u2);
        let (d, c1, c2) = pxgcd(fp, &d0, &padd(fp, &v1, &v2));
        // d = c1 d0 + c2 (v1+v2) = c1 e1 u1 + c1 e2 u2 + c2 (v1 + v2)
        let s1 = pmul(fp, &c1, &e1);
        let s2 = pmul(fp, &c1, &e2);
        let s3 = c2;
        let dd = pmul(fp, &d, &d);
        let u = pdivrem(fp, &pmul(fp, &u1, &u2), &dd).0;
        let t1 = pmul(fp, &pmul(fp, &s1, &u1), &v2);
        let t2 = pmul(fp, &pmul(fp, &s2, &u2), &v1);
        let t3 = pmul(fp, &s3, &padd(fp, &pmul(fp, &v1, &v2), &self.f));
        let num = padd(fp, &padd(fp, &t1, &t2), &t3);
        let v = pmod(fp, &pdivrem(fp, &num, &d).0, &u);
        self.reduce(u, v)
    }

    fn reduce(&self, mut u: Poly, mut v: Poly) -> Div {
        let fp = &self.fp;
        v = if u.d > 0 { pmod(fp, &v, &u) } else { Poly::zero() };
        while u.d > 2 {
            let un = pdivrem(fp, &psub(fp, &self.f, &pmul(fp, &v, &v)), &u).0;
            u = pmonic(fp, &un);
            v = pmod(fp, &pneg(fp, &v), &u);
        }
        u = pmonic(fp, &u);
        if u.d <= 0 {
            return Div::ZERO;
        }
        v = pmod(fp, &v, &u);
        Div::from_polys(&u, &v)
    }

    /// From l (deg ≤ 3) with u1u2 | f − l², return reduce((f − l²)/(u1u2), −l).
    #[inline]
    fn finish(&self, uu: &Poly, l: &Poly) -> Div {
        let fp = &self.fp;
        let num = psub(fp, &self.f, &pmul(fp, l, l));
        let un = pmonic(fp, &pdivrem(fp, &num, uu).0);
        if un.d <= 0 {
            return Div::ZERO;
        }
        let vn = pmod(fp, &pneg(fp, l), &un);
        if un.d <= 2 {
            Div::from_polys(&un, &vn)
        } else {
            self.reduce(un, vn)
        }
    }

    pub fn add(&self, a: &Div, b: &Div) -> Div {
        if a.deg == 0 {
            return *b;
        }
        if b.deg == 0 {
            return *a;
        }
        if a == b {
            return self.dbl(a);
        }
        let fp = &self.fp;
        if a.deg == 2 && b.deg == 2 {
            // u1 mod u2 = ax + b
            let aa = fp.sub(a.u1, b.u1);
            let bb = fp.sub(a.u0, b.u0);
            // resultant N = bb² − aa bb u21 + aa² u20
            let nres = fp.add(fp.sub(fp.sqr(bb), fp.mul(fp.mul(aa, bb), b.u1)), fp.mul(fp.sqr(aa), b.u0));
            if nres != 0 {
                let w1 = fp.sub(b.v1, a.v1);
                let w0 = fp.sub(b.v0, a.v0);
                // s' = (w1 bb − aa w0) x + (w0 (bb − aa u21) + aa w1 u20)
                let s1p = fp.sub(fp.mul(w1, bb), fp.mul(aa, w0));
                let s0p = fp.add(fp.mul(w0, fp.sub(bb, fp.mul(aa, b.u1))), fp.mul(fp.mul(aa, w1), b.u0));
                let ni = fp.inv(nres);
                let s1 = fp.mul(s1p, ni);
                let s0 = fp.mul(s0p, ni);
                let (u1p, v1p) = a.to_polys();
                let (u2p, _) = b.to_polys();
                let s = Poly::from_coeffs(&[s0, s1]);
                let l = padd(fp, &pmul(fp, &s, &u1p), &v1p);
                let uu = pmul(fp, &u1p, &u2p);
                return self.finish(&uu, &l);
            }
        }
        self.add_generic(a, b)
    }

    pub fn dbl(&self, a: &Div) -> Div {
        if a.deg == 0 {
            return *a;
        }
        let fp = &self.fp;
        if a.deg == 2 {
            let aa = fp.add(a.v1, a.v1);
            let bb = fp.add(a.v0, a.v0);
            let nres = fp.add(fp.sub(fp.sqr(bb), fp.mul(fp.mul(aa, bb), a.u1)), fp.mul(fp.sqr(aa), a.u0));
            if nres != 0 {
                let (up, vp) = a.to_polys();
                // k = (f − v²)/u, then k mod u = k1 x + k0
                let k = pdivrem(fp, &psub(fp, &self.f, &pmul(fp, &vp, &vp)), &up).0;
                let km = pmod(fp, &k, &up);
                let w1 = km.c[1];
                let w0 = km.c[0];
                let s1p = fp.sub(fp.mul(w1, bb), fp.mul(aa, w0));
                let s0p = fp.add(fp.mul(w0, fp.sub(bb, fp.mul(aa, a.u1))), fp.mul(fp.mul(aa, w1), a.u0));
                let ni = fp.inv(nres);
                let s = Poly::from_coeffs(&[fp.mul(s0p, ni), fp.mul(s1p, ni)]);
                let l = padd(fp, &pmul(fp, &s, &up), &vp);
                let uu = pmul(fp, &up, &up);
                return self.finish(&uu, &l);
            }
        }
        self.add_generic(a, a)
    }

    pub fn sub(&self, a: &Div, b: &Div) -> Div {
        self.add(a, &self.neg(b))
    }

    pub fn mul_u64(&self, a: &Div, n: u64) -> Div {
        let mut r = Div::ZERO;
        if n == 0 || a.is_zero() {
            return r;
        }
        let top = 63 - n.leading_zeros();
        for i in (0..=top).rev() {
            r = self.dbl(&r);
            if (n >> i) & 1 == 1 {
                r = self.add(&r, a);
            }
        }
        r
    }

    pub fn mul_u128(&self, a: &Div, n: u128) -> Div {
        let mut r = Div::ZERO;
        if n == 0 || a.is_zero() {
            return r;
        }
        let top = 127 - n.leading_zeros();
        for i in (0..=top).rev() {
            r = self.dbl(&r);
            if (n >> i) & 1 == 1 {
                r = self.add(&r, a);
            }
        }
        r
    }

    /// Signed multiple.
    pub fn mul_i64(&self, a: &Div, n: i64) -> Div {
        if n >= 0 {
            self.mul_u64(a, n as u64)
        } else {
            self.neg(&self.mul_u64(a, n.unsigned_abs()))
        }
    }
}
