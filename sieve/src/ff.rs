//! Prime field F_p arithmetic. `p < 2^32` uses a u64 product; larger `p < 2^63` uses u128.

#[derive(Clone, Copy, Debug)]
pub struct Fp {
    pub p: u64,
    small: bool,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!(p > 2 && p < (1u64 << 63));
        Fp { p, small: p < (1u64 << 32) }
    }
    #[inline(always)]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }
    #[inline(always)]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.p - b }
    }
    #[inline(always)]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }
    #[inline(always)]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        if self.small {
            (a * b) % self.p
        } else {
            ((a as u128 * b as u128) % self.p as u128) as u64
        }
    }
    #[inline(always)]
    pub fn sqr(&self, a: u64) -> u64 {
        self.mul(a, a)
    }
    /// Reduce a signed integer.
    pub fn from_i64(&self, a: i64) -> u64 {
        let r = a.rem_euclid(self.p as i64);
        r as u64
    }
    pub fn pow(&self, mut a: u64, mut e: u64) -> u64 {
        let mut r = 1u64;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        r
    }
    /// Inverse by the extended Euclidean algorithm; `a != 0`.
    #[inline]
    pub fn inv(&self, a: u64) -> u64 {
        debug_assert!(a != 0 && a < self.p);
        let (mut r0, mut r1) = (self.p as i128, a as i128);
        let (mut t0, mut t1) = (0i128, 1i128);
        while r1 != 0 {
            let q = r0 / r1;
            let r2 = r0 - q * r1;
            r0 = r1;
            r1 = r2;
            let t2 = t0 - q * t1;
            t0 = t1;
            t1 = t2;
        }
        debug_assert!(r0 == 1);
        let t = t0.rem_euclid(self.p as i128);
        t as u64
    }
    /// Legendre symbol: 1, p-1 (as -1 → returns -1), 0.
    pub fn legendre(&self, a: u64) -> i32 {
        if a == 0 {
            return 0;
        }
        if self.pow(a, (self.p - 1) / 2) == 1 { 1 } else { -1 }
    }
    /// Square root of a square `a` (Tonelli–Shanks).
    pub fn sqrt(&self, a: u64) -> Option<u64> {
        if a == 0 {
            return Some(0);
        }
        let p = self.p;
        if self.legendre(a) != 1 {
            return None;
        }
        if p % 4 == 3 {
            return Some(self.pow(a, (p + 1) / 4));
        }
        let mut q = p - 1;
        let mut s = 0;
        while q % 2 == 0 {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, (q + 1) / 2);
        while t != 1 {
            let mut i = 0;
            let mut tt = t;
            while tt != 1 {
                tt = self.mul(tt, tt);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.mul(b, b);
            }
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
}

/// Bit table of squares in F_p (index a ↦ a is a nonzero square or 0).
pub struct SqTable {
    bits: Vec<u64>,
}

impl SqTable {
    pub fn new(fp: &Fp) -> Self {
        let p = fp.p as usize;
        let mut bits = vec![0u64; p / 64 + 1];
        bits[0] |= 1; // 0 counts as a square here
        // x^2 for x = 1..(p-1)/2 by finite differences: (x+1)^2 = x^2 + 2x + 1
        let mut sq: u64 = 0;
        let mut d: u64 = 1;
        for _ in 1..=((p - 1) / 2) {
            sq += d;
            if sq >= fp.p {
                sq -= fp.p;
            }
            bits[(sq / 64) as usize] |= 1u64 << (sq % 64);
            d += 2;
            if d >= fp.p {
                d -= fp.p;
            }
        }
        SqTable { bits }
    }
    #[inline(always)]
    pub fn is_sq(&self, a: u64) -> bool {
        (self.bits[(a / 64) as usize] >> (a % 64)) & 1 == 1
    }
}
