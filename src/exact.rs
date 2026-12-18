//! Exact continued fractions of irrationals with a known structure, no precision involved

use rug::{Integer, Rational};

/// Partial quotients of (P + √M)/Q by the classic integer recurrence
/// a = ⌊(P + √M)/Q⌋, P' = aQ − P, Q' = (M − P'²)/Q, which stays exact while Q | M − P²
pub struct QuadraticCf {
    p: Integer,
    q: Integer,
    m: Integer,
    root: Integer,
}

impl QuadraticCf {
    /// a + b√d with b ≠ 0 and d > 1 not a perfect square
    pub fn new(a: &Rational, b: &Rational, d: &Integer) -> Self {
        // (A + B√d)/C over a common denominator
        let c = Integer::from(a.denom().lcm_ref(b.denom()));
        let big_a = Integer::from(a.numer() * Integer::from(&c / a.denom()));
        let big_b = Integer::from(b.numer() * Integer::from(&c / b.denom()));
        let m = Integer::from(big_b.square_ref()) * d;
        // B < 0: (A − √M)/C = (−A + √M)/(−C)
        let (p, q) = if big_b > 0 { (big_a, c) } else { (-big_a, -c) };
        // scale by |Q| so that Q | M − P²
        let abs_q = Integer::from(q.abs_ref());
        let m = m * Integer::from(abs_q.square_ref());
        let (p, q) = (p * &abs_q, q * &abs_q);
        let root = Integer::from(m.sqrt_ref());
        QuadraticCf { p, q, m, root }
    }
}

impl Iterator for QuadraticCf {
    type Item = Integer;

    fn next(&mut self) -> Option<Integer> {
        // √M is irrational, so ⌊(P + √M)/|Q|⌋ = ⌊(P + ⌊√M⌋)/|Q|⌋ and the value is never an integer
        let num = Integer::from(&self.p + &self.root);
        let a = if self.q > 0 {
            num.div_rem_floor(self.q.clone()).0
        } else {
            -(num.div_rem_floor(Integer::from(-&self.q)).0 + 1u32)
        };
        self.p = Integer::from(&a * &self.q) - &self.p;
        self.q = (Integer::from(&self.m - self.p.square_ref())).div_exact(&self.q);
        Some(a)
    }
}

/// e = [2; 1, 2, 1, 1, 4, 1, 1, 6, ...]
fn e_terms() -> impl Iterator<Item = Integer> {
    std::iter::once(Integer::from(2)).chain((1u32..).flat_map(|k| [Integer::from(1), Integer::from(2 * k), Integer::from(1)]))
}

/// Partial quotients of (a·e + b)/(c·e + d) (Raney): feed e's terms into z = (Ax + B)/(Cx + D)
/// and emit ⌊z⌋ once both ends of the tail x ∈ [1, ∞] agree on it; for fixed coefficients
/// the state stays bounded
pub struct MobiusCf {
    s: [Integer; 4],
    e: Box<dyn Iterator<Item = Integer>>,
}

impl MobiusCf {
    /// ad − bc ≠ 0 and a nonnegative value
    pub fn new(m: &[Rational; 4]) -> Self {
        let den = m.iter().fold(Integer::from(1), |l, r| l.lcm(r.denom()));
        let s = m.clone().map(|r| Integer::from(r.numer() * Integer::from(&den / r.denom())));
        MobiusCf { s, e: Box::new(e_terms()) }
    }
}

impl Iterator for MobiusCf {
    type Item = Integer;

    fn next(&mut self) -> Option<Integer> {
        loop {
            let [a, b, c, d] = &self.s;
            let (c1, a1) = (Integer::from(c + d), Integer::from(a + b));
            if *c != 0 && c1 != 0 && (*c > 0) == (c1 > 0) {
                let k = a.clone().div_rem_floor(c.clone()).0;
                if k == a1.div_rem_floor(c1).0 {
                    let (na, nb) = (Integer::from(a - Integer::from(&k * c)), Integer::from(b - Integer::from(&k * d)));
                    self.s = [c.clone(), d.clone(), na, nb];
                    return Some(k);
                }
            }
            // x = t + 1/x'
            let t = self.e.next().unwrap();
            let [a, b, c, d] = &self.s;
            self.s = [Integer::from(&t * a) + b, a.clone(), Integer::from(&t * c) + d, c.clone()];
        }
    }
}

/// Convergents (q, p, p² − D·q²) of √D up to the fundamental solution of Pell's equation
pub fn pell_rows(d: &Integer) -> Vec<(Integer, Integer, Integer)> {
    let mut rows = vec![];
    let (mut h0, mut h1) = (Integer::from(1), Integer::new());
    let (mut k0, mut k1) = (Integer::new(), Integer::from(1));
    for a in QuadraticCf::new(&Rational::new(), &Rational::from(1), d) {
        let h = Integer::from(&a * &h0) + &h1;
        let k = Integer::from(&a * &k0) + &k1;
        (h1, h0, k1, k0) = (h0, h, k0, k);
        let norm = Integer::from(h0.square_ref()) - Integer::from(k0.square_ref()) * d;
        let done = norm == 1;
        rows.push((k0.clone(), h0.clone(), norm));
        if done {
            return rows;
        }
    }
    unreachable!("the CF of a quadratic irrational is infinite")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn terms(a: (i32, i32), b: (i32, i32), d: u32, n: usize) -> Vec<Integer> {
        QuadraticCf::new(&Rational::from(a), &Rational::from(b), &Integer::from(d)).take(n).collect()
    }

    #[test]
    fn known_expansions() {
        let ints = |v: &[u32]| v.iter().map(|&x| Integer::from(x)).collect::<Vec<_>>();
        assert_eq!(terms((0, 1), (1, 1), 13, 8), ints(&[3, 1, 1, 1, 1, 6, 1, 1]));
        assert_eq!(terms((1, 2), (1, 2), 5, 5), ints(&[1, 1, 1, 1, 1]));
        // 1 − √2/3: negative b and a non-unit denominator
        assert_eq!(terms((1, 1), (-1, 3), 2, 6), ints(&[0, 1, 1, 8, 4, 8]));
        assert_eq!(terms((0, 1), (2, 7), 7, 6), ints(&[0, 1, 3, 10, 3, 2]));
    }

    #[test]
    fn mobius_images_of_e() {
        let cf = |m: [i32; 4], n: usize| -> Vec<Integer> { MobiusCf::new(&m.map(Rational::from)).take(n).collect() };
        let ints = |v: &[u32]| v.iter().map(|&x| Integer::from(x)).collect::<Vec<_>>();
        assert_eq!(cf([1, 0, 0, 1], 9), ints(&[2, 1, 2, 1, 1, 4, 1, 1, 6]));
        // (e − 1)/(e + 1) = tanh(1/2) = [0; 2, 6, 10, 14, ...]
        assert_eq!(cf([1, -1, 1, 1], 6), ints(&[0, 2, 6, 10, 14, 18]));
        assert_eq!(cf([1, 0, 0, 2], 8), ints(&[1, 2, 1, 3, 1, 1, 1, 3]));
    }

    #[test]
    fn pell_fundamental_solutions() {
        let last = |d: u32| pell_rows(&Integer::from(d)).pop().unwrap();
        assert_eq!(last(13), (Integer::from(180), Integer::from(649), Integer::from(1)));
        assert_eq!(last(61), (Integer::from(226153980u32), Integer::from(1766319049u32), Integer::from(1)));
    }
}
