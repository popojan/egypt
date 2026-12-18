use std::cmp::Ordering;
use num_prime::nt_funcs::nth_prime;
use rug::{Integer, Float, Rational};
use rug::float::{Constant, Round};
use rug::ops::{AssignRound, DivRounding, Pow};

/// Value of an RPN expression: exact, or an interval that rigorously encloses it
#[derive(Clone, Debug, PartialEq)]
pub enum Enclosure {
    Exact(Rational),
    /// a + b·√d exactly, with b ≠ 0 and d > 1 not a perfect square
    Quadratic(Rational, Rational, Integer),
    /// (a·e + b)/(c·e + d) exactly, with ad − bc ≠ 0
    MobiusE([Rational; 4]),
    /// lo < hi; the true value lies in [lo, hi]
    Interval(Rational, Rational),
    /// nothing is known at this precision (e.g. a division by an interval containing 0)
    Unknown,
}

#[derive(Clone)]
enum Value {
    Exact(Rational),
    Quad(Rational, Rational, Integer),
    /// (a·e + b)/(c·e + d), with ad − bc ≠ 0
    MobE([Rational; 4]),
    Interval(Float, Float),
    Unknown,
}

/// Strip square factors of small primes; a remaining large square factor only means two
/// spellings of one surd are told apart by `align`, not a wrong value
fn reduce_surd(mut d: Integer) -> (Integer, Integer) {
    let mut s = Integer::from(1);
    for p in (2u32..1000).filter(|n| (2..*n).take_while(|k| k * k <= *n).all(|k| n % k != 0)) {
        let p2 = p * p;
        while d.is_divisible_u(p2) {
            d /= p2;
            s *= p;
        }
    }
    if d.is_perfect_square() {
        s *= d.clone().sqrt();
        d = Integer::from(1);
    }
    (s, d)
}

/// √r for a rational r ≥ 0, exact when r is a square or a quadratic surd
fn sqrt_rational(r: &Rational) -> Value {
    let (n, m) = r.clone().into_numer_denom();
    // √(n/m) = √(n·m)/m
    let (s, d) = reduce_surd(n * &m);
    let b = Rational::from((s, m));
    if d == 1 { Value::Exact(b) } else { Value::Quad(Rational::new(), b, d) }
}

fn quad(a: Rational, b: Rational, d: Integer) -> Value {
    if b.is_zero() { Value::Exact(a) } else { Value::Quad(a, b, d) }
}

/// Both operands over one surd √d, if they share it: rationals fit any, and b√d2 = (b·k/d1)√d1 when d1·d2 = k²
fn align(x: &Value, y: &Value) -> Option<(Rational, Rational, Rational, Rational, Integer)> {
    match (x, y) {
        (Value::Quad(a1, b1, d1), Value::Quad(a2, b2, d2)) => {
            if d1 == d2 {
                return Some((a1.clone(), b1.clone(), a2.clone(), b2.clone(), d1.clone()));
            }
            let prod = Integer::from(d1 * d2);
            if !prod.is_perfect_square() {
                return None;
            }
            let b2 = Rational::from(b2 * Rational::from((prod.sqrt(), d1.clone())));
            Some((a1.clone(), b1.clone(), a2.clone(), b2, d1.clone()))
        }
        (Value::Quad(a, b, d), Value::Exact(r)) => Some((a.clone(), b.clone(), r.clone(), Rational::new(), d.clone())),
        (Value::Exact(r), Value::Quad(a, b, d)) => Some((r.clone(), Rational::new(), a.clone(), b.clone(), d.clone())),
        // only reached from the powers of a surd; any d does for two rationals
        (Value::Exact(r1), Value::Exact(r2)) => Some((r1.clone(), Rational::new(), r2.clone(), Rational::new(), Integer::from(2))),
        _ => None,
    }
}

/// Exact arithmetic in ℚ(√d); None when the operands do not share a surd or the result leaves it
fn quad_binop(op: &str, x: &Value, y: &Value) -> Option<Value> {
    if let ("^", Value::Exact(e)) = (op, y) {
        if *e.denom() != 1 || !matches!(x, Value::Quad(..)) {
            return None;
        }
        let n = e.numer().to_i32()?;
        let mut base = x.clone();
        let mut acc = Value::Exact(Rational::from(1));
        let mut m = n.unsigned_abs();
        while m > 0 {
            if m & 1 == 1 {
                acc = quad_binop("*", &acc, &base)?;
            }
            base = quad_binop("*", &base, &base)?;
            m >>= 1;
        }
        return if n < 0 { quad_binop("/", &Value::Exact(Rational::from(1)), &acc) } else { Some(acc) };
    }
    let (a1, b1, a2, b2, d) = align(x, y)?;
    let bd = |u: &Rational, v: &Rational| Rational::from(u * v) * &d;
    Some(match op {
        "+" => quad(a1 + a2, b1 + b2, d),
        "-" => quad(a1 - a2, b1 - b2, d),
        "*" => {
            let a = Rational::from(&a1 * &a2) + bd(&b1, &b2);
            let b = Rational::from(&a1 * &b2) + Rational::from(&a2 * &b1);
            quad(a, b, d)
        }
        "/" => {
            if a2.is_zero() && b2.is_zero() {
                fail("division by zero".into());
            }
            // multiply by the conjugate; a2² − b2²·d ≠ 0 since d is not a square
            let norm = Rational::from(&a2 * &a2) - bd(&b2, &b2);
            let a = (Rational::from(&a1 * &a2) - bd(&b1, &b2)) / &norm;
            let b = (Rational::from(&b1 * &a2) - Rational::from(&a1 * &b2)) / &norm;
            quad(a, b, d)
        }
        _ => return None,
    })
}

/// Sign of a + b√d (never zero for b ≠ 0)
fn quad_sign(a: &Rational, b: &Rational, d: &Integer) -> Ordering {
    let (sa, sb) = (a.cmp0(), b.cmp0());
    if sa != Ordering::Less && sb == Ordering::Greater || sa == Ordering::Greater && sb != Ordering::Less {
        return Ordering::Greater;
    }
    if sa != Ordering::Greater && sb == Ordering::Less || sa == Ordering::Less && sb != Ordering::Greater {
        return Ordering::Less;
    }
    // opposite signs: compare a² with b²·d
    let a2 = Rational::from(a * a);
    let b2d = Rational::from(b * b) * d;
    if sa == Ordering::Greater { a2.cmp(&b2d) } else { b2d.cmp(&a2) }
}

/// (a·e + b)/(c·e + d), or the rational it collapses to when ad = bc
fn mobius(m: [Rational; 4]) -> Value {
    let [a, b, c, d] = &m;
    if Rational::from(a * d) != Rational::from(b * c) {
        return Value::MobE(m);
    }
    Value::Exact(if c.is_zero() && d.is_zero() {
        fail("division by zero".into())
    } else if !c.is_zero() {
        Rational::from(a / c)
    } else {
        Rational::from(b / d)
    })
}

/// Exact arithmetic on Möbius images of e: with a rational, or between two linear forms
/// (c = 0) under + and −, and their quotient; None otherwise
fn mobius_binop(op: &str, x: &Value, y: &Value) -> Option<Value> {
    let r = |v: &Rational| v.clone();
    Some(match (x, y) {
        (Value::MobE([a, b, c, d]), Value::Exact(q)) => match op {
            "+" => mobius([Rational::from(q * c) + a, Rational::from(q * d) + b, r(c), r(d)]),
            "-" => mobius([Rational::from(a - Rational::from(q * c)), Rational::from(b - Rational::from(q * d)), r(c), r(d)]),
            "*" => mobius([Rational::from(q * a), Rational::from(q * b), r(c), r(d)]),
            "/" if !q.is_zero() => mobius([r(a), r(b), Rational::from(q * c), Rational::from(q * d)]),
            _ => return None,
        },
        (Value::Exact(q), Value::MobE([a, b, c, d])) => match op {
            "+" | "*" => return mobius_binop(op, y, x),
            "-" => mobius([Rational::from(q * c) - a, Rational::from(q * d) - b, r(c), r(d)]),
            "/" => mobius([Rational::from(q * c), Rational::from(q * d), r(a), r(b)]),
            _ => return None,
        },
        // linear forms (a·e + b)/d
        (Value::MobE([a1, b1, c1, d1]), Value::MobE([a2, b2, c2, d2])) if c1.is_zero() && c2.is_zero() => {
            let (p1, q1) = (Rational::from(a1 / d1), Rational::from(b1 / d1));
            let (p2, q2) = (Rational::from(a2 / d2), Rational::from(b2 / d2));
            let one = Rational::from(1);
            match op {
                "+" => mobius([p1 + p2, q1 + q2, Rational::new(), one]),
                "-" => mobius([p1 - p2, q1 - q2, Rational::new(), one]),
                "/" => mobius([p1, q1, p2, q2]),
                _ => return None,
            }
        }
        _ => return None,
    })
}

/// Enclosure of (a·e + b)/(c·e + d): monotone in e away from its pole, so the ends suffice
fn mobius_interval(m: &[Rational; 4], prec: u32) -> Value {
    let one = Float::with_val(prec, 1);
    let (lo, hi) = (dn(prec, one.exp_ref()), up(prec, one.exp_ref()));
    let at = |x: &Float| {
        let x = Value::Interval(x.clone(), x.clone());
        let num = binop("+", &binop("*", &Value::Exact(m[0].clone()), &x, prec), &Value::Exact(m[1].clone()), prec);
        let den = binop("+", &binop("*", &Value::Exact(m[2].clone()), &x, prec), &Value::Exact(m[3].clone()), prec);
        (num, den)
    };
    let e = Value::Interval(lo.clone(), hi.clone());
    let den = binop("+", &binop("*", &Value::Exact(m[2].clone()), &e, prec), &Value::Exact(m[3].clone()), prec);
    if let Some((dl, dh)) = den.bounds(prec) {
        if contains_zero(&dl, &dh) {
            return Value::Unknown;
        }
    }
    let ends: Vec<Value> = [lo, hi].iter().map(|x| { let (n, d) = at(x); binop("/", &n, &d, prec) }).collect();
    match (ends[0].bounds(prec), ends[1].bounds(prec)) {
        (Some((l1, h1)), Some((l2, h2))) => hull(vec![l1, l2], vec![h1, h2]),
        _ => Value::Unknown,
    }
}

/// Outward-rounded enclosure of a + b√d
fn quad_interval(a: &Rational, b: &Rational, d: &Integer, prec: u32) -> Value {
    let fd = Float::with_val(d.significant_bits().max(1), d);
    let root = Value::Interval(dn(prec, fd.sqrt_ref()), up(prec, fd.sqrt_ref()));
    let scaled = binop("*", &Value::Exact(b.clone()), &root, prec);
    binop("+", &Value::Exact(a.clone()), &scaled, prec)
}

fn dn<T>(prec: u32, v: T) -> Float where Float: AssignRound<T, Round = Round, Ordering = Ordering> {
    Float::with_val_round(prec, v, Round::Down).0
}

fn up<T>(prec: u32, v: T) -> Float where Float: AssignRound<T, Round = Round, Ordering = Ordering> {
    Float::with_val_round(prec, v, Round::Up).0
}

fn fail(msg: String) -> ! {
    eprintln!("Error: {}", msg);
    std::process::exit(1);
}

impl Value {
    fn bounds(&self, prec: u32) -> Option<(Float, Float)> {
        match self {
            Value::Exact(r) => Some((dn(prec, r), up(prec, r))),
            Value::Quad(a, b, d) => quad_interval(a, b, d, prec).bounds(prec),
            Value::MobE(m) => mobius_interval(m, prec).bounds(prec),
            Value::Interval(lo, hi) => Some((lo.clone(), hi.clone())),
            Value::Unknown => None,
        }
    }

    fn to_integer(&self) -> Integer {
        match self {
            Value::Exact(r) => r.numer().clone(),
            Value::Quad(..) | Value::MobE(..) => match self.bounds(256) {
                Some((lo, hi)) => Value::Interval(lo, hi).to_integer(),
                None => Value::Unknown.to_integer(),
            },
            Value::Interval(lo, hi) => match (lo.to_integer(), hi.to_integer()) {
                (Some(a), Some(b)) if a == b => a,
                _ => fail("integer argument is not determined at this precision".into()),
            },
            Value::Unknown => fail("integer argument is not determined at this precision".into()),
        }
    }

    fn exact_integer(&self, op: &str) -> Integer {
        match self {
            Value::Exact(r) if *r.denom() == 1 => r.numer().clone(),
            _ => fail(format!("{} needs integer arguments", op)),
        }
    }

    fn to_u64(&self) -> u64 {
        self.to_integer().to_u64().unwrap_or(0)
    }
}

/// Interval hull of values computed with downward and upward rounding
fn hull(lows: Vec<Float>, highs: Vec<Float>) -> Value {
    let lo = lows.into_iter().reduce(|a, b| if b < a { b } else { a }).unwrap();
    let hi = highs.into_iter().reduce(|a, b| if b > a { b } else { a }).unwrap();
    if lo.is_nan() || hi.is_nan() || lo.is_infinite() || hi.is_infinite() {
        Value::Unknown
    } else {
        Value::Interval(lo, hi)
    }
}

fn contains_zero(lo: &Float, hi: &Float) -> bool {
    *lo <= 0 && *hi >= 0
}

fn binop(op: &str, a: &Value, b: &Value, prec: u32) -> Value {
    let exact_irrational = |v: &Value| matches!(v, Value::Quad(..) | Value::MobE(..));
    if exact_irrational(a) || exact_irrational(b) {
        if let Some(v) = quad_binop(op, a, b).or_else(|| mobius_binop(op, a, b)) {
            return v;
        }
        let widen = |v: &Value| match v {
            Value::Quad(x, y, d) => quad_interval(x, y, d, prec),
            Value::MobE(m) => mobius_interval(m, prec),
            _ => v.clone(),
        };
        return binop(op, &widen(a), &widen(b), prec);
    }
    if let (Value::Exact(ra), Value::Exact(rb), "^") = (a, b, op) {
        if *rb == Rational::from((1, 2)) && *ra >= 0 {
            return sqrt_rational(ra);
        }
    }
    if let (Value::Exact(ra), Value::Exact(rb)) = (a, b) {
        // exact unless the exponent is fractional
        if op != "^" || *rb.denom() == 1 {
            return Value::Exact(match op {
                "+" => Rational::from(ra + rb),
                "-" => Rational::from(ra - rb),
                "*" => Rational::from(ra * rb),
                "/" => {
                    if rb.numer().is_zero() {
                        fail("division by zero".into());
                    }
                    Rational::from(ra / rb)
                }
                _ => match rb.numer().to_i32() {
                    Some(exp) if exp >= 0 || !ra.numer().is_zero() => Rational::from(ra.pow(exp)),
                    _ => fail(format!("exponent {} is out of range for base {}", rb, ra)),
                },
            });
        }
    }
    if let (Value::Exact(rb), "^") = (b, op) {
        if *rb.denom() == 1 {
            return int_pow(a, rb.numer(), prec);
        }
    }
    let (Some((al, ah)), Some((bl, bh))) = (a.bounds(prec), b.bounds(prec)) else {
        return Value::Unknown;
    };
    match op {
        "+" => Value::Interval(dn(prec, &al + &bl), up(prec, &ah + &bh)),
        "-" => Value::Interval(dn(prec, &al - &bh), up(prec, &ah - &bl)),
        "*" => {
            let c = [(&al, &bl), (&al, &bh), (&ah, &bl), (&ah, &bh)];
            hull(c.iter().map(|&(x, y)| dn(prec, x * y)).collect(), c.iter().map(|&(x, y)| up(prec, x * y)).collect())
        }
        "/" => {
            if contains_zero(&bl, &bh) {
                if let Value::Exact(rb) = b { if rb.numer().is_zero() { fail("division by zero".into()); } }
                return Value::Unknown;
            }
            let c = [(&al, &bl), (&al, &bh), (&ah, &bl), (&ah, &bh)];
            hull(c.iter().map(|&(x, y)| dn(prec, x / y)).collect(), c.iter().map(|&(x, y)| up(prec, x / y)).collect())
        }
        _ => {
            // x^y is monotone in each argument for x > 0, so the extremes sit at the corners
            if ah <= 0 {
                fail("fractional power of a non-positive base".into());
            }
            if al <= 0 {
                return Value::Unknown;
            }
            let c = [(&al, &bl), (&al, &bh), (&ah, &bl), (&ah, &bh)];
            hull(c.iter().map(|&(x, y)| dn(prec, x.pow(y))).collect(), c.iter().map(|&(x, y)| up(prec, x.pow(y))).collect())
        }
    }
}

/// Interval to an integer power: monotone for odd n, monotone in |x| for even n
fn int_pow(a: &Value, n: &Integer, prec: u32) -> Value {
    let Some(e) = n.to_i32() else { fail(format!("exponent {} is out of range", n)) };
    let Some((lo, hi)) = a.bounds(prec) else { return Value::Unknown };
    if e == 0 {
        return Value::Exact(Rational::from(1));
    }
    let m = e.unsigned_abs();
    // borrowed receivers give incomplete values, rounded once in the requested direction
    let (pl, ph) = if m % 2 == 1 || lo >= 0 {
        (dn(prec, (&lo).pow(m)), up(prec, (&hi).pow(m)))
    } else if hi <= 0 {
        (dn(prec, (&hi).pow(m)), up(prec, (&lo).pow(m)))
    } else {
        let top = if Float::with_val(prec, -&lo) > hi { Float::with_val(prec, -&lo) } else { hi };
        (Float::with_val(prec, 0), up(prec, (&top).pow(m)))
    };
    let p = Value::Interval(pl, ph);
    if e > 0 { p } else { binop("/", &Value::Exact(Rational::from(1)), &p, prec) }
}

/// a mod b = a − b·⌊a/b⌋; an undetermined ⌊a/b⌋ widens the result instead of failing
fn modulo(a: &Value, b: &Value, prec: u32) -> Value {
    if matches!(b, Value::Exact(r) if r.is_zero()) {
        fail("modulo zero".into());
    }
    let k = floor(&binop("/", a, b, prec), prec);
    binop("-", a, &binop("*", b, &k, prec), prec)
}

/// ⌊x⌋: exact for rationals, surds and e-images (irrational, so refining always settles it);
/// an interval gives the hull [⌊lo⌋, ⌊hi⌋], left for a higher precision to settle
fn floor(x: &Value, prec: u32) -> Value {
    match x {
        Value::Exact(r) => Value::Exact(r.clone().floor()),
        Value::Quad(a, b, d) => {
            // x = (p + q√d)/m with m > 0, and ⌊y/m⌋ = ⌊⌊y⌋/m⌋
            let m = Integer::from(a.denom().lcm_ref(b.denom()));
            let p = Integer::from(a.numer() * Integer::from(&m / a.denom()));
            let q = Integer::from(b.numer() * Integer::from(&m / b.denom()));
            // q²d is never a square, so ⌊q√d⌋ = −⌈|q|√d⌉ = −(isqrt + 1) for q < 0
            let s = (Integer::from(q.square_ref()) * d).sqrt();
            let fq = if q > 0 { s } else { -s - 1 };
            Value::Exact(Rational::from((p + fq).div_floor(&m)))
        }
        Value::MobE(m) => {
            let mut prec = prec.max(64);
            loop {
                if let v @ Value::Exact(_) = floor(&mobius_interval(m, prec), prec) {
                    return v;
                }
                prec = prec.saturating_mul(2);
            }
        }
        Value::Interval(lo, hi) => {
            let (fl, fh) = (lo.to_rational().unwrap().floor(), hi.to_rational().unwrap().floor());
            if fl == fh { Value::Exact(fl) } else { Value::Interval(dn(prec, &fl), up(prec, &fh)) }
        }
        Value::Unknown => Value::Unknown,
    }
}

/// ⌈x⌉ = −⌊−x⌋
fn ceil(x: &Value, prec: u32) -> Value {
    let neg = |v: &Value| binop("*", &Value::Exact(Rational::from(-1)), v, prec);
    neg(&floor(&neg(x), prec))
}

/// ln x; rational only at x = 1, e, 1/e (Lindemann–Weierstrass), so other values are enclosed
fn log(x: &Value, prec: u32) -> Value {
    match x {
        Value::Exact(r) if *r == 1 => return Value::Exact(Rational::new()),
        Value::MobE([a, b, c, d]) if b.is_zero() && c.is_zero() && a == d => return Value::Exact(Rational::from(1)),
        Value::MobE([a, b, c, d]) if a.is_zero() && d.is_zero() && b == c => return Value::Exact(Rational::from(-1)),
        _ => {}
    }
    let Some((lo, hi)) = x.bounds(prec) else { return Value::Unknown };
    if hi <= 0 {
        fail("logarithm of a non-positive value".into());
    }
    if lo <= 0 {
        return Value::Unknown;
    }
    Value::Interval(dn(prec, lo.ln_ref()), up(prec, hi.ln_ref()))
}

/// log_b a = ln a / ln b, exact when a and b are rational powers of one rational
fn logb(a: &Value, b: &Value, prec: u32) -> Value {
    if let (Value::Exact(x), Value::Exact(y)) = (a, b) {
        if *x <= 0 || *y <= 0 {
            fail("logarithm of a non-positive value".into());
        }
        if *y == 1 {
            fail("logarithm to base 1".into());
        }
        if let Some(r) = rational_log(x, y) {
            return Value::Exact(r);
        }
    }
    let lb = log(b, prec);
    if matches!(&lb, Value::Exact(r) if r.is_zero()) {
        fail("logarithm to base 1".into());
    }
    binop("/", &log(a, prec), &lb, prec)
}

/// p/q with x^q = y^p, else None (log_y x is then transcendental, by Gelfond–Schneider).
/// Such x = γ^p, y = γ^q, so H = max(num, den) has H(x) = H(γ)^|p| and H(y) = H(γ)^q,
/// whose common base a multiplicative Euclid finds without factoring
fn rational_log(x: &Rational, y: &Rational) -> Option<Rational> {
    if *x == 1 {
        return Some(Rational::new());
    }
    let h = |r: &Rational| r.numer().max(r.denom()).clone();
    let (hx, hy) = (h(x), h(y));
    let (mut u, mut v) = (hx.clone(), hy.clone());
    let base = loop {
        if u < v {
            std::mem::swap(&mut u, &mut v);
        }
        let (rest, k) = u.remove_factor(&v);
        if k == 0 {
            return None;
        }
        if rest == 1 {
            break v;
        }
        u = rest;
    };
    let (s, t) = (hx.remove_factor(&base).1, hy.remove_factor(&base).1);
    let e = Rational::from((s, t));
    let e = if (*x > 1) == (*y > 1) { e } else { -e };
    // candidate only: H forgets which of num, den carries γ
    let (p, q) = (e.numer().to_i32()?, e.denom().to_u32()?);
    let root = |n: &Integer| Some(n.clone().root_rem(Integer::new(), q)).filter(|(_, r)| r.is_zero()).map(|(s, _)| s);
    let gamma = Rational::from((root(y.numer())?, root(y.denom())?));
    (gamma.pow(p) == *x).then_some(e)
}

/// Unified RPN calculator supporting both exact rational and irrational operations.
///
/// Supported tokens:
/// - Numbers: integers of any size, decimals and scientific notation (all exact)
/// - Constants: pi, e, phi (golden ratio), sqrt2, gamma (Euler-Mascheroni)
/// - Binary ops: +, -, *, /, ^, % (floored modulo, also of rationals and irrationals), logb (a b logb = log_b a)
/// - Ternary op: powmod (a e m powmod = a^e mod m, integers)
/// - Unary ops: sqrt, log (natural), inv, floor, ceil, !, # (primorial: product of primes <= n), p (nth prime), np (next prime), pp (prev prime), fib
/// - Aggregators: seq (range), sum, prod, lcm
///
/// Irrational values are carried as intervals with outward rounding at the given precision (in bits).
pub fn eval_rpn(s: &str, precision: u32) -> Enclosure {
    let prec = precision;
    let mut stack: Vec<Value> = Vec::new();
    let pop = |stack: &mut Vec<Value>| stack.pop().unwrap_or_else(|| fail("RPN stack underflow".into()));

    for el in s.split_whitespace() {
        let el_lower = el.to_lowercase();

        // Constants (irrational)
        if el_lower == "pi" {
            stack.push(Value::Interval(dn(prec, Constant::Pi), up(prec, Constant::Pi)));
        } else if el_lower == "e" {
            let (z, u) = (Rational::new(), Rational::from(1));
            stack.push(Value::MobE([u.clone(), z.clone(), z, u]));
        } else if el_lower == "phi" {
            stack.push(Value::Quad(Rational::from((1, 2)), Rational::from((1, 2)), Integer::from(5)));
        } else if el_lower == "sqrt2" {
            stack.push(Value::Quad(Rational::new(), Rational::from(1), Integer::from(2)));
        } else if el_lower == "gamma" {
            stack.push(Value::Interval(dn(prec, Constant::Euler), up(prec, Constant::Euler)));
        }
        // Binary operators
        else if el == "^" || el == "-" || el == "+" || el == "*" || el == "/" {
            let b = pop(&mut stack);
            let a = pop(&mut stack);
            stack.push(binop(el, &a, &b, prec));
        }
        // Floored modulo a − b·⌊a/b⌋ (sign of b); exact surds and e-images stay exact
        else if el == "%" {
            let b = pop(&mut stack);
            let a = pop(&mut stack);
            stack.push(modulo(&a, &b, prec));
        }
        // a b logb -> log_b a
        else if el == "logb" {
            let b = pop(&mut stack);
            let a = pop(&mut stack);
            stack.push(logb(&a, &b, prec));
        }
        // a e m powmod -> a^e mod m in [0, |m|), without forming a^e; e < 0 needs a invertible mod m
        else if el == "powmod" {
            let m = pop(&mut stack).exact_integer("powmod");
            let e = pop(&mut stack).exact_integer("powmod");
            let a = pop(&mut stack).exact_integer("powmod");
            if m.is_zero() {
                fail("powmod modulo zero".into());
            }
            match a.pow_mod(&e, &m) {
                Ok(r) => stack.push(Value::Exact(Rational::from(r))),
                Err(a) => fail(format!("powmod: {} is not invertible modulo {}", a, m)),
            }
        }
        // Sequence generator: a b seq -> pushes a, a+1, ..., b
        else if el == "seq" {
            let b = pop(&mut stack).to_u64();
            let a = pop(&mut stack).to_u64();
            for i in a..=b {
                stack.push(Value::Exact(Rational::from(i)));
            }
        }
        // Aggregators: consume entire stack
        else if el == "sum" || el == "prod" {
            let (op, unit) = if el == "sum" { ("+", 0) } else { ("*", 1) };
            let mut c = Value::Exact(Rational::from(unit));
            while let Some(v) = stack.pop() {
                c = binop(op, &c, &v, prec);
            }
            stack.push(c);
        } else if el == "lcm" {
            let mut c = Integer::from(1);
            while let Some(v) = stack.pop() {
                c.lcm_mut(&v.to_integer());
            }
            stack.push(Value::Exact(Rational::from(c)));
        }
        // Factorial
        else if el == "!" {
            let n = pop(&mut stack).to_u64();
            let mut result = Integer::from(1);
            for i in 2..=n {
                result *= i;
            }
            stack.push(Value::Exact(Rational::from(result)));
        }
        // Primorial: n# = product of all primes <= n
        else if el == "#" {
            let n = pop(&mut stack).to_integer();
            let mut result = Integer::from(1);
            let mut p = Integer::from(2);
            while p <= n {
                result *= &p;
                p.next_prime_mut();
            }
            stack.push(Value::Exact(Rational::from(result)));
        }
        // Fibonacci (fast doubling)
        else if el == "fib" {
            let n = pop(&mut stack).to_u64();

            fn fib_pair(n: u64) -> (Integer, Integer) {
                if n == 0 {
                    return (Integer::from(0), Integer::from(1));
                }
                let (a, b) = fib_pair(n / 2);
                let c = &a * (Integer::from(2) * &b - &a);
                let d = a.clone() * &a + b.clone() * &b;
                if n % 2 == 0 {
                    (c, d)
                } else {
                    (d.clone(), c + d)
                }
            }

            stack.push(Value::Exact(Rational::from(fib_pair(n).0)));
        }
        // Prime functions
        else if el == "p" {
            let result = nth_prime(pop(&mut stack).to_u64());
            stack.push(Value::Exact(Rational::from(result)));
        } else if el == "np" {
            let mut n = pop(&mut stack).to_integer();
            n.next_prime_mut();
            stack.push(Value::Exact(Rational::from(n)));
        } else if el == "pp" {
            let n = pop(&mut stack).to_integer();
            // prev_prime: find largest prime < n
            let mut candidate = if n > 2 { Integer::from(&n - 1) } else { Integer::from(2) };
            while candidate > 1 {
                match candidate.is_probably_prime(25) {
                    rug::integer::IsPrime::Yes | rug::integer::IsPrime::Probably => break,
                    rug::integer::IsPrime::No => candidate -= 1,
                }
            }
            stack.push(Value::Exact(Rational::from(candidate)));
        }
        // Square root - exact for rationals (a square or a quadratic surd)
        else if el == "sqrt" {
            let a = pop(&mut stack);
            if let Value::Exact(r) = &a {
                if *r < 0 {
                    fail(format!("square root of negative {}", r));
                }
                stack.push(sqrt_rational(r));
                continue;
            }
            stack.push(match a.bounds(prec) {
                None => Value::Unknown,
                Some((lo, hi)) => {
                    if hi < 0 {
                        fail("square root of a negative value".into());
                    }
                    // an enclosure reaching below 0 still has a non-negative true value
                    let l = if lo <= 0 { Float::with_val(prec, 0) } else { dn(prec, lo.sqrt_ref()) };
                    Value::Interval(l, up(prec, hi.sqrt_ref()))
                }
            });
        }
        // Natural logarithm
        else if el == "log" {
            let a = pop(&mut stack);
            stack.push(log(&a, prec));
        }
        else if el == "floor" || el == "ceil" {
            let a = pop(&mut stack);
            stack.push(if el == "floor" { floor(&a, prec) } else { ceil(&a, prec) });
        }
        // Inverse
        else if el == "inv" {
            let a = pop(&mut stack);
            stack.push(binop("/", &Value::Exact(Rational::from(1)), &a, prec));
        }
        // Number literal: arbitrary-size integer, exact decimal or scientific notation
        else if let Ok(n) = el.parse::<Integer>() {
            stack.push(Value::Exact(Rational::from(n)));
        } else if let Some(r) = parse_decimal(el) {
            stack.push(Value::Exact(r));
        } else {
            eprintln!("Warning: unknown token '{}', using 0", el);
            stack.push(Value::Exact(Rational::from(0)));
        }
    }

    match stack.pop().unwrap_or(Value::Exact(Rational::from(0))) {
        Value::Exact(r) => Enclosure::Exact(r),
        Value::Quad(a, b, d) => Enclosure::Quadratic(a, b, d),
        Value::MobE(m) => Enclosure::MobiusE(m),
        Value::Unknown => Enclosure::Unknown,
        Value::Interval(lo, hi) => {
            let (lo, hi) = (lo.to_rational().unwrap(), hi.to_rational().unwrap());
            // zero width only when every rounding was exact
            if lo == hi { Enclosure::Exact(lo) } else { Enclosure::Interval(lo, hi) }
        }
    }
}

/// Exact irrationals as an outward-rounded interval at `precision` bits; others unchanged
pub fn enclose(e: Enclosure, precision: u32) -> Enclosure {
    let v = match &e {
        Enclosure::Quadratic(a, b, d) => quad_interval(a, b, d, precision),
        Enclosure::MobiusE(m) => mobius_interval(m, precision),
        _ => return e,
    };
    match v.bounds(precision) {
        Some((lo, hi)) => Enclosure::Interval(lo.to_rational().unwrap(), hi.to_rational().unwrap()),
        None => Enclosure::Unknown,
    }
}

/// Sign of a Möbius image of e (never zero), from enclosures of growing precision
fn mobius_sign(m: &[Rational; 4]) -> Ordering {
    let mut prec = 64;
    loop {
        if let Some((lo, hi)) = mobius_interval(m, prec).bounds(prec) {
            if lo > 0 { return Ordering::Greater; }
            if hi < 0 { return Ordering::Less; }
        }
        prec *= 2;
    }
}

/// |n / d| for exact or quadratic values over one surd; None when the surds differ
pub fn exact_quotient_abs(n: &Enclosure, d: &Enclosure) -> Option<Enclosure> {
    let value = |e: &Enclosure| match e {
        Enclosure::Exact(r) => Some(Value::Exact(r.clone())),
        Enclosure::Quadratic(a, b, d) => Some(Value::Quad(a.clone(), b.clone(), d.clone())),
        Enclosure::MobiusE(m) => Some(Value::MobE(m.clone())),
        _ => None,
    };
    let (n, d) = (value(n)?, value(d)?);
    if matches!(n, Value::MobE(..)) || matches!(d, Value::MobE(..)) {
        return Some(match mobius_binop("/", &n, &d)? {
            Value::Exact(r) => Enclosure::Exact(r.abs()),
            Value::MobE([a, b, c, d]) => {
                if mobius_sign(&[a.clone(), b.clone(), c.clone(), d.clone()]) == Ordering::Less {
                    Enclosure::MobiusE([-a, -b, c, d])
                } else {
                    Enclosure::MobiusE([a, b, c, d])
                }
            }
            _ => unreachable!(),
        });
    }
    Some(match (n, d) {
        (Value::Exact(a), Value::Exact(b)) => Enclosure::Exact(Rational::from(a / b).abs()),
        (n, d) => match quad_binop("/", &n, &d)? {
            Value::Exact(r) => Enclosure::Exact(r.abs()),
            Value::Quad(a, b, d) => {
                if quad_sign(&a, &b, &d) == Ordering::Less {
                    Enclosure::Quadratic(-a, -b, d)
                } else {
                    Enclosure::Quadratic(a, b, d)
                }
            }
            _ => unreachable!(),
        },
    })
}

/// Point value of an RPN expression (exact, or the lower end of its enclosure)
pub fn parse_rpn(s: &str, precision: u32) -> (Integer, Integer) {
    let r = match enclose(eval_rpn(s, precision), precision) {
        Enclosure::Exact(r) | Enclosure::Interval(r, _) => r,
        _ => Rational::from(0),
    };
    r.into_numer_denom()
}

/// Exact value of a decimal literal such as "2.50", "-.5" or "1.5e-3"; None for anything else
fn parse_decimal(s: &str) -> Option<Rational> {
    if let Some((mantissa, exp)) = s.split_once(['e', 'E']) {
        let m = mantissa.parse::<Integer>().ok().map(Rational::from).or_else(|| parse_plain_decimal(mantissa))?;
        let exp: i32 = exp.parse().ok()?;
        let scale = Rational::from(Integer::from(10).pow(exp.unsigned_abs()));
        return Some(if exp >= 0 { m * scale } else { m / scale });
    }
    parse_plain_decimal(s)
}

fn parse_plain_decimal(s: &str) -> Option<Rational> {
    let (negative, body) = match s.strip_prefix('-') {
        Some(rest) => (true, rest),
        None => (false, s.strip_prefix('+').unwrap_or(s)),
    };
    let (int_part, frac_part) = body.split_once('.')?;
    let digits = format!("{}{}", int_part, frac_part);
    if digits.is_empty() || !digits.bytes().all(|c| c.is_ascii_digit()) {
        return None;
    }
    let mut num = digits.parse::<Integer>().ok()?;
    if negative {
        num = -num;
    }
    let den = Integer::from(10).pow(frac_part.len() as u32);
    Some(Rational::from((num, den)))
}

/// Integer-valued RPN (used for Pell's D); a fractional result is truncated
pub fn _parse_rpn(s: &str) -> Integer {
    let (num, den) = parse_rpn(s, 256);
    if den == 1 {
        num
    } else {
        num / den
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn exact(expr: &str, num: &str, den: &str) {
        let (n, d) = parse_rpn(expr, 64);
        assert_eq!((n.to_string(), d.to_string()), (num.to_string(), den.to_string()), "{}", expr);
    }

    fn close_to_sqrt2(expr: &str) {
        let (n, d) = parse_rpn(expr, 64);
        let x = Rational::from((n, d));
        let err = (Rational::from(&x * &x) - 2u32).abs();
        assert!(err < Rational::from((1u32, Integer::from(1) << 60u32)), "{}", expr);
    }

    #[test]
    fn integer_literals_of_any_size() {
        exact("7", "7", "1");
        exact("-3", "-3", "1");
        exact("162259276829213363391578010288127", "162259276829213363391578010288127", "1");
        exact("162259276829213363391578010288127 170141183460469231731687303715884105727 /",
              "162259276829213363391578010288127", "170141183460469231731687303715884105727");
    }

    #[test]
    fn decimals_are_exact() {
        exact("0.1", "1", "10");
        exact("2.50", "5", "2");
        exact("-0.25", "-1", "4");
        exact(".5 2 *", "1", "1");
    }

    #[test]
    fn arithmetic() {
        exact("2 3 +", "5", "1");
        exact("2 3 -", "-1", "1");
        exact("2 3 *", "6", "1");
        exact("1 3 /", "1", "3");
        exact("2 10 ^", "1024", "1");
        exact("2 -2 ^", "1", "4");
        exact("2 107 ^ 1 -", "162259276829213363391578010288127", "1");
        exact("4 inv", "1", "4");
    }

    #[test]
    fn modulo() {
        exact("17 5 %", "2", "1");
        exact("-17 5 %", "3", "1");
        exact("17 -5 %", "-3", "1");
        exact("7 2 / 1 %", "1", "2");
        exact("2 127 ^ 1 - 1000000007 %", "639816141", "1");
        exact("2 127 1000000007 powmod", "639816142", "1");
        exact("3 -1 7 powmod", "5", "1");
        exact("-3 3 7 powmod", "1", "1");
        let q = |a: (i32, i32), b: (i32, i32), d: u32| Enclosure::Quadratic(Rational::from(a), Rational::from(b), Integer::from(d));
        assert_eq!(eval_rpn("phi 1 %", 64), q((-1, 2), (1, 2), 5));
        assert_eq!(eval_rpn("e 1 %", 64), Enclosure::MobiusE([1, -2, 0, 1].map(Rational::from)));
        let Enclosure::Interval(lo, hi) = eval_rpn("pi 1 %", 64) else { panic!() };
        assert!(lo > Rational::from((14159, 100000)) && hi < Rational::from((1416, 10000)));
    }

    #[test]
    fn floor_and_ceil() {
        let ex = |n: &str| Enclosure::Exact(Rational::from(n.parse::<Integer>().unwrap()));
        for (expr, v) in [("5 floor", "5"), ("5 ceil", "5"), ("7 2 / floor", "3"), ("7 2 / ceil", "4"),
                          ("-7 2 / floor", "-4"), ("-7 2 / ceil", "-3"), ("phi floor", "1"), ("phi ceil", "2"),
                          ("0 sqrt2 - floor", "-2"), ("0 sqrt2 - ceil", "-1"), ("1 3 / 2 sqrt 5 / + floor", "0"),
                          ("1 3 / 0 2 sqrt 5 / - + floor", "0"), ("100 phi * floor", "161"),
                          ("2 sqrt 10 30 ^ * floor", "1414213562373095048801688724209"),
                          ("e floor", "2"), ("e ceil", "3"), ("e inv floor", "0"), ("0 e - floor", "-3"),
                          ("e 10 20 ^ * floor", "271828182845904523536"), ("1 e 3 - / ceil", "-3"),
                          ("pi floor", "3"), ("pi ceil", "4"), ("pi 10 20 ^ * floor", "314159265358979323846")] {
            assert_eq!(eval_rpn(expr, 128), ex(v), "{}", expr);
        }
        // undetermined at 64 bits: the integer hull, for a higher precision to settle
        let Enclosure::Interval(lo, hi) = eval_rpn("pi 10 20 ^ * floor", 64) else { panic!() };
        let v = Rational::from(314159265358979323846u128);
        assert!(*lo.denom() == 1 && *hi.denom() == 1 && lo <= v && v <= hi);
        assert!(matches!(eval_rpn("pi pi - floor", 1024), Enclosure::Interval(..)));
        assert!(matches!(eval_rpn("gamma 2 70 ^ * 1 %", 64), Enclosure::Interval(..)));
    }

    #[test]
    fn logarithms() {
        for (expr, v) in [("1 log", (0, 1)), ("e log", (1, 1)), ("e inv log", (-1, 1)), ("e e logb", (1, 1)),
                          ("8 2 logb", (3, 1)), ("8 4 logb", (3, 2)), ("1 8 / 2 logb", (-3, 1)), ("4 0.5 logb", (-2, 1)),
                          ("9 4 / 3 2 / logb", (2, 1)), ("4 9 / 3 2 / logb", (-2, 1)), ("2 3 / 3 2 / logb", (-1, 1)),
                          ("1 7 logb", (0, 1)), ("2 3000 ^ 8 logb", (1000, 1)), ("6 36 logb", (1, 2)),
                          ("2 77 ^ 3 77 ^ / 2 21 ^ 3 21 ^ / logb", (11, 3))] {
            assert_eq!(eval_rpn(expr, 64), Enclosure::Exact(Rational::from(v)), "{}", expr);
        }
        // same heights, yet no rational exponent
        for expr in ["3 2 / 3 logb", "2 3 / 3 logb", "12 18 logb", "3 2 logb"] {
            assert!(matches!(eval_rpn(expr, 64), Enclosure::Interval(..)), "{}", expr);
        }
        let Enclosure::Interval(lo, hi) = eval_rpn("2 log", 64) else { panic!() };
        assert!(lo > Rational::from((693147, 1000000)) && hi < Rational::from((693148, 1000000)));
        let Enclosure::Interval(lo, hi) = eval_rpn("e 2 logb", 64) else { panic!() };
        assert!(lo > Rational::from((144269, 100000)) && hi < Rational::from((144270, 100000)));
        let Enclosure::Interval(lo, hi) = eval_rpn("phi log", 64) else { panic!() };
        assert!(lo > Rational::from((48121, 100000)) && hi < Rational::from((48122, 100000)));
    }

    #[test]
    fn aggregators_and_sequences() {
        exact("1 10 seq sum", "55", "1");
        exact("1 5 seq prod", "120", "1");
        exact("1 10 seq lcm", "2520", "1");
    }

    #[test]
    fn number_theory_tokens() {
        exact("20 !", "2432902008176640000", "1");
        exact("10 #", "210", "1");
        exact("5 p", "11", "1");
        exact("10 np", "11", "1");
        exact("10 pp", "7", "1");
        exact("100 fib", "354224848179261915075", "1");
        exact("49 sqrt", "7", "1");
    }

    #[test]
    fn irrationals_are_approximated_to_precision() {
        close_to_sqrt2("2 sqrt");
        close_to_sqrt2("sqrt2");
        close_to_sqrt2("2 0.5 ^");
        let (n, d) = parse_rpn("pi", 64);
        let pi = Rational::from((n, d));
        assert!(pi > Rational::from((314159u32, 100000u32)) && pi < Rational::from((314160u32, 100000u32)));
    }

    #[test]
    fn scientific_notation_is_exact() {
        exact("1e-3", "1", "1000");
        exact("1.5e3", "1500", "1");
        exact("-2.5E-1", "-1", "4");
    }

    #[test]
    fn intervals_enclose_the_value() {
        let Enclosure::Interval(lo, hi) = eval_rpn("pi", 64) else { panic!() };
        let pi = Rational::from((Integer::from_str_radix("3243f6a8885a308d313198a2e037", 16).unwrap(), Integer::from(1) << 108u32));
        assert!(lo < pi && pi < hi && Rational::from(&hi - &lo) < Rational::from((1u32, Integer::from(1) << 60u32)));
        let Enclosure::Interval(lo, hi) = eval_rpn("2 sqrt pi * pi /", 64) else { panic!() };
        assert!(Rational::from(&lo * &lo) < 2 && Rational::from(&hi * &hi) > 2);
        let Enclosure::Interval(lo, hi) = eval_rpn("2 sqrt 3 sqrt + 2 sqrt 3 sqrt - *", 64) else { panic!() };
        assert!(lo < -1 && hi > -1);
        let Enclosure::Interval(lo, hi) = eval_rpn("pi pi -", 64) else { panic!() };
        assert!(lo < 0 && hi > 0);
        assert_eq!(eval_rpn("1 pi pi - /", 64), Enclosure::Unknown);
        assert_eq!(eval_rpn("pi 0 *", 64), Enclosure::Exact(Rational::new()));
    }

    #[test]
    fn quadratic_surds_stay_exact() {
        let q = |a: (i32, i32), b: (i32, i32), d: u32| Enclosure::Quadratic(Rational::from(a), Rational::from(b), Integer::from(d));
        let ex = |n: i32| Enclosure::Exact(Rational::from(n));
        assert_eq!(eval_rpn("phi", 64), q((1, 2), (1, 2), 5));
        assert_eq!(eval_rpn("8 sqrt", 64), q((0, 1), (2, 1), 2));
        assert_eq!(eval_rpn("3 4 / sqrt", 64), q((0, 1), (1, 2), 3));
        assert_eq!(eval_rpn("2 0.5 ^", 64), q((0, 1), (1, 1), 2));
        for (expr, v) in [("2 sqrt 2 sqrt *", 2), ("2 sqrt 8 sqrt *", 4), ("phi 2 ^ phi - 1 -", 0),
                          ("2 sqrt 2 ^", 2), ("sqrt2 inv 2 sqrt * ", 1), ("1 2 sqrt + 1 2 sqrt - *", -1)] {
            assert_eq!(eval_rpn(expr, 64), ex(v), "{}", expr);
        }
        // a different surd leaves Q(√d): enclosed instead
        assert!(matches!(eval_rpn("2 sqrt 3 sqrt +", 64), Enclosure::Interval(..)));
    }

    #[test]
    fn legacy_integer_entry_point() {
        assert_eq!(_parse_rpn("4729494"), 4729494);
        assert_eq!(_parse_rpn("2 61 ^ 1 -"), Integer::from(2305843009213693951u64));
    }
}
