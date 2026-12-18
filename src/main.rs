mod exact;
mod rpn;

use crate::exact::{pell_rows, MobiusCf, QuadraticCf};
use crate::rpn::{_parse_rpn, enclose, eval_rpn, exact_quotient_abs, Enclosure};

use std::io::{self, BufWriter, StdoutLock, Write};
use std::ops::{Add, Sub, Div, Mul, SubAssign, Neg};
use clap::Parser;
use rug::{Assign, Complete, Integer, Rational};

/// Egyptian Fractions

#[derive(Parser, Debug)]
#[clap(author, version, about, long_about = None)]
#[command(arg_required_else_help(true))]
struct Args {
    /// Reverse merge strategy
    #[clap(short, long, value_parser, default_value_t = false)]
    reverse: bool,

    /// Extra O(n^2) merge step possibly reducing number of terms
    #[clap(short, long, value_parser, default_value_t = false)]
    merge: bool,

    /// Output minimal number of raw quadruplets (aka symbolic sums)
    #[clap(long, value_parser, default_value_t = false)]
    raw: bool,

    /// Output raw quadruplets bisected according to --limit
    #[clap(long, value_parser, default_value_t = false)]
    bisect: bool,

    /// Split long symbolic sums greedily (largest unit fraction first) instead of symmetrically
    #[clap(short, long, value_parser, default_value_t = false)]
    greedy: bool,

    /// No output
    #[clap(short, long, value_parser, default_value_t = false)]
    silent: bool,

    /// Print integers in hexadecimal (decimal conversion dominates large outputs)
    #[clap(short = 'x', long, value_parser, default_value_t = false)]
    hex: bool,

    /// Batch mode (expects numerator and denominator on each line of stdin)
    #[clap(long, value_parser, default_value_t = false)]
    batch: bool,

    #[clap(value_parser, default_value_t = String::from("1"))]
    numerator: String,

    #[clap(value_parser, default_value_t = String::from("1"))]
    denominator: String,

    /// Maximum number of terms for breaking large symbolic sums (`inf`: no bisection)
    #[clap(short, long, value_parser = parse_limit, default_value_t = 8)]
    limit: usize,

    /// Irrational input: interval evaluation at this many bits, output what settles
    /// (with --tuples: the cap of its doubling)
    #[clap(short, long, value_parser)]
    precision: Option<u32>,

    /// Irrational input: output N tuples, exact for quadratic irrationals, else doubling the
    /// precision from 64 bits up to max(4096, 64·N) [default: 32 unless -p is given]
    #[clap(short = 't', long, value_parser)]
    tuples: Option<usize>,

    /// Pell equation mode: output (q, p, norm) for sqrt(D)/1 input
    /// Finds solutions to p² - D·q² = ±1
    #[clap(long, value_parser, default_value_t = false)]
    pell: bool,

    /// Divisor-residue descent: fewer terms, much larger denominators (experimental, doc/divisor-descent.md)
    #[clap(long, value_parser, default_value_t = false)]
    descent: bool,
}

fn parse_limit(s: &str) -> Result<usize, String> {
    match s {
        "inf" => Ok(usize::MAX),
        _ => match s.parse() {
            Ok(0) => Err("must be at least 1".into()),
            r => r.map_err(|e| format!("{e} (expected a number or `inf`)")),
        },
    }
}

fn merge(eg: &Vec<(Integer, Integer, Integer, Integer)>) -> Vec<(Integer, Integer, Integer, Integer)> {
    let mut i = 0_usize;
    let mut ret = vec![];
    while i < eg.len() {
        let mut q = Rational::from((eg[i].0.clone(), eg[i].1.clone()));
        let (mut ones_i, mut ones_q) = (i, q.clone());
        for j in (i + 1)..eg.len() {
            let p = &eg[j];
            q += Rational::from((p.0.clone(), p.1.clone()));
            if q.numer() == &Integer::from(1) {
                (ones_i, ones_q) = (j, q.clone());
            }
        }
        let (j, q) = (ones_i, ones_q);
        //println!("{:?} {:?} {:?}", ones, x, y);
        let (x, y) = q.into_numer_denom();
        ret.push((x, y, Integer::from(0), Integer::from(0)));
        i = j + 1;
    }
    ret
}

/// Compute CF quotients via single GCD pass: O(log p) instead of O(log² p)
fn cf_quotients(mut a: Integer, mut b: Integer) -> Vec<Integer> {
    let mut quotients = vec![];
    while !b.is_zero() {
        let (q, r) = a.div_rem(b.clone());
        quotients.push(q);
        a = b;
        b = r;
    }
    quotients
}

/// Build convergent denominators from CF quotients
fn convergent_denominators(cf: &[Integer]) -> Vec<Integer> {
    if cf.is_empty() {
        return vec![Integer::from(1)];
    }
    let mut qs = vec![Integer::from(1)];
    if cf.len() > 1 {
        qs.push(cf[1].clone());
    }
    for i in 2..cf.len() {
        let next = cf[i].clone() * &qs[qs.len() - 1] + &qs[qs.len() - 2];
        qs.push(next);
    }
    qs
}

/// ModInv-based computation, kept as the reference form of the paper; the CF pass below is 3-8x faster
#[allow(dead_code)]
fn as_egyptian_fraction_symbolic_modinv(x0: &Integer, y0: &Integer, _expand: bool, ret: &mut Vec<(Integer, Integer, Integer, Integer)>) {
    let gcd = x0.clone().gcd(&y0);
    let mut x = x0.clone().div(&gcd);
    let mut y = y0.clone().div(&gcd);
    if x.ge(&y) {
        ret.push((x.clone().div(&y), 0.into(), 0.into(), 0.into()));
        x.sub_assign(x.clone().div(&y).mul(&y));
    }
    while x.gt(&Integer::from(0)) && y.gt(&Integer::from(1)) {
        let v = x.clone().neg().invert(&y).unwrap();
        let t;
        (t, x) = x.clone().div_rem((x.clone() * &v + 1) / &y);
        y -= v.clone() * &t;
        ret.push((y.clone(), v, 1.into(), t));
    }
    if !x.is_zero() {
        ret.push((y, Integer::from(1), Integer::from(0), Integer::from(0)));
    }
}

/// Single Euclid pass plus the CF-Egypt bijection: one division per quotient instead of one
/// modular inverse per tuple. Tuples come out in CF order (smallest denominators first).
fn as_egyptian_fraction_symbolic_cf(x0: &Integer, y0: &Integer, _expand: bool, ret: &mut Vec<(Integer, Integer, Integer, Integer)>) {
    let gcd = x0.clone().gcd(&y0);
    let mut x = x0.clone().div(&gcd);
    let y = y0.clone().div(&gcd);

    // Handle integer part
    if x.ge(&y) {
        ret.push((x.clone().div(&y), 0.into(), 0.into(), 0.into()));
        x.sub_assign(x.clone().div(&y).mul(&y));
    }

    if x.is_zero() {
        return;
    }

    // Get CF quotients in single pass
    let cf = cf_quotients(x.clone(), y.clone());
    // n = number of partial quotients (CF length excluding leading 0)
    let n = cf.len() - 1;

    if n == 0 {
        // CF = [0], meaning x = 0 (should have returned earlier)
        return;
    }

    if n == 1 {
        // CF = [0; a_1], meaning x/y = 1/y → unit fraction
        // Raw tuple (1, y-1, 1, 1): T = 1/((1)(1+y-1)) = 1/y
        ret.push((Integer::from(1), y.clone() - 1, Integer::from(1), Integer::from(1)));
        return;
    }

    // Build convergent denominators
    let qs = convergent_denominators(&cf);
    let num_tuples = (n + 1) / 2;

    // Apply CF-Egypt bijection formula (0-based indexing)
    // Formula: u_k = q_{2k-2}, v_k = q_{2k-1}, j_k = a_{2k}
    // In 0-based: u = qs[2k-2], v = qs[2k-1], j = cf[2k] (since cf[i] = a_i)
    for k in 1..=num_tuples {
        if k < num_tuples || n % 2 == 0 {
            // Regular case: (q_{2k-2}, q_{2k-1}, 1, a_{2k})
            let u = qs[2 * k - 2].clone();
            let v = qs[2 * k - 1].clone();
            let j = cf[2 * k].clone();  // a_{2k} = cf[2k] in 0-based
            ret.push((u, v, Integer::from(1), j));
        } else {
            // Last tuple, odd CF: (q_{n-1}, q_n - q_{n-1}, 1, 1)
            let u = qs[n - 1].clone();
            let v = qs[n].clone() - &qs[n - 1];
            ret.push((u, v, Integer::from(1), Integer::from(1)));
        }
    }
}

/// Rational entry point: CF pass, then the fractional tuples reversed to keep the
/// largest-first order of the modinv version (raw output and split order depend on it)
fn as_egyptian_fraction_symbolic(x0: &Integer, y0: &Integer, expand: bool, ret: &mut Vec<(Integer, Integer, Integer, Integer)>) {
    let start = ret.len();
    as_egyptian_fraction_symbolic_cf(x0, y0, expand, ret);
    let is_integer_part = ret.len() > start && ret[start].1.is_zero() && ret[start].3.is_zero();
    ret[start + usize::from(is_integer_part)..].reverse();
}

fn expand(eg: &Vec<(Integer, Integer, Integer, Integer)>) -> Vec<(Integer, Integer, Integer, Integer)> {
    let mut ret = vec![];
    for (b,v,i,j) in eg.iter() {
        if v.is_zero() && i.is_zero() && j.is_zero() {
            ret.push((b.clone(), Integer::from(1), Integer::from(0), Integer::from(0)));
        } else {
            for k in i.to_usize().unwrap()..j.to_usize().unwrap() + 1 {
                ret.push((
                    Integer::from(1),
                    b.clone().sub(v).add(v.clone().mul(&k))
                        .mul(b.add(v.clone().mul(k.clone()))),
                    Integer::from(0),
                    Integer::from(0)
                ));
            }
        }
    }
    ret
}

fn as_egyptian_fraction(a:&Integer, b:&Integer, args: &Args)->Vec<(Integer, Integer,Integer,Integer)> {
    if args.descent {
        return as_egyptian_fraction_descent(a, b, args);
    }
    let mut res = vec![];
    as_egyptian_fraction_symbolic(
        &a,
        &b,
        args.reverse, &mut res);
    let limit = args.limit;
    if !args.raw {
        res = halve_symbolic_sums(&res, limit, args.greedy);
        res = expand(&res);
        res.sort_by(|x, y| { x.1.cmp(&y.1)});
        if args.merge {
            if !args.reverse {
                res.reverse();
            }
            res = merge(&res);
        }
        res = fix_duplicates(&res);
    } else {
        if args.bisect {
            let split = halve_symbolic_sums(&res, limit, args.greedy);
            // unsplit CF tuples cannot share a term
            res = if split != res { fix_duplicates_raw(&split, limit) } else { split };
        }
    }
    res
}

/// Divisors t = d·e of M = p_k#·c with d | p_k# and e in {1, c}, ascending
fn descent_divisors(k: usize, c: &Integer) -> (Integer, Vec<Integer>) {
    let mut gens: Vec<Integer> = (2u32..).filter(|n| (2..*n).take_while(|d| d * d <= *n).all(|d| n % d != 0))
        .take(k).map(Integer::from).collect();
    if *c > 1 {
        gens.push(c.clone());
    }
    let mut divisors = vec![Integer::from(1)];
    for g in &gens {
        let more: Vec<Integer> = divisors.iter().map(|d| Integer::from(d * g)).collect();
        divisors.extend(more);
    }
    divisors.sort();
    (divisors.last().unwrap().clone(), divisors)
}

/// Remainder denominators double in bit length per term; past this the input is too large for the descent
const DESCENT_MAX_BITS: u64 = 1 << 24;

/// Divisor-residue descent after "Short Egyptian fractions" (OpenAI, 2026,
/// https://github.com/openai/math/blob/main/preprints/Short-Egyptian-fractions-September-25-2026/Short-Egyptian-fractions-September-25-2026.pdf):
/// for t | M, u/(MQ) = 1/((M/t)z) + h/(zMQ), z = ceil(Qt/u), h = (-Qt) mod u; each step takes the t
/// with the smallest h (ties: smaller t, i.e. smaller remainder denominator) whose term is unused.
/// M = lcm(p_K#, b) gives Q = 1 without factoring b; K = bits(a)/3 within [4, 16] (doc/divisor-descent.md)
fn as_egyptian_fraction_descent(a: &Integer, b: &Integer, args: &Args) -> Vec<(Integer, Integer, Integer, Integer)> {
    let g = a.clone().gcd(b);
    let (mut a, b) = (a.clone() / &g, b.clone() / &g);
    let mut res = vec![];
    if a >= b {
        res.push((a.clone() / &b, Integer::from(1), Integer::from(0), Integer::from(0)));
        a %= &b;
    }
    let k = (a.significant_bits() as usize).div_ceil(3).clamp(4, 16);
    let (pk, _) = descent_divisors(k, &Integer::from(1));
    let c = b.clone() / b.clone().gcd(&pk);
    let (m, divisors) = descent_divisors(k, &c);
    let (mut u, mut q) = (a * (m.clone() / &b), Integer::from(1));
    let mut seen = std::collections::HashSet::new();
    let mut tmp = Integer::new();
    while !u.is_zero() {
        let qm = q.clone() % &u;
        let h_of = |t: &Integer, r: &mut Integer| {
            r.assign(&qm * t);
            *r %= &u;
            if !r.is_zero() {
                *r = u.clone() - &*r;
            }
        };
        // allocation-free scan for the smallest h: r = Qt mod u is 0 there, or else the largest r
        let (mut best_r, mut order) = (Integer::from(-1), vec![]);
        for (i, t) in divisors.iter().enumerate() {
            tmp.assign(&qm * t);
            tmp %= &u;
            let better = if best_r.is_zero() { false } else { tmp.is_zero() || tmp > best_r };
            if better {
                best_r.assign(&tmp);
                order.clear();
            }
            if better || tmp == best_r {
                order.push(i);
            }
        }
        let try_order = |order: &[usize]| order.iter().find_map(|&i| {
            let t = &divisors[i];
            let mut h = Integer::new();
            h_of(t, &mut h);
            let z = (q.clone() * t + &h) / &u;
            let d = m.clone() / t * &z;
            (!seen.contains(&d)).then(|| (d, z, h))
        });
        // collisions are rare: sort all residues only if every smallest-h term is already used
        let step = try_order(&order).or_else(|| {
            let hs: Vec<Integer> = divisors.iter().map(|t| { let mut h = Integer::new(); h_of(t, &mut h); h }).collect();
            let mut rest: Vec<usize> = (0..divisors.len()).collect();
            rest.sort_by(|&i, &j| hs[i].cmp(&hs[j]).then(i.cmp(&j)));
            try_order(&rest)
        });
        let Some((d, z, h)) = step else {
            eprintln!("Error: --descent found no unused divisor term");
            std::process::exit(2);
        };
        // bit-length sum bounds the product within 2 bits; each factor stays below 2^32 bits
        let bits = [&z, &m, &q].iter().map(|x| u64::from(x.significant_bits())).sum::<u64>();
        if !h.is_zero() && bits > DESCENT_MAX_BITS {
            eprintln!("Error: --descent denominators exceed 2^24 bits, input too large");
            std::process::exit(2);
        }
        res.push((Integer::from(1), d.clone(), Integer::from(0), Integer::from(0)));
        seen.insert(d);
        (u, q) = (h, q * z);
    }
    res.sort_by(|x, y| x.1.cmp(&y.1));
    if args.raw {
        // a unit fraction 1/d is the one-term tuple (1, d-1, 1, 1), an integer n is (n, 0, 0, 0)
        res = res.into_iter().map(|(n, d, _, _)| if d == 1 {
            (n, Integer::new(), Integer::new(), Integer::new())
        } else {
            (n, d - 1u32, Integer::from(1), Integer::from(1))
        }).collect();
    }
    res
}

/// Egyptian fraction for irrationals: the settled CF tuples, sorted by fraction size
fn as_egyptian_fraction_irrational(s: &Settled, args: &Args) -> Vec<(Integer, Integer, Integer, Integer)> {
    if args.descent {
        let (a, b) = s.value.clone().into_numer_denom();
        return as_egyptian_fraction_descent(&a, &b, args);
    }
    // integer part first, then CF order, which is already largest first
    let mut res = s.tuples.clone();

    let limit = args.limit;
    if !args.raw {
        res = halve_symbolic_sums(&res, limit, args.greedy);
        res = expand(&res);
        res.sort_by(|x, y| { x.1.cmp(&y.1)});  // expanded: sort by denominator
        if args.merge {
            if !args.reverse {
                res.reverse();
            }
            res = merge(&res);
        }
        res = fix_duplicates(&res);
    } else {
        if args.bisect {
            let split = halve_symbolic_sums(&res, limit, args.greedy);
            // unsplit CF tuples cannot share a term
            res = if split != res { fix_duplicates_raw(&split, limit) } else { split };
        }
    }
    res
}

/// Replace every run of n equal terms by the expansion of n times that term until no run is left
fn fix_duplicates(eg: &Vec<(Integer, Integer, Integer, Integer)>)
    -> Vec<(Integer, Integer, Integer, Integer)> {
    let mut eg = eg.clone();
    loop {
        eg.sort_by(|x, y| { y.1.cmp(&x.1)});
        let mut run = None;
        let mut i = 0;
        while i < eg.len() {
            let mut j = i + 1;
            while j < eg.len() && eg[j] == eg[i] {
                j += 1;
            }
            if j - i > 1 {
                run = Some((i, j));
                break;
            }
            i = j;
        }
        let Some((i, j)) = run else { break };
        let mut new = vec![];
        as_egyptian_fraction_symbolic(&Integer::from(j - i), &eg[i].1, false, &mut new);
        eg.splice(i..j, expand(&new));
    }
    eg.sort_by(|x, y| { x.1.cmp(&y.1)});
    eg
}

/// `fix_duplicates` on raw tuples: the same terms, each duplicate cut out of its tuples in place
/// and its n/d sum put at the first occurrence, chunked to `limit` terms per tuple
fn fix_duplicates_raw(eg: &[(Integer, Integer, Integer, Integer)], limit: usize)
    -> Vec<(Integer, Integer, Integer, Integer)> {
    let mut eg = eg.to_vec();
    loop {
        let mut where_: std::collections::HashMap<Integer, Vec<(usize, usize)>> = Default::default();
        for (t, (u, v, i, j)) in eg.iter().enumerate() {
            if v.is_zero() && j.is_zero() {
                continue;
            }
            for k in i.to_usize().unwrap()..=j.to_usize().unwrap() {
                let d = Integer::from(v * (k - 1)) + u;
                where_.entry(d * (Integer::from(v * k) + u)).or_default().push((t, k));
            }
        }
        // largest duplicate first, as in fix_duplicates
        let Some((d, occ)) = where_.into_iter().filter(|(_, o)| o.len() > 1).max_by(|x, y| x.0.cmp(&y.0))
            else { break };
        let mut sum = vec![];
        as_egyptian_fraction_symbolic(&Integer::from(occ.len()), &d, false, &mut sum);
        let mut new = vec![];
        for (t, (u, v, i, j)) in eg.into_iter().enumerate() {
            let cuts: Vec<usize> = occ.iter().filter(|o| o.0 == t).map(|o| o.1).collect();
            if cuts.is_empty() {
                new.push((u, v, i, j));
                continue;
            }
            let (k, j) = (cuts[0], j.to_usize().unwrap());
            if k > i {
                new.push((u.clone(), v.clone(), i, Integer::from(k - 1)));
            }
            if t == occ[0].0 {
                for (su, sv, si, sj) in sum.drain(..) {
                    if sv.is_zero() && sj.is_zero() {
                        new.push((su, sv, si, sj));
                        continue;
                    }
                    let (mut a, sj) = (si.to_usize().unwrap(), sj.to_usize().unwrap());
                    while a <= sj {
                        let b = sj.min(a.saturating_add(limit - 1));
                        new.push((su.clone(), sv.clone(), Integer::from(a), Integer::from(b)));
                        a = b + 1;
                    }
                }
            }
            if k < j {
                new.push((u, v, Integer::from(k + 1), Integer::from(j)));
            }
        }
        eg = new;
    }
    eg
}

fn calculate_raw_sum(u:&Integer, v:&Integer, i:&Integer, j:&Integer) -> (Integer, Integer) {
    let num = Integer::from(1).sub(i).add(j);
    let den = u.clone().sub(v).add(v.clone().mul(i)).mul(u.add(v.mul(j)).complete());
    let gcd = num.clone().gcd(&den);
    (num.div(&gcd), den.div(&gcd))
}

/// Replace every tuple of more than `limit` terms, in place, by the tuples of a split of its sum
fn halve_symbolic_sums(a: &Vec<(Integer, Integer, Integer, Integer)>, limit: usize, greedy: bool)
    -> Vec<(Integer, Integer, Integer, Integer)>
{
    let unit = |d: Integer| (Integer::from(1), d - 1u32, Integer::from(1), Integer::from(1));
    // reversed, so that popping yields input order
    let mut stack: Vec<_> = a.iter().rev().cloned().collect();
    let mut ret = vec![];
    let limit = Integer::from(limit);
    let two = Integer::from(2);
    while let Some((u, v, i, j)) = stack.pop() {
        let term_count = j.clone().sub(&i).add(&Integer::from(1));
        if term_count.le(&limit) {
            ret.push((u, v, i, j));
            continue;
        }
        let (a, b) = calculate_raw_sum(&u, &v, &i, &j);
        let mut parts = vec![];
        if greedy {
            // largest unit fraction 1/d <= a/b; remainder numerator is < a, so this terminates
            let d = (b.clone() + &a - 1u32) / &a;
            parts.push(unit(d.clone()));
            let num = a * &d - &b;
            if !num.is_zero() {
                as_egyptian_fraction_symbolic(&num, &(b * &d), false, &mut parts);
            }
        } else if a == 2u32 {
            // halving 2/b would give 0/b + 2/b; b is odd, so split it into two unit fractions
            let d = (b.clone() + 1u32) / &two;
            parts.push(unit(d.clone()));
            parts.push(unit(b * d));
        } else {
            let a1 = if a.is_odd() { (a.clone() - 1u32) / &two } else { a.clone() / &two - 1u32 };
            let a2 = a - &a1;
            as_egyptian_fraction_symbolic(&a1, &b, false, &mut parts);
            as_egyptian_fraction_symbolic(&a2, &b, false, &mut parts);
        }
        stack.extend(parts.into_iter().rev());
    }
    ret
}
fn abs_bounds(e: &Enclosure) -> Option<(Rational, Rational)> {
    let (lo, hi) = match e {
        Enclosure::Exact(r) => (r.clone(), r.clone()),
        Enclosure::Interval(lo, hi) => (lo.clone(), hi.clone()),
        Enclosure::Quadratic(..) | Enclosure::MobiusE(..) | Enclosure::Unknown => return None,
    };
    Some(if lo >= 0 {
        (lo, hi)
    } else if hi <= 0 {
        (-hi, -lo)
    } else {
        let top = if Rational::from(-&lo) > hi { -lo } else { hi };
        (Rational::new(), top)
    })
}

/// |numerator| / |denominator| of the two RPN expressions, as an exact value or an enclosure
/// With `exact`, a quadratic quotient stays exact; otherwise it is enclosed at `precision`
fn eval_input(num_str: &str, den_str: &str, precision: u32, exact: bool) -> Enclosure {
    let (n, d) = (eval_rpn(num_str, precision), eval_rpn(den_str, precision));
    if matches!(&d, Enclosure::Exact(r) if r.is_zero()) {
        eprintln!("Error: denominator evaluates to zero");
        std::process::exit(2);
    }
    if exact {
        if let Some(q) = exact_quotient_abs(&n, &d) {
            return q;
        }
    }
    let (n, d) = (enclose(n, precision), enclose(d, precision));
    let (Some((nl, nh)), Some((dl, dh))) = (abs_bounds(&n), abs_bounds(&d)) else {
        return Enclosure::Unknown;
    };
    if dl.is_zero() {
        return Enclosure::Unknown;
    }
    let (lo, hi) = (nl / dh, nh / dl);
    if lo == hi { Enclosure::Exact(lo) } else { Enclosure::Interval(lo, hi) }
}

/// Tuples of the CF prefix shared by every value in an enclosure
#[derive(Clone, Debug)]
struct Settled {
    /// integer part, `complete` regular tuples, then possibly one partial tuple
    tuples: Vec<(Integer, Integer, Integer, Integer)>,
    complete: usize,
    /// exact sum of `tuples` (a lower bound of the input)
    value: Rational,
    precision: u32,
}

/// Lockstep Euclid on both ends of [lo, hi]. A term is settled when both ends agree on it and
/// neither ends there; the reals with a given CF prefix form an interval, so the whole enclosure
/// shares it. The next term lies between the ends' values, so an even one still settles
/// min(a_lo, a_hi) unit fractions of its tuple.
fn settle(lo: &Rational, hi: &Rational, precision: u32, max_tuples: Option<usize>) -> Settled {
    let (mut a, mut b) = lo.clone().into_numer_denom();
    let (mut c, mut d) = hi.clone().into_numer_denom();
    let mut cf: Vec<Integer> = vec![];
    let partial = loop {
        // --tuples N: stop once a_0..a_{2N} are settled
        if max_tuples.is_some_and(|n| cf.len() > 2 * n) {
            break Integer::new();
        }
        let (q1, r1) = a.div_rem_floor(b.clone());
        let (q2, r2) = c.div_rem_floor(d.clone());
        if q1 != q2 {
            break q1.min(q2);
        }
        if r1.is_zero() || r2.is_zero() {
            break q1;
        }
        cf.push(q1);
        (a, b, c, d) = (b, r1, d, r2);
    };
    settled_from_cf(cf, partial, precision)
}

/// Tuples of a settled CF prefix a_0..a_{m-1}, plus a partial run of `partial` > 0 terms of a_m
fn settled_from_cf(cf: Vec<Integer>, partial: Integer, precision: u32) -> Settled {
    let mut tuples = vec![];
    if let Some(a0) = cf.first() {
        if *a0 > 0 {
            tuples.push((a0.clone(), Integer::new(), Integer::new(), Integer::new()));
        }
    }
    let m = cf.len();
    let (mut hs, mut qs): (Vec<Integer>, Vec<Integer>) = (vec![], vec![]);
    for i in 0..m {
        let (h, q) = match i {
            0 => (cf[0].clone(), Integer::from(1)),
            1 => (Integer::from(&cf[1] * &hs[0]) + 1u32, cf[1].clone()),
            _ => (Integer::from(&cf[i] * &hs[i - 1]) + &hs[i - 2], Integer::from(&cf[i] * &qs[i - 1]) + &qs[i - 2]),
        };
        hs.push(h);
        qs.push(q);
    }
    let mut complete = 0;
    for k in 1..=m / 2 {
        if 2 * k < m {
            tuples.push((qs[2 * k - 2].clone(), qs[2 * k - 1].clone(), Integer::from(1), cf[2 * k].clone()));
            complete += 1;
        }
    }
    // the tuples telescope to the last even convergent, or to a semiconvergent after a partial one
    let value = if m == 0 {
        Rational::new()
    } else if m >= 2 && m % 2 == 0 && partial > 0 {
        let h = Integer::from(&partial * &hs[m - 1]) + &hs[m - 2];
        let q = Integer::from(&partial * &qs[m - 1]) + &qs[m - 2];
        tuples.push((qs[m - 2].clone(), qs[m - 1].clone(), Integer::from(1), partial));
        Rational::from((h, q))
    } else {
        let e = 2 * complete;
        Rational::from((hs[e].clone(), qs[e].clone()))
    };
    Settled { tuples, complete, value, precision }
}

enum Input {
    Rational(Integer, Integer),
    Irrational(Settled),
}

const DEFAULT_TUPLES: usize = 32;

/// N tuples unless only -p is given
fn wanted_tuples(args: &Args) -> Option<usize> {
    args.tuples.or(if args.precision.is_some() { None } else { Some(DEFAULT_TUPLES) })
}

/// Exact input; quadratic irrationals exactly; others by intervals: at -p alone, or doubling
/// from 64 bits until N tuples settle, capped by -p or max(4096, 64·N)
fn resolve_input(num_str: &str, den_str: &str, args: &Args) -> Input {
    let n = wanted_tuples(args);
    let cap = args.precision.unwrap_or_else(|| n.map_or(0, |n| n.saturating_mul(64).clamp(4096, u32::MAX as usize) as u32));
    let mut prec = if n.is_some() { cap.min(64) } else { cap };
    loop {
        let s = match eval_input(num_str, den_str, prec, n.is_some()) {
            Enclosure::Exact(r) => {
                let (n, d) = r.into_numer_denom();
                return Input::Rational(n, d);
            }
            Enclosure::Quadratic(a, b, d) => {
                let cf = QuadraticCf::new(&a, &b, &d).take(2 * n.unwrap() + 1).collect();
                return Input::Irrational(settled_from_cf(cf, Integer::new(), 0));
            }
            Enclosure::MobiusE(m) => {
                let cf = MobiusCf::new(&m).take(2 * n.unwrap() + 1).collect();
                return Input::Irrational(settled_from_cf(cf, Integer::new(), 0));
            }
            Enclosure::Interval(lo, hi) => settle(&lo, &hi, prec, n),
            Enclosure::Unknown => Settled { tuples: vec![], complete: 0, value: Rational::new(), precision: prec },
        };
        match n {
            Some(n) if s.complete < n && prec < cap => prec = cap.min(prec.saturating_mul(2)),
            _ => return Input::Irrational(s),
        }
    }
}

/// Warn when fewer tuples settled than asked for; true if so
fn warn_unsettled(s: &Settled, args: &Args) -> bool {
    let wanted = wanted_tuples(args).unwrap_or(1);
    if s.complete >= wanted {
        return false;
    }
    eprintln!("# only {} of {} tuples settled at {} bits (raise -p; the value may be rational)", s.complete, wanted, s.precision);
    true
}

/// Decimal conversion is superlinear and dominates large outputs; hex is linear
fn fmt_int(i: &Integer, hex: bool) -> String {
    if hex { format!("{:x}", i) } else { i.to_string() }
}

/// A closed stdout (e.g. `egypt ... | head`) ends the run quietly instead of panicking
trait OrExit {
    fn or_exit(self);
}

impl OrExit for io::Result<()> {
    fn or_exit(self) {
        if let Err(e) = self {
            if e.kind() == io::ErrorKind::BrokenPipe {
                std::process::exit(0);
            }
            eprintln!("Error: {}", e);
            std::process::exit(1);
        }
    }
}

fn stdout_writer() -> BufWriter<StdoutLock<'static>> {
    BufWriter::with_capacity(1 << 20, io::stdout().lock())
}

fn main() {
    let args = Args::parse();

    if args.batch {
        let mut out = stdout_writer();
        for line in io::stdin().lines() {
            if let Ok(line) = line {
                let num_den = line.split("\t").take(2).collect::<Vec<&str>>();
                if num_den.len() < 2 {
                    writeln!(out, "expecting tab delimited numerator and denominator").or_exit();
                    continue;
                }

                let (num, den, fractions) = match resolve_input(num_den[0], num_den[1], &args) {
                    Input::Rational(num, den) => {
                        let f = as_egyptian_fraction(&num, &den, &args);
                        (num, den, f)
                    }
                    Input::Irrational(s) => {
                        warn_unsettled(&s, &args);
                        let (num, den) = s.value.clone().into_numer_denom();
                        (num, den, as_egyptian_fraction_irrational(&s, &args))
                    }
                };
                if !args.silent {
                    let hex = args.hex;
                    let mut gt0 = false;
                    write!(out, "{}\t{}\t", fmt_int(&num, hex), fmt_int(&den, hex)).or_exit();
                    for (i, (a, b, c, d)) in fractions.iter().enumerate() {
                        let is_natural = (args.raw && b.is_zero() && c.is_zero() && d.is_zero())
                            || (!args.raw && *b == Integer::from(1));
                        let term = if args.raw {
                            format!("{},{},{},{}", fmt_int(a, hex), fmt_int(b, hex), fmt_int(c, hex), fmt_int(d, hex))
                        } else {
                            fmt_int(b, hex)
                        };
                        if i == 0 && is_natural {
                            write!(out, "{}\t", fmt_int(a, hex)).or_exit();
                            gt0 = true;
                        } else if i == 0 {
                            write!(out, "0\t{}", term).or_exit();
                        } else if i == 1 && gt0 {
                            write!(out, "{}", term).or_exit();
                        } else {
                            write!(out, " {}", term).or_exit();
                        }
                    }
                    writeln!(out).or_exit();
                }
                // one line per input, so a coprocess feeding stdin sees each answer at once
                out.flush().or_exit();
            }
        }
    } else {
        // Pell mode: extract D from "D sqrt" pattern
        if args.pell {
            // Parse D from numerator (expecting "D sqrt" RPN)
            let d = extract_pell_d(&args.numerator);
            if d.is_none() {
                eprintln!("Error: --pell requires input like 'egypt \"D sqrt\" 1 --pell'");
                std::process::exit(2);
            }
            let d = d.unwrap();
            if d < 2 || d.is_perfect_square() {
                eprintln!("Error: --pell needs D > 1 that is not a perfect square");
                std::process::exit(2);
            }
            // exact CF of √D, no precision involved
            let pell_results = pell_rows(&d);

            if !args.silent {
                let mut out = io::stdout().lock();
                writeln!(out, "q\tp\tnorm").or_exit();
                let mut found_quasi = false;
                for (q, p, norm) in pell_results {
                    writeln!(out, "{}\t{}\t{}", fmt_int(&q, args.hex), fmt_int(&p, args.hex), fmt_int(&norm, args.hex)).or_exit();
                    if !found_quasi && norm == -1 {
                        eprintln!("# Quasi-solution (norm=-1): p={}, q={}", p, q);
                        found_quasi = true;
                    }
                    if norm == 1 {
                        eprintln!("# Fundamental solution (norm=1): p={}, q={}", p, q);
                    }
                }
            }
        } else {
            let input = resolve_input(&args.numerator, &args.denominator, &args);
            let mut short = false;
            let fractions = match &input {
                Input::Rational(num, den) => as_egyptian_fraction(num, den, &args),
                Input::Irrational(s) => {
                    short = warn_unsettled(s, &args);
                    as_egyptian_fraction_irrational(s, &args)
                }
            };
            if !args.silent {
                let (hex, mut out) = (args.hex, stdout_writer());
                for (a, b, c, d) in fractions.iter() {
                    if args.raw {
                        writeln!(out, "{}\t{}\t{}\t{}", fmt_int(a, hex), fmt_int(b, hex), fmt_int(c, hex), fmt_int(d, hex)).or_exit();
                    } else {
                        writeln!(out, "{}\t{}", fmt_int(a, hex), fmt_int(b, hex)).or_exit();
                    }
                }
                out.flush().or_exit();
            }
            if short {
                std::process::exit(1);
            }
        }
    }
}

/// Extract D from "D sqrt" RPN pattern for Pell mode
fn extract_pell_d(s: &str) -> Option<Integer> {
    let parts: Vec<&str> = s.trim().split_whitespace().collect();
    if parts.len() >= 2 && parts.last() == Some(&"sqrt") {
        // Try to parse the number before "sqrt"
        let num_str = parts[..parts.len()-1].join(" ");
        Some(_parse_rpn(&num_str))
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rug::ops::Pow;
    use std::collections::HashSet;

    /// Expansion must sum exactly to the input and use each unit fraction once
    fn check(cli: &[&str]) {
        let args = Args::parse_from(std::iter::once("egypt").chain(cli.iter().copied()));
        let (num, den, fractions) = match resolve_input(&args.numerator, &args.denominator, &args) {
            Input::Rational(num, den) => {
                let f = as_egyptian_fraction(&num, &den, &args);
                (num, den, f)
            }
            Input::Irrational(s) => {
                let (num, den) = s.value.clone().into_numer_denom();
                (num, den, as_egyptian_fraction_irrational(&s, &args))
            }
        };
        let mut sum = Rational::new();
        let mut seen = HashSet::new();
        for (a, b, _, _) in &fractions {
            sum += Rational::from((a.clone(), b.clone()));
            if *a == 1 {
                assert!(seen.insert(b.clone()), "duplicate 1/{} in {:?}", b, cli);
            }
        }
        assert_eq!(sum, Rational::from((num, den)), "{:?}", cli);
    }

    #[test]
    fn expansions_sum_to_input_with_distinct_terms() {
        let inputs = [
            ("7", "19"), ("2023", "2024"), ("999999", "1000000"), ("58", "3511471"),
            ("5", "3"), ("2 107 ^ 1 -", "2 127 ^ 1 -"), ("1 3 /", "0.7"), ("49 sqrt", "11"),
            // at -l 2 the duplicate 1/37 expands to 1/19 + 1/703 and 1/19 is itself a repeat
            ("24285564808518", "223702468834263"),
        ];
        let modes: [&[&str]; 5] = [&[], &["-g"], &["-m"], &["-m", "-r"], &["--descent"]];
        for (a, b) in inputs {
            for limit in ["1", "2", "8"] {
                for mode in modes {
                    let mut cli = vec!["-l", limit, a, b];
                    cli.extend_from_slice(mode);
                    check(&cli);
                }
            }
        }
    }

    #[test]
    fn raw_bisect_expands_to_unit_output() {
        let inputs = [
            ("1111 p", "2222 p"), ("7", "19"), ("2023", "2024"), ("999999", "1000000"), ("58", "3511471"),
            ("5", "3"), ("2 107 ^ 1 -", "2 127 ^ 1 -"), ("24285564808518", "223702468834263"),
        ];
        for (a, b) in inputs {
            for limit in ["1", "2", "3", "8"] {
                for greedy in [false, true] {
                    let mut cli = vec!["-l", limit, a, b];
                    if greedy { cli.push("-g"); }
                    let parse = |c: &[&str]| Args::parse_from(std::iter::once("egypt").chain(c.iter().copied()));
                    let args = parse(&cli);
                    let Input::Rational(num, den) = resolve_input(a, b, &args) else { panic!("{:?}", cli) };
                    let units = as_egyptian_fraction(&num, &den, &args);
                    cli.extend(["--raw", "--bisect"]);
                    let raw = as_egyptian_fraction(&num, &den, &parse(&cli));
                    let lim = limit.parse::<usize>().unwrap();
                    assert!(raw.iter().all(|t| t.2 == 0 || t.3.clone() - &t.2 < lim), "{:?}", cli);
                    let mut got = expand(&raw);
                    got.sort_by(|x, y| x.1.cmp(&y.1));
                    assert_eq!(got, units, "{:?}", cli);
                }
            }
        }
    }

    #[test]
    fn bisect_at_limit_one_gives_single_term_tuples() {
        for (a, b) in [("7", "19"), ("2023", "2024"), ("58", "3511471"), ("5", "3"), ("49 sqrt", "11")] {
            for greedy in [false, true] {
                let mut cli = vec!["--raw", "--bisect", "-l", "1", a, b];
                if greedy { cli.push("-g"); }
                let args = Args::parse_from(std::iter::once("egypt").chain(cli.iter().copied()));
                let Input::Rational(num, den) = resolve_input(&args.numerator, &args.denominator, &args)
                    else { panic!("{:?}", cli) };
                let mut sum = Rational::new();
                for (u, v, i, j) in as_egyptian_fraction(&num, &den, &args) {
                    if v.is_zero() && j.is_zero() {
                        sum += u;
                    } else {
                        assert!(i == 1 && j == 1, "({u}, {v}, {i}, {j}) in {:?}", cli);
                        let (n, d) = calculate_raw_sum(&u, &v, &i, &j);
                        sum += Rational::from((n, d));
                    }
                }
                assert_eq!(sum, Rational::from((num, den)), "{:?}", cli);
            }
        }
        assert!(Args::try_parse_from(["egypt", "-l", "0", "1", "2"]).is_err());
    }

    #[test]
    fn big_literals_parse_exactly() {
        let e = eval_input("162259276829213363391578010288127", "170141183460469231731687303715884105727", 64, true);
        let Enclosure::Exact(r) = e else { panic!("{:?}", e) };
        assert_eq!(*r.numer(), Integer::from(2u32).pow(107u32) - 1u32);
        assert_eq!(*r.denom(), Integer::from(2u32).pow(127u32) - 1u32);
    }
}
