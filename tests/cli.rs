//! CLI regression tests: golden outputs per switch, plus the invariants of
//! wl/test.wls (unit numerators, no duplicate denominators, exact sum).
//! Regenerate goldens with `UPDATE_GOLDEN=1 cargo test --release --test cli`.

use rug::ops::Pow;
use rug::{Integer, Rational};
use std::collections::HashSet;
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};

struct Run {
    stdout: String,
    stderr: String,
    code: i32,
}

fn egypt_stdin(args: &[&str], stdin: &str) -> Run {
    let mut child = Command::new(env!("CARGO_BIN_EXE_egypt"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn egypt");
    child.stdin.take().unwrap().write_all(stdin.as_bytes()).unwrap();
    let out = child.wait_with_output().unwrap();
    Run {
        stdout: String::from_utf8(out.stdout).unwrap(),
        stderr: String::from_utf8(out.stderr).unwrap(),
        code: out.status.code().unwrap_or(-1),
    }
}

fn egypt(args: &[&str]) -> Run {
    egypt_stdin(args, "")
}

fn golden_stdin(name: &str, args: &[&str], stdin: &str) -> Run {
    let run = egypt_stdin(args, stdin);
    assert_eq!(run.code, 0, "{:?}: {}", args, run.stderr);
    let path: PathBuf = [env!("CARGO_MANIFEST_DIR"), "tests", "golden", &format!("{}.out", name)]
        .iter()
        .collect();
    if std::env::var_os("UPDATE_GOLDEN").is_some() {
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(&path, &run.stdout).unwrap();
    }
    let expected = std::fs::read_to_string(&path)
        .unwrap_or_else(|_| panic!("missing {}; run with UPDATE_GOLDEN=1", path.display()));
    assert_eq!(run.stdout, expected, "{:?}", args);
    run
}

fn golden(name: &str, args: &[&str]) -> Run {
    golden_stdin(name, args, "")
}

fn ratio(a: &str, b: &str) -> Rational {
    Rational::from((a.parse::<Integer>().unwrap(), b.parse::<Integer>().unwrap()))
}

/// "a\tb" lines of a non-raw run
fn fractions(stdout: &str) -> Vec<(Integer, Integer)> {
    stdout
        .lines()
        .map(|line| {
            let mut cols = line.split('\t').map(|c| c.parse::<Integer>().unwrap());
            (cols.next().unwrap(), cols.next().unwrap())
        })
        .collect()
}

/// Denominators of the terms of raw tuples, (u+v(k-1))(u+vk) for k in i..=j, integer part skipped
fn raw_terms(stdout: &str) -> Vec<Integer> {
    let mut terms = vec![];
    for line in stdout.lines() {
        let t: Vec<Integer> = line.split('\t').map(|c| c.parse().unwrap()).collect();
        let (u, v) = (&t[0], &t[1]);
        if *v == 0 && t[3] == 0 {
            continue;
        }
        for k in t[2].to_u64().unwrap()..=t[3].to_u64().unwrap() {
            terms.push((Integer::from(v * (k - 1)) + u) * (Integer::from(v * k) + u));
        }
    }
    terms
}

/// Same checks as wl/test.wls, plus ascending denominators
fn assert_expansion(args: &[&str], value: &Rational) {
    let run = egypt(args);
    assert_eq!(run.code, 0, "{:?}: {}", args, run.stderr);
    let mut sum = Rational::new();
    let mut seen = HashSet::new();
    let mut prev = Integer::from(0);
    for (i, (a, b)) in fractions(&run.stdout).iter().enumerate() {
        sum += Rational::from((a.clone(), b.clone()));
        if i == 0 && *b == 1 {
            continue; // integer part
        }
        assert_eq!(*a, 1, "non-unit term {}/{} for {:?}", a, b, args);
        assert!(*b > prev, "denominators not ascending at {} for {:?}", b, args);
        assert!(seen.insert(b.clone()), "duplicate 1/{} for {:?}", b, args);
        prev = b.clone();
    }
    assert_eq!(&sum, value, "{:?}", args);
}

#[test]
fn readme_examples() {
    golden("readme_7_19_merge", &["--merge", "--limit", "19", "7", "19"]);
    golden("readme_2023_2024_merge", &["--merge", "--limit", "2023", "2023", "2024"]);
    golden("readme_2023_2024_reverse_merge", &["--reverse", "--merge", "--limit", "2023", "2023", "2024"]);
    golden("readme_2023_2024_limit2", &["--limit", "2", "2023", "2024"]);
    golden("readme_999999_limit2", &["--limit", "2", "999999", "1000000"]);
}

#[test]
fn raw_bisect_and_limit_switches() {
    golden("raw_7_19", &["--raw", "7", "19"]);
    golden("raw_bisect_limit3", &["--raw", "--bisect", "-l", "3", "58", "3511471"]);
    golden("raw_bisect_greedy", &["--raw", "--bisect", "-l", "8", "-g", "58", "3511471"]);
    golden("limit_1", &["-l", "1", "58", "3511471"]);
    // nothing over the limit: --bisect leaves the raw tuples and their order alone
    assert_eq!(egypt(&["--raw", "--bisect", "22", "7"]).stdout, egypt(&["--raw", "22", "7"]).stdout);
    golden("integer_part", &["22", "7"]);
    golden("exact_expression", &["1 3 /", "0.7"]);
}

#[test]
fn raw_bisect_has_the_unit_output_terms() {
    // before the fix, these printed tuples sharing a term
    for (a, b) in [("24285564808518", "223702468834263"), ("pi", "1")] {
        for limit in ["1", "2", "3"] {
            let raw = egypt(&["--raw", "--bisect", "-l", limit, a, b]);
            let lim: u64 = limit.parse().unwrap();
            for line in raw.stdout.lines() {
                let t: Vec<u64> = line.split('\t').skip(2).map(|c| c.parse().unwrap()).collect();
                assert!(t[0] == 0 || t[1] - t[0] < lim, "{} over -l {} for {}/{}", line, limit, a, b);
            }
            let mut got = raw_terms(&raw.stdout);
            got.sort();
            let terms = got.len();
            got.dedup();
            assert_eq!(got.len(), terms, "duplicate term at -l {} for {}/{}", limit, a, b);
            let units: Vec<Integer> = fractions(&egypt(&["-l", limit, a, b]).stdout)
                .into_iter().filter(|(_, d)| *d != 1).map(|(_, d)| d).collect();
            assert_eq!(got, units, "-l {} for {}/{}", limit, a, b);
        }
    }
}

#[test]
fn greedy_switch() {
    golden("greedy_limit8", &["-l", "8", "-g", "58", "3511471"]);
    golden("greedy_limit2_2023", &["-l", "2", "-g", "2023", "2024"]);
}

#[test]
fn descent_switch() {
    golden("descent_999999", &["--descent", "999999", "1000000"]);
    let m = ratio("162259276829213363391578010288127", "170141183460469231731687303715884105727");
    assert_expansion(&["--descent", "2 107 ^ 1 -", "2 127 ^ 1 -"], &m);
    // b with repeated small primes, and a primorial denominator (M = lcm(p_K#, b) = b)
    assert_expansion(&["--descent", "7", "104544"], &ratio("7", "104544"));
    assert_expansion(&["--descent", "5281", "30030"], &ratio("5281", "30030"));
    let raw = egypt(&["--descent", "--raw", "22", "7"]);
    assert_eq!(raw.stdout, "3\t0\t0\t0\n1\t6\t1\t1\n");
}

#[test]
fn hex_switch() {
    let args = ["-l", "8", "2 107 ^ 1 -", "2 127 ^ 1 -"];
    let dec = egypt(&args);
    let hex_args: Vec<&str> = [&["-x"][..], &args[..]].concat();
    let hex = egypt(&hex_args);
    let decoded: String = hex
        .stdout
        .lines()
        .map(|line| {
            let cols: Vec<String> = line
                .split('\t')
                .map(|c| Integer::from_str_radix(c, 16).unwrap().to_string())
                .collect();
            cols.join("\t") + "\n"
        })
        .collect();
    assert_eq!(decoded, dec.stdout);
    golden("hex_raw_58", &["--hex", "--raw", "58", "3511471"]);
    golden_stdin("batch_hex", &["--batch", "--hex", "-l", "2"], "22\t7\n2023\t2024\n");
}

#[test]
fn unbisected_output_matches_raw_tuples() {
    // with the limit above every tuple length, the terms are exactly (u+v(k-1))(u+vk)
    let mut expected = raw_terms(&egypt(&["--raw", "58", "3511471"]).stdout);
    expected.sort();
    let full = egypt(&["-l", "inf", "58", "3511471"]);
    let got: Vec<Integer> = fractions(&full.stdout).into_iter().map(|(_, b)| b).collect();
    assert_eq!(got, expected);
    // a_4 = 14 exceeds the default limit
    let inf = egypt(&["-l", "inf", "16544", "140893"]);
    assert_eq!(inf.stdout, egypt(&["-l", "100000", "16544", "140893"]).stdout);
    assert_eq!(inf.stdout.lines().count(), 24);
    assert!(egypt(&["-l", "infinity", "1", "2"]).code != 0);
}

#[test]
fn precision_switch_and_irrational_goldens() {
    let p64 = egypt(&["pi", "1", "--raw", "-p", "64"]);
    let p128 = egypt(&["pi", "1", "--raw", "-p", "128"]);
    let (a, b): (Vec<&str>, Vec<&str>) = (p64.stdout.lines().collect(), p128.stdout.lines().collect());
    assert!(b.len() > a.len(), "more precision must give more tuples");
    assert_eq!(a[..5], b[..5], "leading tuples are stable under a precision increase");
    golden("pi_4_raw_p64", &["pi", "4", "--raw", "-p", "64"]);
    golden("phi_raw_p64", &["phi", "1", "--raw", "-p", "64"]);
    golden("sqrt7_11_p32", &["-p", "32", "7 sqrt", "11"]);
    golden("sqrt7_11_p32_raw", &["-p", "32", "--raw", "7 sqrt", "11"]);
}

#[test]
fn irrational_output_is_settled() {
    // every tuple agrees with a much more precise run; the last may be a partial run of its tuple
    let rows = |p: &str, x: &str| -> Vec<Vec<Integer>> {
        egypt(&["--raw", "-p", p, x, "1"]).stdout.lines()
            .map(|l| l.split('\t').map(|c| c.parse().unwrap()).collect()).collect()
    };
    for x in ["pi", "gamma", "e pi ^", "pi e +", "7 sqrt", "phi inv"] {
        for p in ["40", "100", "256"] {
            let (a, t) = (rows(p, x), rows("8192", x));
            let n = a.len();
            assert_eq!(a[..n - 1], t[..n - 1], "{} at {} bits", x, p);
            assert!(a[n - 1][..3] == t[n - 1][..3] && a[n - 1][3] <= t[n - 1][3], "{} at {} bits", x, p);
        }
    }
    // [0; 1, 10^30, ...]: at 128 bits only a lower bound of a_2 is known
    let x = "1 10 30 ^ pi inv + inv 1 + inv";
    let partial = &rows("128", x)[0];
    assert_eq!(partial[..3], [Integer::from(1), Integer::from(1), Integer::from(1)]);
    assert!(partial[3] < Integer::from(10).pow(30) && partial[3] > Integer::from(10).pow(29));
}

#[test]
fn tuples_switch() {
    let run = egypt(&["--raw", "-t", "100", "pi", "1"]);
    assert_eq!((run.code, run.stdout.lines().count()), (0, 101), "integer part and 100 tuples");
    let run = egypt(&["--raw", "-t", "100", "-p", "8192", "pi", "1"]);
    assert_eq!(run.stdout.lines().count(), 101);
    // a rational value never settles: report it and fail
    for args in [&["gamma gamma -", "1"][..], &["-t", "5", "pi pi -", "1"][..], &["-p", "256", "pi pi -", "1"][..]] {
        let run = egypt(args);
        assert_eq!(run.code, 1, "{:?}", args);
        assert!(run.stderr.contains("settled"), "{}", run.stderr);
    }
    let run = egypt(&["-t", "200", "-p", "256", "pi", "1"]);
    assert_eq!(run.code, 1, "-p caps the doubling");
}

#[test]
fn quadratic_irrationals_are_exact() {
    let rows = |args: &[&str]| -> Vec<String> { egypt(args).stdout.lines().map(String::from).collect() };
    for x in ["phi", "7 sqrt 11 /", "2 sqrt 3 * 1 +", "1 2 sqrt 3 / -", "phi inv 5 sqrt +", "3 4 / sqrt"] {
        let exact = rows(&["--raw", "-t", "40", x, "1"]);
        let interval = rows(&["--raw", "-p", "8192", x, "1"]);
        assert!(exact.len() >= 40 && exact[..] == interval[..exact.len()], "{}", x);
    }
    // the default is 32 tuples, plus the integer part
    assert_eq!(rows(&["--raw", "7 sqrt", "1"]).len(), 33);
    assert_eq!(rows(&["--raw", "pi", "1"]).len(), 33);
    // exact cancellation instead of an enclosure that never settles
    assert_eq!(rows(&["2 sqrt 2 sqrt *", "1"]), ["2\t1"]);
    assert_eq!(rows(&["phi 2 ^ phi -", "1"]), ["1\t1"]);
}

#[test]
fn mobius_images_of_e_are_exact() {
    let rows = |args: &[&str]| -> Vec<String> { egypt(args).stdout.lines().map(String::from).collect() };
    for x in ["e", "e inv", "1 e -", "e 1 - e 1 + /", "7 e 2 * 1 + /", "e e 3 * +"] {
        let exact = rows(&["--raw", "-t", "60", x, "1"]);
        let interval = rows(&["--raw", "-p", "8192", x, "1"]);
        assert!(exact.len() >= 60 && exact[..] == interval[..exact.len()], "{}", x);
    }
    assert_eq!(rows(&["e 2 * e /", "1"]), ["2\t1"]);
    assert!(rows(&["e e -", "1"]).is_empty());
    // tanh(1/2) = [0; 2, 6, 10, ...]: the growing quotients outrun any fixed precision
    let run = egypt(&["-s", "--raw", "-t", "3000", "-p", "65536", "e 1 - e 1 + / pi pi / *", "1"]);
    assert_eq!(run.code, 1);
    assert_eq!(egypt(&["-s", "--raw", "-t", "3000", "e 1 - e 1 + /", "1"]).code, 0);
}

#[test]
fn pell_switch() {
    let run = golden("pell_13", &["13 sqrt", "1", "--pell", "-p", "64"]);
    assert!(run.stderr.contains("Fundamental solution (norm=1): p=649, q=180"), "{}", run.stderr);
    let run = golden("pell_cattle", &["4729494 sqrt", "1", "--pell", "-p", "512"]);
    assert!(run.stdout.lines().last().unwrap().ends_with("\t1"));
    // the CF of √D is exact, so no precision is needed
    assert_eq!(egypt(&["4729494 sqrt", "1", "--pell"]).stdout, run.stdout);
    assert_eq!(egypt(&["49 sqrt", "1", "--pell"]).code, 2);
}

#[test]
fn batch_switch() {
    let input = "7\t19\n22\t7\n2023\t2024\npi\t4\n2 107 ^ 1 -\t2 127 ^ 1 -\n7 19\n";
    golden_stdin("batch_limit8", &["--batch", "-l", "8"], input);
    golden_stdin("batch_raw", &["--batch", "--raw"], input);
    golden_stdin("batch_greedy", &["--batch", "-l", "2", "-g"], input);
}

#[test]
fn closed_stdout_exits_quietly() {
    use std::io::{BufRead, BufReader};
    // ~1M lines, far beyond the pipe buffer, so egypt is still writing when the reader leaves
    let mut child = Command::new(env!("CARGO_BIN_EXE_egypt"))
        .args(["-l", "inf", "999999", "1000000"])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn egypt");
    let mut first = String::new();
    BufReader::new(child.stdout.take().unwrap()).read_line(&mut first).unwrap();
    assert_eq!(first, "1\t2\n");
    let out = child.wait_with_output().unwrap();
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(out.status.success() && !stderr.contains("panicked"), "{:?} {}", out.status, stderr);
}

#[test]
fn silent_and_errors() {
    let run = egypt(&["-s", "7", "19"]);
    assert_eq!((run.code, run.stdout.as_str()), (0, ""));
    let run = egypt(&["1", "0"]);
    assert_eq!(run.code, 2);
    assert!(run.stderr.contains("zero"), "{}", run.stderr);
    let run = egypt(&["7", "1", "--pell"]);
    assert_eq!(run.code, 2);
    let run = egypt(&[]);
    assert_eq!(run.code, 2, "no arguments prints help");
    assert!(run.stdout.contains("Usage") || run.stderr.contains("Usage"));
}

#[test]
fn big_literal_equals_rpn_form() {
    let m107 = "162259276829213363391578010288127";
    let m127 = "170141183460469231731687303715884105727";
    let literal = egypt(&["-l", "8", m107, m127]);
    let rpn = egypt(&["-l", "8", "2 107 ^ 1 -", "2 127 ^ 1 -"]);
    assert_eq!(literal.stdout, rpn.stdout);
    assert_eq!(literal.stdout.lines().count(), 169);
    assert_expansion(&["-l", "8", m107, m127], &ratio(m107, m127));
}

#[test]
fn switch_matrix_keeps_invariants() {
    let inputs = [
        ("7", "19", ratio("7", "19")),
        ("22", "7", ratio("22", "7")),
        ("1", "1", ratio("1", "1")),
        ("2023", "2024", ratio("2023", "2024")),
        ("999999", "1000000", ratio("999999", "1000000")),
        ("58", "3511471", ratio("58", "3511471")),
        ("49 sqrt", "11", ratio("7", "11")),
        ("1 3 /", "0.7", ratio("10", "21")),
    ];
    let modes: [&[&str]; 10] = [
        &[], &["-l", "2"], &["-g"], &["-l", "2", "-g"],
        &["-m"], &["-r", "-m"], &["-m", "-l", "2"], &["-m", "-g", "-l", "3"],
        &["--descent"], &["--descent", "-r", "-m"],
    ];
    for (a, b, value) in &inputs {
        for mode in modes {
            let mut args = mode.to_vec();
            args.extend([*a, *b]);
            assert_expansion(&args, value);
        }
    }
}

/// Deterministic stand-in for wl/test.wls: random rationals with 48-bit parts
#[test]
fn random_rationals_keep_invariants() {
    let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for i in 0..40 {
        let a = ((next() >> 16) + 1).to_string();
        let b = ((next() >> 16) + 1).to_string();
        let value = ratio(&a, &b);
        // the descent scans 2^16 divisors per term at this size, so a quarter of the inputs suffices
        let descent: &[&str] = if i % 4 == 0 { &["--descent"] } else { &[] };
        for mode in [&[][..], &["-l", "2"][..], &["-g"][..], &["-m"][..], descent] {
            let mut args = mode.to_vec();
            args.extend([a.as_str(), b.as_str()]);
            assert_expansion(&args, &value);
        }
    }
}
