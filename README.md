# Egyptian Fractions

Fast algorithm for representing rational numbers as egyptian fractions.

## Properties
* suitable for very large inputs
* returns rather small denominators

## Usage

```
Egyptian Fractions

Usage: egypt [OPTIONS] [NUMERATOR] [DENOMINATOR]

Arguments:
  [NUMERATOR]    [default: 1]
  [DENOMINATOR]  [default: 1]

Options:
  -r, --reverse                Reverse merge strategy
  -m, --merge                  Extra O(n^2) merge step possibly reducing number of terms
      --raw                    Output minimal number of raw quadruplets (aka symbolic sums)
      --bisect                 Output raw quadruplets bisected according to --limit
  -g, --greedy                 Split long symbolic sums greedily (largest unit fraction first) instead of symmetrically
  -s, --silent                 No output
  -x, --hex                    Print integers in hexadecimal (decimal conversion dominates large outputs)
      --batch                  Batch mode (expects numerator and denominator on each line of stdin)
  -l, --limit <LIMIT>          Maximum number of terms for breaking large symbolic sums (`inf`: no bisection) [default: 8]
  -p, --precision <PRECISION>  Irrational input: interval evaluation at this many bits, output what settles (with --tuples: the cap of its doubling)
  -t, --tuples <TUPLES>        Irrational input: output N tuples, exact for quadratic irrationals, else doubling the precision from 64 bits up to max(4096, 64·N) [default: 32 unless -p is given]
      --pell                   Pell equation mode: output (q, p, norm) for sqrt(D)/1 input Finds solutions to p² - D·q² = ±1
      --descent                Divisor-residue descent: fewer terms, much larger denominators (experimental, doc/divisor-descent.md)
  -h, --help                   Print help
  -V, --version                Print version
```

## Tests

```
cargo test --release
```

Unit tests cover the RPN parser and the expansion invariants (distinct unit fractions summing
to the input, the same checks as `wl/test.wls`). `tests/cli.rs` runs the binary with each switch
against golden outputs in `tests/golden`; regenerate them with `UPDATE_GOLDEN=1 cargo test --release --test cli`.

## Performance

Decimal conversion dominates large outputs; `-x/--hex` prints every integer in hexadecimal instead
(about 60% less time on 10k-bit inputs, 94% on `--raw` at 100k bits).
```
$ time ./egypt -s '2 9689 ^ 1 -' '2 9941 ^ 1 -'

real    0m0.345s
user    0m0.296s
sys     0m0.047s
```

```
$ time ./egypt -s 162259276829213363391578010288127 170141183460469231731687303715884105727

real    0m0.002s
user    0m0.001s
sys     0m0.001s
```

```
$ time ./egypt --limit 2 999999 1000000
1       2
1       4
1       8
1       16
1       33
1       50
1       83
1       12450
1       32912
1       49368
1       90387
1       285716
1       571432
1       1999996
1       685610442
1       2057423870
1       11904714285
1       83332333335
1       499999000000

real    0m0.002s
user    0m0.000s
sys     0m0.002s
```

---

## Examples

### 7 / 19

* Wolfram|Alpha
  * 1 / 3 + 1 / 29 + 1 / 1653   
* `egypt --merge --limit 19 7 19`
  * 1 / 3 + 1 / 33 + 1 / 209    

### 2023 / 2024
* Wolfram|Alpha
  * 1 / 2 + 1 / 3 + 1 / 7 + 1 / 43 + 1 / 16768 + 1 / 766160103 + 1 / 978335504948790912
* `egypt --merge --limit 2023 2023 2024`
  * 1 / 2 + 1 / 3 + 1 / 8 + 1 / 33 + 1 / 92
* `egypt --reverse --merge --limit 2023 2023 2024`
  * 1 / 2 + 1 / 3 + 1 / 7 + 1 / 43 + 1 / 18447 + 1 / 184184
* `egypt --limit 2 2023 2024`
    *   1 / 2 + 1 / 4 + 1 / 8 + 1 / 11 + 1 / 33 + 1 / 674 + 1 / 899 + 1 / 2442 + 1 / 4044 + 1 / 24938 + 1 / 2046264 + 1 / 2423704
* `egypt --limit 2 --greedy 2023 2024` (largest unit fraction first, like the greedy algorithm, but the remainder keeps the CF structure)
    *   1 / 2 + 1 / 3 + 1 / 7 + 1 / 43 + 1 / 16907 + 1 / 2046264 + 1 / 342999072 + 1 / 588241816621306848

### Divisor-residue descent (experimental)

`--descent` follows the descent step of the OpenAI preprint
[*Short Egyptian fractions*](https://github.com/openai/math/blob/main/preprints/Short-Egyptian-fractions-September-25-2026/Short-Egyptian-fractions-September-25-2026.pdf)
(2026), which proves O(log log b) terms. For a divisor t of M = lcm(p_K#, b), it uses
u/(MQ) = 1/((M/t)z) + h/(zMQ) with z = ⌈Qt/u⌉, and at each step picks the t with the smallest
h = (−Qt) mod u. It needs far fewer terms on large inputs, but its denominators roughly double in
bit length with every term. Median over random a/b:

| b | `--merge` terms / max bits | `--descent` terms / max bits |
|---|---|---|
| 10⁶ | 8.5 / 40 | 6 / 59 |
| 10¹² | 21 / 102 | 9 / 234 |
| 10³⁰ | 56.5 / 319 | 13 / 2304 |

It gives no gain on small inputs (2023/2024: 6 terms) and exits with status 2 once a denominator
would pass 2²⁴ bits (between 10¹⁰⁰ and 10¹⁵⁰). See `doc/divisor-descent.md` for all strategies and
the design, and `scripts/bench_descent.py` to reproduce the numbers.

## Irrational / Transcendental Numbers

Supports RPN expressions with constants: `pi`, `e`, `phi` (golden ratio), `sqrt2`, `gamma` (Euler-Mascheroni).
`%` is the floored modulo (also of rationals and irrationals: `pi 1 %` is the fractional part), and
`a e m powmod` gives a^e mod m for integers without forming a^e.
`log` is the natural logarithm and `a b logb` gives log_b a. Both are exact where the value is rational
(`e log` is 1, `8 4 logb` is 3/2) and enclosed otherwise.
`floor` and `ceil` are exact for rationals, surds and images of `e` (`1000 phi * floor` is 1618); of other
irrationals they settle as the precision grows (`pi 10 30 ^ * floor`).

```bash
# Pi/4 as Egypt fractions (raw symbolic tuples)
$ egypt pi 4 --raw -p 64
1	1	1	3
4	5	1	1
9	14	1	15
219	452	1	72
32763	33215	1	9
331698	364913	1	17
6535219	6900132	1	2
20335483	27235615	1	5
156513558	183749173	1	1
```

Each tuple `(u, v, i, j)` represents: `sum_{k=i}^{j} 1/((u-v+vk)(u+vk))`

Every tuple printed for an irrational value is a true tuple of it, and two ways of computing them
are chosen automatically:

- **Quadratic irrationals** (`phi`, `sqrt2`, `7 sqrt 11 /`, `2 sqrt 3 * 1 +`, any rational
  arithmetic over one surd √d) stay exact, and their CF comes from the integer recurrence of
  (P + √M)/Q with no precision involved. Exact cancellation works too: `2 sqrt 2 sqrt *` is 2.
- **Möbius images of e**, (a·e + b)/(c·e + d) with rational coefficients (`e`, `e inv`,
  `e 1 - e 1 + /`), feed e = [2; 1, 2, 1, 1, 4, …] through a homographic transducer whose state
  stays bounded (Raney). `e e -` is 0 and `e 2 * e /` is 2.
- **Everything else** (`pi`, `gamma`, `^`, mixed surds, e combined with π) is evaluated as an
  interval with outward rounding, and only the CF prefix shared by the whole interval is output.

The amount of output is given in one of two ways:

- `--tuples N` (`-t N`, default 32): N tuples. Intervals double the precision from 64 bits until N
  tuples settle, up to max(4096, 64·N) bits, or up to `-p` when both are given. A tuple costs about
  7 bits for a typical constant (Lévy's constant).
- `-p P` alone: interval evaluation at P bits, printing whatever settles (`pi` settles 37 tuples at
  256 bits). The last tuple may be partial: when an even quotient a_{2k} is only bounded, its first
  min(a_lo, a_hi) unit fractions are still certain.

A value that does not settle within the precision, such as `pi pi -` = 0, is reported on stderr
with exit status 1.

```bash
# Golden ratio
$ egypt phi 1 --raw -p 64 | head -5
1	0	0	0
1	1	1	1
1	2	1	1
2	3	1	1
3	5	1	1
```

The tuples sum to a lower bound of the constant (an even convergent or semiconvergent); `--batch`
prints that sum in its first two columns.

### Pell Equation Solver

Find solutions to Pell equation p² - D·q² = ±1 using `--pell` flag:

```bash
# sqrt(13): fundamental solution 649² - 13·180² = 1
$ egypt "13 sqrt" 1 --pell
q	p	norm
1	3	-4
...
180	649	1
# Fundamental solution (norm=1): p=649, q=180

# Cattle problem (D=4729494)
$ egypt "4729494 sqrt" 1 --pell | tail -1
50549485234315033074477819735540408986340	109931986732829734979866232821433543901088049	1
```

The CF of √D comes from the exact integer recurrence, so the convergents run until the
fundamental solution appears, with no precision to choose.

## Note

> * returns rather small denominators
>
When using legacy configuration `egypt --merge --limit <LIMIT> <NUMERATOR> <DENOMINATOR>`, where `LIMIT >= DENOMINATOR - 1`,
largest denominator factor should not be greater than original denominator. Fast default limit is however `2`,
which means that *bisecting* large symbolic sums can introduce bigger denominators. Moreover, `--limit` argument is itself
limited by `usize`, as opposed to other `BigInt` inputs.

## Relation to Continued Fractions

```
<< "wl/Egypt.wl"

compare[Rational[p_, q_]] := {
  Total /@ Partition[ Differences @ Convergents[ p/q ], 2],
  ReleaseHold @ EgyptianFractions[ p/q , Method -> "Expression"]
}
```

**Theorem**: Egypt values equal paired differences of continued fraction convergents.
This explains the monotonicity property: paired CF differences cancel the alternating sign pattern.

---

## Theory & Related Work

For theoretical background on the symbolic telescoping representation:

- **Paper**: [Egyptian Fractions via Modular Inverse: Symbolic Telescoping Representation](https://github.com/popojan/orbit/blob/main/docs/papers/egyptian-fractions-telescoping.tex)
- **Wolfram implementation**: [`Orbit/Kernel/EgyptianFractions.wl`](https://github.com/popojan/orbit/blob/main/Orbit/Kernel/EgyptianFractions.wl)
- **CF-Egypt Bijection (Proven Dec 2025)**: [Session documentation](https://github.com/popojan/orbit/blob/main/docs/sessions/2025-12-10-cf-egypt-equivalence/README.md)
- **γ-Egypt Simplification**: [Characterization theorems](https://github.com/popojan/orbit/blob/main/docs/sessions/2025-12-10-cf-egypt-equivalence/gamma-egypt-simplification.md)

The symbolic representation `{u, v, i, j}` compresses consecutive unit fractions into
telescoping sums with closed form: `(j-i+1) / ((u-v+vi)(u+vj))`.

This reduces complexity from O(numerator) expanded fractions to O(log denominator) symbolic tuples.

### CF-Egypt Bijection (✅ Proven)

For q = a/b with CF [0; a₁, a₂, ..., aₙ] and convergent denominators {q₀=1, q₁, ..., qₙ=b}:

| Case | u_k | v_k | j_k |
|------|-----|-----|-----|
| Regular (k < ⌈n/2⌉ or n even) | q_{2k-2} | q_{2k-1} | a_{2k} |
| Last tuple, odd CF | q_{n-1} | q_n - q_{n-1} | 1 |

**Key insight:** XGCD quotients ARE CF coefficients, enabling single-pass computation.

**Inverse.** With `-l inf` (no bisection) the expanded denominators form a chain `d_i = s_{i-1} s_i`, `s_0 = 1`,
of semiconvergent denominators `s = q_{2k-2} + i q_{2k-1}`, `i = 1..a_{2k}`, so the CF is read back by exact
divisions alone: `s_i = d_i / s_{i-1}`; runs of equal differences `s_i - s_{i-1} = q_{2k-1}` have length `a_{2k}`,
and `a_{2k-1} = (q_{2k-1} - q_{2k-3}) / q_{2k-2}`. The output has `a_2 + a_4 + ...` terms, e.g.
`(2x-1)/(2x²-1) = [0; x, 2, x-1]` always gives 3. With `--raw` the tuples carry `q_{2k-2}, q_{2k-1}, a_{2k}` directly.

---

## Illustrations

* Lissajous Curves: https://mathworld.wolfram.com/LissajousCurve.html

![lissajous1](doc/7_11.png)

![lissajous2](doc/8_11.png)

![lissajous2](doc/53_57_83.png)

## Approximating rational numbers

by different rational numbers with denominator coprime to the original denominator

### 7 / 11
![approx_7_11](doc/approx_7_11.png)

### 7 / 11 errors
![approx_7_11_err](doc/approx_7_11_err.png)
