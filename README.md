# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun competition](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/mytlyy0745/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-20261215/rank.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/mytlyy0745/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-20261215/reward.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors up to 128 integers, each between 2 and 2^62 − 1, as fast as
possible in pure Python 3.13 (standard library only). `main.py` reads the
single `/input/<id>.in` file (`N`, then `N` integers) and writes each
number's prime factors in non-decreasing order, space separated, one line
per number, to `/output/<id>.out`.

## Algorithm

Every stage is chosen from measurements on the target-sized inputs; the
expensive machinery only runs on numbers that actually need it.

1. **Small-factor screen by primorial gcd.** One C-level
   `gcd(n, product of primes ≤ 1000)` (~1 µs) reveals every prime factor
   ≤ 1000 at once. The gcd is the squarefree kernel of the small part, so
   its primes are extracted by trial-dividing the small gcd itself, then
   each prime is divided out of `n` with multiplicity. This disposes of
   most uniform draws, smooth numbers, and small prime powers without a
   Python trial-division loop (which measured ~9 µs to 1000, ~65 µs to
   10000).
2. **Perfect-square check** with `math.isqrt`, so a prime square with
   `p > 2^28` never reaches Pollard rho (where it would cost ~√p steps).
3. **Deterministic Miller–Rabin.** Bases (2, 7, 61) below
   4,759,123,141; the seven Sinclair bases
   (2, 325, 9375, 28178, 450775, 9780504, 1795265022), deterministic
   below 2^64, above that. Bases are tested sequentially, so most
   composites fail on base 2 alone and only primes pay for all bases.
   This correctly rejects strong pseudoprimes such as 3215031751 and
   3825123056546413051 and Carmichael numbers such as 561.
4. **Second primorial gcd** against the product of all primes ≤ 10000
   (~8 µs, versus ~25 µs for rho to find a factor near 10000; larger
   bounds up to 50000 were measured and were not faster overall). A
   factor in (1000, 10000] is factored out recursively with multiplicity.
5. **Perfect-cube check** via a float cube root verified exactly, for
   prime cubes with `p > 10000`.
6. **Pollard p−1, one shot**, for large composites (`n ≥ 2^44`): a
   single C-level `pow(2, E, n)` where `E` is the product over primes
   `p ≤ 1000` of the largest prime power `p^e ≤ 10000`, plus one gcd.
   It splits `n` whenever a prime factor's `p − 1` divides `E`;
   measured on 360 semiprimes with both factors near 2^31 it split
   9.2% of them for ~0.33 ms each versus ~20 ms for rho, and across
   ten mixed 128-number workloads it made factoring ~6.6% faster on
   average. A miss (or catching both factors at once) falls through
   to rho.
7. **Pollard rho with Brent cycle search** for what remains (hard
   semiprimes and the like): polynomial `x² + c` with deterministic
   `c = 1, 2, …`, differences accumulated in batches of 128 with one gcd
   per batch, eight differences multiplied before each modular reduction
   (measured ~7% faster than reducing every step; batch sizes 64–256
   were within noise of each other, and an unreduced product was slower).
   A batch that collapses to `n` is replayed step by step, and if that
   also collapses the next `c` is tried, so the program is fully
   deterministic and byte-identical between runs.
8. **Cache** by input value, so repeated numbers are factored once.

Imports are limited to `math.gcd`, `math.isqrt`, and `os.listdir` to keep
startup cost down.

## Verification

Checked against the four public examples (brief, edges, practice, full)
line by line, and against self-made stress sets: five semiprimes with
both factors near 2^31 plus 123 mixed numbers, 128 primes (including
2^61 − 1 and 2^62 − 57), 128 smooth numbers, published strong
pseudoprimes and Carmichael numbers, prime squares/cubes/`p²q`, small
numbers, and uniform random draws — verifying in each case that the
factors multiply back to the input, are sorted, and are all prime.
