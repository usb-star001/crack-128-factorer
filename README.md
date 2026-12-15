# Crack 128 Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/usb-star001/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/usb-star001/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![Python](https://img.shields.io/badge/python-3.13-blue)](https://www.python.org/)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)

Fast prime factorization of up to 128 integers below 2^62, written for the
make.fun bounty "Crack 128 Big Numbers: Fastest Python Factorer".

## Design

- **Batch primorial-GCD trial division**: primes below 1,000,000 are grouped
  into five primorial chunks (1e3 / 1e4 / 1e5 / 3e5 / 1e6). For each chunk a
  product/remainder tree computes the primorial modulo every residual in one
  pass, so a single big division strips small factors from the whole batch.
  Found primes are divided out via 256-prime block primorials stored in the
  table. A residual at or below the chunk bound squared is prime and exits
  early; before the final chunk, primes and squares are pulled out by a
  primality/square filter so the largest division only covers composites.
- **Perfect powers**: squares split instantly via integer square root; higher
  powers via exact integer nth-root checks (prime exponents only, verified by
  exact exponentiation).
- **Deterministic primality**: Baillie-PSW (strong Miller-Rabin base 2 plus a
  strong Lucas test with Selfridge parameters), proven deterministic for all
  numbers below 2^64, with a proven 5-base Miller-Rabin tier below
  2,152,302,898,747. This decides every strong pseudoprime and Carmichael
  number in range; it was cross-checked against the proven 7-base
  Miller-Rabin set on every integer below 200,000 and on thousands of random
  62-bit values and published pseudoprimes with zero disagreements.
- **Batched Pollard p-1**: stage 1 with bound 2000 (exponent = product of
  prime powers ≤ 2000), evaluated once per CRT-packed group of 4 residuals
  with a single modular exponentiation.
- **Shared-factor batch GCD**: a pairwise-gcd pass extracts any prime factor
  shared between residuals before packing.
- **CRT-packed Pollard-Brent rho**: Brent walks run in fixed groups of 4
  packed into one integer modulo the product of their moduli, each group
  with its own Brent window, batched gcd (every 128 steps), unrolled inner
  loops, and exact backtracking when a batch gcd collapses; finished
  walks leave the pack. Fallback solo Brent (batch 512, gcd product
  reduced every 4 steps) finishes single leftovers. All choices
  are deterministic (fixed polynomial x²+1, fixed starts), so two runs write
  byte-identical output.
- Duplicate inputs are factored once and reused.

The factor table (primes below 1e6 as a uint32 array, the five chunk
primorials and every 256-prime block primorial) ships as base64 text in
`table_data.txt`, read by full path next to `main.py` and decoded at
import in a few milliseconds, so the entry is source text only.

## Verification

- The published sample (`360`, `999999937`, `1000000016000000063`) passes.
- All 4 public kit examples (ex1-brief, ex2-edges, p1-practice, p2-full)
  match the reference outputs byte for byte.
- Cross-checked against an independent reference factorer (trial division to
  1e6 + Brent rho + 13-base Miller-Rabin, test harness only) on 169 generated
  cases: 62-bit primes, 31-bit semiprimes, prime squares/cubes/powers,
  Carmichael numbers, published strong pseudoprimes, smooth numbers,
  primorials, batches sharing a prime factor, 2^62−1 and neighbours, N=1,
  duplicates, squares of primes in (1e5, 1e6]. Every output matched the
  reference exactly, multiplied back to the input, and listed only primes in
  non-decreasing order. Two runs produce byte-identical output.
- Local timings (Python 3.13, shared VM; the grader uses a dedicated CPU):
  the 4 dev cases together take ~0.22 s CPU net of a null-entry control;
  a hidden-test-like batch of 128 numbers (5 semiprimes with both factors
  above 2^28, 6 more above 2^24, the rest mixed kinds) factors in ~0.13 s
  CPU, well under the 0.75 s per-case cap; 128 primes near 2^62 take
  ~0.01 s; even 128 hard 31-bit semiprimes (beyond the hidden spec) take
  ~1.9 s CPU in total.

## Run

The grader runs `python3 -P -s main.py` with the case at `/input/<id>.in`;
the program reads the sole `.in` file there (or under `MAKEFUN_INPUT_DIR`)
and writes `/output/<id>.out` (or under `MAKEFUN_OUTPUT_DIR`).
