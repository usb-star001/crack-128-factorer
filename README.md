# Crack 128 Factorer

[![make.fun bounty](https://img.shields.io/badge/make.fun-bounty-blue)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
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
  prime powers ≤ 2000), evaluated once per CRT-packed group of 8 residuals
  with a single modular exponentiation.
- **Shared-factor batch GCD**: a pairwise-gcd pass extracts any prime factor
  shared between residuals before packing.
- **CRT-packed Pollard-Brent rho**: up to 4 Brent walks run packed into one
  integer modulo the product of their moduli, with batched gcd (every 256
  steps), unrolled inner loops, slot refill as walks finish, and exact
  backtracking when a batch gcd collapses. Fallback solo Brent (batch 512,
  gcd product reduced every 4 steps) finishes single leftovers. All choices
  are deterministic (fixed polynomial x²+1, fixed starts), so two runs write
  byte-identical output.
- Duplicate inputs are factored once and reused.

`table.bin` holds the primes below 1e6 (uint32 array), the five chunk
primorials and every 256-prime block primorial; it is read by full path next
to `main.py`.

## Verification

- The published sample (`360`, `999999937`, `1000000016000000063`) passes.
- All 4 public kit examples (ex1-brief, ex2-edges, p1-practice, p2-full)
  match the reference outputs byte for byte.
- Cross-checked against an independent reference factorer (trial division to
  1e6 + Floyd rho + 13-base Miller-Rabin, test harness only) on 173 generated
  cases plus a hidden-test-like 128-number batch: 62-bit primes, 31-bit
  semiprimes, prime squares/cubes/powers, Carmichael numbers, published
  strong pseudoprimes, smooth numbers, primorials, batches sharing a prime
  factor, 2^62−1 and neighbours, N=1, duplicates. Every output matched the
  reference exactly, multiplied back to the input, and listed only primes in
  non-decreasing order. Two runs produce byte-identical output.
- Local timings (Python 3.12, shared VM; grader runs Python 3.13): a
  hidden-test-like batch of 128 numbers (5 semiprimes with both factors above
  2^28, 6 more above 2^24, the rest mixed kinds) factors in ~0.18 s CPU,
  well under the 0.75 s per-case cap; 128 primes near 2^62 take ~0.05 s.

## Run

The grader runs `python3 -P -s main.py` with the case at `/input/<id>.in`;
the program reads the sole `.in` file there (or under `MAKEFUN_INPUT_DIR`)
and writes `/output/<id>.out` (or under `MAKEFUN_OUTPUT_DIR`).
