# crack-128-big-numbers

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/WaterRainCat/crack-128-big-numbers/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/WaterRainCat/crack-128-big-numbers/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

An entry for the make.fun **Crack 128 Big Numbers: Fastest Python
Factorer**: factor up to 128 integers, each between 2 and 2^62 - 1,
writing each number's prime factors in non-decreasing order, one
line per number. Among entries that pass every hidden test, the
least CPU time wins, so the program is built around doing the
cheapest decisive test first and never paying for a slower one
when a faster one already settled the number.

## Run

```sh
python3 -P -s main.py
```

This reads the single file in `/input` (`<id>.in`: a count N, then N
integers, one per line) and writes `/output/<id>.out`. Set
`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` to use other directories:

```sh
MAKEFUN_INPUT_DIR=/tmp/in MAKEFUN_OUTPUT_DIR=/tmp/out python3 -P -s main.py
cat /tmp/out/*.out
```

Standard library only (`os` and `math`), no network, deterministic
output. See `IDEA.md` for the design choices and the alternatives
that were measured and rejected.

## How it factors

1. Factors of 2 come off with a trailing-zero bit trick; the odd
   primes below 50 are trial-divided, which strips repeated small
   factors from smooth numbers directly.
2. A single `gcd` against the primorial of all primes up to 3000
   (built lazily with a bytearray sieve and a product tree) splits
   off any remaining prime factor up to 3000 in one C-level call,
   instead of hundreds of Python-level trial divisions.
3. Perfect squares (`math.isqrt`) and perfect cubes (float root
   corrected by exact integer steps) are split immediately, so
   prime powers never reach Pollard's rho.
4. Primality is deterministic Miller-Rabin: a few small prime bases
   below the known strong-pseudoprime thresholds, and Sinclair's
   seven bases above them, which decide every n < 2^64 - including
   the strong pseudoprimes and Carmichael numbers a weaker test
   would misjudge.
5. What is left is composite with two large factors and goes to
   Pollard's rho with Brent's cycle search: batched gcd every 128
   steps, the inner loop unrolled eightfold, deterministic
   polynomial parameters so repeated runs are byte-identical.

Repeated inputs are answered from a cache.
