# Crack 128 Big Numbers - design notes

The ranking is least CPU among entries that pass, with a 0.75 s
wall cap per test including interpreter start. The hidden tests mix
large primes, small-times-large products, a few hard semiprimes
(both factors above 2^26), prime powers, smooth numbers, uniform
draws, and numbers that weak primality tests misjudge. So the
program is a pipeline ordered by cost per decisive answer, and each
stage only sees numbers the cheaper stages could not settle.

## Choices

- **Trial division only below 50.** Its real job is extracting
  repeated small factors (2^61, 3^39, smooth numbers). Factors of 2
  use a trailing-zero bit trick instead of a division loop. Going
  further (the reference trial-divides below 1000) taxes every large
  prime with ~168 Python-level modulo operations before Miller-Rabin
  even starts; measured locally that is several times the cost of
  the primorial gcd below.
- **Primorial gcd up to 3000.** One `gcd(m, P)` where P is the
  product of all primes <= 3000 finds any prime factor in that
  range in a single C call. P is built lazily (bytearray sieve +
  product tree, well under a millisecond) so a test of one small
  number never pays for it. Larger bounds were measured and
  rejected: the gcd cost grows roughly linearly in the primorial's
  bit length, while the Pollard-rho work it saves only grows like
  the square root of the bound; 3000 sits near the crossover.
  When the gcd returns m itself (all factors small), the sieved
  prime list finishes the job by trial division.
- **Square and cube checks before Miller-Rabin.** `math.isqrt` is
  nearly free and instantly splits prime squares, which rho would
  otherwise spend ~sqrt(p) steps on. The cube check uses a float
  cube root corrected by exact integer steps (the float root of a
  62-bit number is within 1 of the true root), avoiding both the
  float-square-root trap for products of close primes above 2^53
  and a slow integer Newton iteration. Higher prime powers have a
  small base and are caught by the primorial gcd or finish quickly
  in rho.
- **Tiered deterministic Miller-Rabin.** `pow(a, d, n)` in C is the
  cheapest primality proof available, but seven bases on every
  prime still dominates a mostly-primes test. Below the known
  smallest-strong-pseudoprime thresholds (1373653, 25326001,
  3215031751, 2152302898747) two to five small prime bases decide
  primality - this covers the large-prime cofactor left after a
  small factor is split off, which is a common shape in the tests.
  Above the last threshold, Sinclair's seven bases decide every
  n < 2^64. Weaker sets (first 7 or 11 prime bases, bases 2/7/61,
  Fermat tests) are exactly what the hidden pseudoprime and
  Carmichael numbers are there to catch, so they were not used
  beyond their proven ranges.
- **Pollard-Brent rho, unrolled.** Brent's cycle search with a
  batched gcd every 128 steps, inner loops unrolled eightfold to
  cut interpreter overhead, `q` reset per block so factors from
  different blocks cannot combine into a useless gcd of n, and the
  sign of (x - y) left alone since q is reduced mod n each step.
  Parameters are deterministic (start 2, polynomials x^2 + c for
  c = 1, 2, ... on retry) so two runs write identical bytes.
  Floyd's variant and a gcd at every step both do strictly more
  work per collision; accumulating q without the mod step was
  measured slower (the accumulator grows into multi-limb
  multiplications); simultaneous multi-base Miller-Rabin in Python
  was measured slower than C `pow` per base.
- **Minimal start-up.** Only `os` and `math` are imported, input is
  parsed with `map(int, data.split())`, output is one joined write,
  and repeated inputs hit a cache. Start-up is inside the time cap
  and inside the CPU ranking, so it is treated as part of the
  algorithm.

## Correctness anchors

- 2^62 - 1 = 3 x 715827883 x 2147483647, 2^61 - 1 and 2^62 - 57
  prime, 561 and other Carmichael numbers composite, 2047 and
  3215031751 (strong pseudoprimes) composite, 3825123056546413051
  (strong pseudoprime to the first 11 prime bases) composite.
- Every output line multiplies back to its input with each factor
  prime and the line non-decreasing; verified locally on the public
  examples and on synthetic mixes shaped like the hidden tests,
  including 128-number worst-case mixes timed well under the cap.
