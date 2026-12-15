"""Crack 128 Big Numbers: fastest Python factorer.

Reads the single input file in $MAKEFUN_INPUT_DIR (default /input),
factors each of the up to 128 integers (2 <= X <= 2^62 - 1) and writes
the prime factors, non-decreasing with multiplicity, one line per X,
to the matching .out file in $MAKEFUN_OUTPUT_DIR (default /output).

Pipeline per number, cheapest test first:

1. Strip factors of 2 with a trailing-zero bit trick, then trial
   divide by the odd primes below 50 (extracts repeated small
   factors of smooth numbers directly).
2. One gcd against the primorial of all primes up to 3000 (built
   lazily by a bytearray sieve plus a product tree).  This is a
   single C-level gcd instead of hundreds of Python-level trial
   divisions, and it splits off every prime factor up to 3000.
3. Perfect-square check via math.isqrt and perfect-cube check via a
   float cube root corrected by integer steps, so prime squares and
   cubes never reach Pollard's rho.
4. Deterministic Miller-Rabin.  Below known strong-pseudoprime
   thresholds a few small prime bases decide primality; above them
   the seven Sinclair bases decide every n < 2^64, which covers the
   strong pseudoprimes and Carmichael numbers in the tests.
5. Pollard's rho with Brent's cycle search, batched gcd every 128
   steps and the inner loop unrolled eightfold, with deterministic
   polynomial parameters (x^2 + c for c = 1, 2, ...) so repeated
   runs write identical bytes.

Repeated inputs are answered from a cache.  Only os and math are
imported, to keep interpreter start-up (counted in the time cap)
as small as possible.
"""

import os
from math import gcd, isqrt

_SMALL_ODD = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
# Sinclair's seven bases: deterministic Miller-Rabin for n < 2^64.
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_PRIMORIAL_BOUND = 3000

_primorial = None  # product of all primes <= _PRIMORIAL_BOUND
_primes = None     # those primes, for the all-small-factors case


def _build_primorial():
    global _primorial, _primes
    bound = _PRIMORIAL_BOUND
    sieve = bytearray(b"\x01") * (bound + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(bound) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * ((bound - i * i) // i + 1)
    primes = []
    i = sieve.find(1, 2)
    while i != -1:
        primes.append(i)
        i = sieve.find(1, i + 1)
    _primes = primes
    # Product tree: pairwise multiplication keeps the big-int work
    # balanced instead of multiplying one huge accumulator 430 times.
    level = list(primes)
    while len(level) > 1:
        level = [level[i] * level[i + 1] if i + 1 < len(level) else level[i]
                 for i in range(0, len(level), 2)]
    _primorial = level[0]


def _is_prime(n):
    """Deterministic Miller-Rabin; caller guarantees n >= 3001**2,
    odd, and free of prime factors <= 3000 (so every base below
    is < n and coprime to n)."""
    # Deterministic base sets by size (Jaeschke; Sorenson &
    # Webster).  The caller has already handled n < 3001**2, so
    # every base here is < n and coprime to n.  Bases (2, 7, 61)
    # decide every n < 2**32 with three rounds instead of five;
    # the smallest strong pseudoprimes to the first k prime bases
    # set the next thresholds: 2152302898747 (2,3,5,7,11) and
    # 3474749660383 (2,3,5,7,11,13), the latter saving one round
    # over the seven Sinclair bases in its band.
    if n < 4294967296:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _rho(n):
    """Pollard's rho with Brent's cycle search; n composite, odd,
    no prime factor <= 3000.  Returns a proper factor."""
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        while g == 1:
            x = y
            # Advance y by r steps.
            rr = r
            while rr >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rr -= 8
            while rr:
                y = (y * y + c) % n
                rr -= 1
            # Compare the next r values against x, one gcd per
            # block of 128.  q is reset per block so a factor found
            # in one block cannot combine with the cofactor from a
            # later block into a useless gcd of n.  The sign of
            # (x - y) does not matter: q is taken mod n each step.
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                lim = 128 if r - k > 128 else r - k
                while lim >= 8:
                    y = (y * y + c) % n; q = q * (x - y) % n
                    y = (y * y + c) % n; q = q * (x - y) % n
                    y = (y * y + c) % n; q = q * (x - y) % n
                    y = (y * y + c) % n; q = q * (x - y) % n
                    y = (y * y + c) % n; q = q * (x - y) % n
                    y = (y * y + c) % n; q = q * (x - y) % n
                    y = (y * y + c) % n; q = q * (x - y) % n
                    y = (y * y + c) % n; q = q * (x - y) % n
                    lim -= 8
                while lim:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    lim -= 1
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # The block caught both factors at once; replay it one
            # step at a time to separate them.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # unlucky polynomial; retry deterministically


def _factor(n):
    """Sorted prime factors of n, with multiplicity."""
    out = []
    stack = [n]
    while stack:
        m = stack.pop()
        if m % 2 == 0:
            tz = (m & -m).bit_length() - 1
            out.extend([2] * tz)
            m >>= tz
            if m == 1:
                continue
        for p in _SMALL_ODD:
            if p * p > m:
                break
            if m % p == 0:
                while True:
                    out.append(p)
                    m //= p
                    if m % p:
                        break
                if m == 1:
                    break
        if m == 1:
            continue
        if m < 2809:
            # Trial division up to 47 left m < 53^2: m is prime.
            out.append(m)
            continue
        if _primorial is None:
            _build_primorial()
        g = gcd(m, _primorial)
        if g > 1:
            if g == m:
                # Every prime factor is <= 3000; finish by trial
                # division with the sieved prime list.
                for p in _primes:
                    if p * p > m:
                        break
                    if m % p == 0:
                        while True:
                            out.append(p)
                            m //= p
                            if m % p:
                                break
                        if m == 1:
                            break
                if m > 1:
                    out.append(m)
                continue
            stack.append(g)
            stack.append(m // g)
            continue
        if m < 9006001:
            # gcd(m, primorial) == 1, so m has no prime factor
            # <= 3000; a composite m would have one <= sqrt(m),
            # hence m < 3001**2 is prime.  This skips the square
            # and cube checks and Miller-Rabin for mid-sized
            # primes and cofactors.
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        # Perfect cube?  The float root of a 62-bit m is within 1
        # of the true root; correct it with exact integer steps.
        r = int(round(m ** (1 / 3)))
        while (r + 1) ** 3 <= m:
            r += 1
        while r ** 3 > m:
            r -= 1
        if r ** 3 == m:
            stack.append(r)
            stack.append(r)
            stack.append(r)
            continue
        if _is_prime(m):
            out.append(m)
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        numbers = list(map(int, f.read().split()))
    cache = {}
    lines = []
    for x in numbers[1:]:
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, _factor(x)))
            cache[x] = line
        lines.append(line)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
