"""Sigma(X), the sum of all positive divisors, for up to 128 X < 2^62.

Trial division strips small factors, deterministic Miller-Rabin
(bases valid below 2^64) decides primality, exact square roots split
perfect squares, and Brent's Pollard rho with batched gcds factors
the rest, retrying with a fresh constant when a run collapses.
Reads /input/<id>.in, writes /output/<id>.out; MAKEFUN_INPUT_DIR and
MAKEFUN_OUTPUT_DIR override those directories for local grading.
"""

from math import gcd, isqrt
from os import environ, listdir, makedirs

_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
          59, 61, 67, 71, 73, 79, 83, 89, 97)
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
        a %= n
        if a == 0:
            continue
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


def rho(n):
    """A nontrivial factor of composite n, by Brent's Pollard rho."""
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g < n:
            return g
        c += 1


def factor(n, fac):
    """Add the prime factorisation of n > 1 into the dict fac."""
    for p in _SMALL:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = fac.get(p, 0) + e
            if n == 1:
                return
    if n == 1:
        return
    if is_prime(n):
        fac[n] = fac.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        factor(r, sub)
        for p, e in sub.items():
            fac[p] = fac.get(p, 0) + 2 * e
        return
    d = rho(n)
    factor(d, fac)
    factor(n // d, fac)


def sigma(n):
    fac = {}
    factor(n, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    src = environ.get("MAKEFUN_INPUT_DIR", "/input")
    dst = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in listdir(src) if f.endswith(".in"))
    with open(f"{src}/{name}", "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        if x not in cache:
            cache[x] = sigma(x)
        lines.append(str(cache[x]))
    makedirs(dst, exist_ok=True)
    with open(f"{dst}/{name[:-3]}.out", "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
