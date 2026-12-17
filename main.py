#!/usr/bin/env python3
"""Divisor Sum Sprint: fastest Python sigma.

Input: N (1..128), then N integers X under 2^62.
Output: sigma(X), the sum of all positive divisors,
one per line. Sigma is multiplicative, so the whole
problem is factoring fast: trial-divide by small
primes first (most random composites die there),
then deterministic Miller-Rabin for 64-bit integers
to certify primes, then Brent's Pollard rho with
batched gcd for the stubborn semiprimes. Each prime
power p^e contributes (p^(e+1)-1)/(p-1) to the
product. No randomness that can vary between runs:
rho polynomials are seeded from the number itself,
so timing runs are reproducible and a bad seed for
one X cannot poison the next.
"""

import sys
from math import gcd, isqrt

# Revision: perfect squares split before rho, so a
# squared prime never sends the search in circles.
SMALL_PRIMES = []
_sieve = [True] * 1000
for _i in range(2, 1000):
    if _sieve[_i]:
        SMALL_PRIMES.append(_i)
        for _j in range(_i * _i, 1000, _i):
            _sieve[_j] = False

# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_rho(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    seed = n % 1000003 + 2
    while True:
        y = seed
        c = seed % 97 + 1
        m = 128
        g = 1
        r = 1
        q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        seed += 1


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    root = isqrt(n)
    if root * root == n:
        factor(root, out)
        factor(root, out)
        return
    d = pollard_rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    if x == 1:
        return 1
    factors = {}
    n = x
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            factors[p] = factors.get(p, 0) + 1
            n //= p
    if n > 1:
        factor(n, factors)
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    data = sys.stdin.read().split()
    if not data:
        return
    count = int(data[0])
    values = [int(v) for v in data[1:1 + count]]
    sys.stdout.write("\n".join(str(sigma(v)) for v in values) + "\n")


if __name__ == "__main__":
    main()
