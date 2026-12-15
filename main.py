# SPDX-License-Identifier: MIT
"""Sum of divisors for up to 128 integers below 2^62.

Trial division by small primes, deterministic Miller-Rabin for
64-bit integers, and Pollard's rho with Brent's cycle search.
"""
import os
import sys
from math import gcd, isqrt

# Primes below 1000, by a small sieve.
SIEVE = bytearray(b"\x01") * 1000
SIEVE[:2] = b"\x00\x00"
for i in range(2, 32):
    if SIEVE[i]:
        SIEVE[i * i :: i] = b"\x00" * len(SIEVE[i * i :: i])
SMALL = [i for i in range(1000) if SIEVE[i]]
# Bases deciding primality for every integer below 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    for p in SMALL:
        if p * p > n:
            return True
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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
    """Return a nontrivial factor of composite n (Brent's rho)."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1  # this polynomial closed without a factor; retry


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(n):
    out = {}
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        if n == 1:
            break
    if n > 1:
        factor(n, out)
    total = 1
    for p, e in out.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    try:
        name = os.listdir("/input")[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
    except OSError:
        name = None
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    cache = {}
    lines = []
    for x in nums[1 : 1 + nums[0]]:
        if x not in cache:
            cache[x] = str(sigma(x))
        lines.append(cache[x])
    text = "\n".join(lines) + "\n"
    if name is None:
        sys.stdout.write(text)
    else:
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as f:
            f.write(text)


if __name__ == "__main__":
    main()
