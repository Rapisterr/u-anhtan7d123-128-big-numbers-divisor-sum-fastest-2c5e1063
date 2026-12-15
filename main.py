import os
import sys
from math import gcd, isqrt

s = bytearray(b"\1") * 1000
s[0] = s[1] = 0
for i in range(2, 32):
    if s[i]:
        s[i * i:1000:i] = b"\0" * len(range(i * i, 1000, i))
PRIMES = [i for i in range(1000) if s[i]]
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    # Deterministic Miller-Rabin for n < 2^64 with these bases.
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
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


def rho(n):
    # Pollard-Brent; retry with the next polynomial constant if a
    # cycle closes without splitting n.
    c = 1
    while True:
        y = c + 1
        r = 1
        q = 1
        g = 1
        while g == 1 and r <= 1 << 22:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = 128 if r - k > 128 else r - k
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1


def factor(n, out):
    if n == 1:
        return
    if n < 1000000 or is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    p = rho(n)
    factor(p, out)
    factor(n // p, out)


def sigma(n):
    m = n
    out = {}
    for p in PRIMES:
        if p * p > m:
            break
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            out[p] = e
    else:
        factor(m, out)
        m = 1
    if m > 1:
        out[m] = out.get(m, 0) + 1
    total = 1
    for p, e in out.items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    names = os.listdir("/input") if os.path.isdir("/input") else []
    if names:
        with open("/input/" + names[0], "rb") as fh:
            data = fh.read().split()
    else:
        data = sys.stdin.buffer.read().split()
    cache = {}
    lines = []
    for tok in data[1:]:
        n = int(tok)
        if n not in cache:
            cache[n] = sigma(n)
        lines.append(str(cache[n]))
    text = "\n".join(lines) + "\n"
    if names:
        with open("/output/" + names[0][:-2] + "out", "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


main()
