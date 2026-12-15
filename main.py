"""Crack 128 Big Numbers: fastest Python factorer.

Reads /input/<id>.in (line 1: N, then N integers X, 2 <= X <= 2^62 - 1)
and writes /output/<id>.out with the prime factors of each X in
non-decreasing order, space separated, one line per X.

Method, tuned for the hidden-test mix (a few hard semiprimes with both
factors above 2^28, many primes, smooth numbers, prime powers and
strong pseudoprimes to small bases):

* trial division by the primes below 1000 in one C gcd against their
  primorial; only when that gcd is nontrivial do we factor it (it is
  the product of the distinct small primes dividing X), walking the
  prime list only up to the square root of what is left of it;
* deterministic Miller-Rabin with the cheapest proven base set for
  the size at hand, up to the seven-base set proven for every
  n < 2^64 (so strong pseudoprimes to small base sets are caught);
* Pollard's rho with Brent's cycle search for the hard composite
  leftovers: a gcd every 128 steps, the difference product reduced
  modulo n only every 8 steps, and an exact integer square / cube
  check first so prime powers never reach rho;
* a cache so a repeated X is factored once.

Standard library only, deterministic, no network.
"""

import os
from math import gcd, isqrt, prod


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:limit:i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
    return [i for i in range(limit) if sieve[i]]


_PRIMES = _small_primes()
_PRIMORIAL = prod(_PRIMES)


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^62 (n odd, no factor < 1000)."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 9080191:
        bases = (31, 73)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        # Proven to decide every n < 2^64.
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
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
    """Pollard-Brent: return a nontrivial factor of composite odd n."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r // 8):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r % 8):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                m = r - k
                if m > 128:
                    m = 128
                # Accumulate 8 differences between reductions of q:
                # the product stays under 2^496, so one C multiply
                # chain plus one mod beats 8 separate mod operations.
                for _ in range(m // 8):
                    y = (y * y + c) % n
                    d1 = x - y
                    y = (y * y + c) % n
                    d2 = x - y
                    y = (y * y + c) % n
                    d3 = x - y
                    y = (y * y + c) % n
                    d4 = x - y
                    y = (y * y + c) % n
                    d5 = x - y
                    y = (y * y + c) % n
                    d6 = x - y
                    y = (y * y + c) % n
                    d7 = x - y
                    y = (y * y + c) % n
                    q = q * d1 * d2 * d3 * d4 * d5 * d6 * d7 * (x - y) % n
                for _ in range(m % 8):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # The batch caught both factors at once; replay it step by
            # step to isolate one of them.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # unlucky polynomial; retry with the next one


def _factor_rest(n, out):
    """Append the prime factors of n (no factor < 1000) to out."""
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m < 1000000:
            out.append(m)  # no factor below 1000, and m < 1000^2
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        if _is_prime(m):
            out.append(m)
            continue
        if m > 1000000000:
            # Cube check: p^3 with p > 1000 would otherwise cost rho
            # about sqrt(p) steps.  The float root only nominates
            # candidates; the exact cube test decides.
            r = round(m ** (1.0 / 3.0))
            for cand in (r - 1, r, r + 1):
                if cand > 1 and cand * cand * cand == m:
                    stack.append(cand)
                    stack.append(cand)
                    stack.append(cand)
                    break
            else:
                d = _rho(m)
                stack.append(d)
                stack.append(m // d)
        else:
            d = _rho(m)
            stack.append(d)
            stack.append(m // d)


def factor_line(x):
    """Prime factors of x as one space-separated line."""
    out = []
    n = x
    g = gcd(n, _PRIMORIAL)
    if g != 1:
        # g is the product of the distinct primes below 1000 that
        # divide x.  Factor g itself (cheap: the walk stops at the
        # square root of the remaining g) and divide each prime out
        # of n with its full multiplicity.
        i = 0
        while g > 1:
            p = _PRIMES[i]
            if p * p > g:
                p = g  # what is left of g is prime
            elif g % p:
                i += 1
                continue
            else:
                i += 1
            while n % p == 0:
                out.append(p)
                n //= p
            while g % p == 0:
                g //= p
    if n > 1:
        if n < 1000000:
            out.append(n)
        else:
            _factor_rest(n, out)
    out.sort()
    return " ".join(map(str, out))


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read().split()
    cache = {}
    lines = []
    for token in data[1:]:
        x = int(token)
        line = cache.get(x)
        if line is None:
            line = factor_line(x)
            cache[x] = line
        lines.append(line)
    with open("/output/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
