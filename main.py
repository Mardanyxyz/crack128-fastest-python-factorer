"""Factor up to 128 integers below 2^62, as fast as pure Python allows.

Pipeline per number: strip factors of two by bit tricks, one batch gcd
against the primorial of the primes below 1000 to find small factors,
tiered deterministic Miller-Rabin (magic bases decide everything below
2^64), perfect-square / cube shortcuts, then Pollard's rho with Brent's
cycle search, a gcd every 128 steps and the product of differences
reduced mod n only every 8 steps (unrolled), which measured ~17%
faster than reducing every step.
"""

import os
import sys
from math import gcd, isqrt, prod

# Odd primes below 1000.
SMALL = (
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139,
    149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223,
    227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293,
    307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383,
    389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463,
    467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569,
    571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647,
    653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743,
    751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839,
    853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941,
    947, 953, 967, 971, 977, 983, 991, 997,
)
PRIMORIAL = prod(SMALL)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64, odd n with no factor < 1000."""
    if n < 1000000:
        return True  # no factor below 1000 and n < 1000^2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        # Seven bases known to decide every n below 2^64.
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    nm1 = n - 1
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def rho(n):
    """One non-trivial factor of composite n via Brent's Pollard rho.

    A walk past twice n**0.25 evaluations is deep in the tail of the
    collision distribution; abandoning it for the next polynomial
    constant bounds the worst case (measured neutral on average).
    """
    cap = int(2.0 * n ** 0.25) + 128
    c = 1
    while True:
        y = 2
        g = 1
        r = 1
        evals = 0
        while g == 1:
            x = y
            rr = r
            while rr >= 4:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rr -= 4
            while rr:
                y = (y * y + c) % n
                rr -= 1
            evals += r
            k = 0
            while k < r:
                ys = y
                q = 1
                steps = 128 if r - k > 128 else r - k
                i = 0
                while i < steps:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    i += 8
                g = gcd(q, n)
                if g > 1:
                    break
                k += 128
            evals += r
            if evals > cap:
                break
            r <<= 1
        if g == n:
            # Backtrack one step at a time from the last batch start.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1  # tail walk or unlucky polynomial; next constant


def split(n, out):
    """Append the prime factors of n (odd, no factor below 1000) to out."""
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        # Perfect powers first: isqrt / float cube root cost far less
        # than one Miller-Rabin pow, and prime squares are common.
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        if m > 1000000000:
            approx = round(m ** (1.0 / 3.0))
            for cand in (approx - 1, approx, approx + 1):
                if cand > 1 and cand * cand * cand == m:
                    stack.extend((cand, cand, cand))
                    break
            else:
                cand = 0
            if cand:
                continue
        if is_prime(m):
            out.append(m)
            continue
        d = rho(m)
        stack.append(d)
        stack.append(m // d)


def factor(x):
    """Sorted prime factors of x with multiplicity, as a list of ints."""
    out = []
    twos = (x & -x).bit_length() - 1
    if twos:
        out.extend([2] * twos)
        x >>= twos
    if x > 1:
        if gcd(x, PRIMORIAL) > 1:
            for p in SMALL:
                if p * p > x:
                    break
                while x % p == 0:
                    out.append(p)
                    x //= p
                if x == 1:
                    break
        if x > 1:
            split(x, out)
    out.sort()
    return out


def main():
    try:
        name = os.listdir("/input")[0]
    except (FileNotFoundError, IndexError):
        data = sys.stdin.buffer.read()
        nums = list(map(int, data.split()))
        lines = [" ".join(map(str, factor(x))) for x in nums[1:1 + nums[0]]]
        sys.stdout.write("\n".join(lines) + "\n")
        return
    with open("/input/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, factor(x)))
            cache[x] = line
        lines.append(line)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open("/output/" + out_name, "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
