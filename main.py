"""Divisor-sum sprint: exact sigma(X) for up to 128 integers below 2^62.

Plan, cheapest test first:
  1. Strip prime factors up to 1000 with primorial gcd chunks (the gcd
     itself runs in C, so a whole chunk of primes costs one call).
  2. Deterministic Miller-Rabin settles prime remainders.
  3. A square remainder is reduced to its root (exponents double).
  4. The composite remainders that survive are factored together:
     one Pollard-Brent walk modulo the product of a group of them
     advances every number in the group per Python-level step, and a
     batched gcd tells us which numbers just split.  A lone survivor
     (or a number whose two factors collide in the same batch) falls
     back to a plain single-number Brent walk.
Everything is deterministic: fixed polynomial, fixed seeds, no clock,
no randomness, so repeated runs write identical bytes.
"""

import os
from math import gcd, isqrt


def _primorial_chunks(limit=1000):
    """Primes up to `limit`, grouped so each group's product fits in
    62 bits.  Returns [(product, [primes...]), ...]."""
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            start = i * i
            sieve[start:limit + 1:i] = b"\x00" * ((limit - start) // i + 1)
    chunks = []
    product = 1
    group = []
    for p in range(2, limit + 1):
        if sieve[p]:
            if product * p >= 1 << 62:
                chunks.append((product, group))
                product = 1
                group = []
            product *= p
            group.append(p)
    if group:
        chunks.append((product, group))
    return chunks


CHUNKS = _primorial_chunks()

# Deterministic Miller-Rabin bases: {2, 7, 61} is exact below
# 4,759,123,141; the seven-base set is exact below 2^64.
_BASES_SMALL = (2, 7, 61)
_BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    bases = _BASES_SMALL if n < 4759123141 else _BASES_BIG
    for a in bases:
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


def rho_one(n):
    """One nontrivial factor of composite n, Pollard-Brent with the
    gcd batched over 128 steps.  Restarts with the next polynomial
    constant if a walk collapses onto n itself."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        q = 1
        r = 1
        g = 1
        while g == 1 and r <= 1 << 23:
            x = y
            done = 0
            while done < r:
                batch = 128 if r - done > 128 else r - done
                for _ in range(batch):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                done += batch
                g = gcd(q, n)
                q = 1
                if g > 1:
                    break
            r <<= 1
        if 1 < g < n:
            return g
        c += 1


def factor_full(n, out, mult=1):
    """Merge the prime factorisation of n into dict `out`, scaling
    every exponent by `mult`.  n's prime factors are all > 1000
    (small ones were stripped before this is ever called), except
    that n itself may be a prime power."""
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + mult
        return
    root = isqrt(n)
    if root * root == n:
        factor_full(root, out, mult * 2)
        return
    d = rho_one(n)
    factor_full(d, out, mult)
    factor_full(n // d, out, mult)


def batch_factor(items):
    """Factor every (remainder, out_dict, exponent_multiplier) item.

    Distinct remainders are walked in groups of at most five under
    one modulus (their product): the walk y -> y^2 + c modulo the
    product projects onto the same walk modulo each remainder, so a
    single Python step advances the whole group.  Every 128 steps a
    gcd of the accumulated differences against the product reveals
    which remainders have split.  Those leave the group, but the
    Brent snapshot and block length are kept (both reduced modulo
    the survivors' product), so the survivors' progress toward
    their own collisions is never thrown away."""
    targets = {}
    order = []
    for rem, out, mult in items:
        if rem in targets:
            targets[rem].append((out, mult))
        else:
            targets[rem] = [(out, mult)]
            order.append(rem)

    def finish(m, d):
        template = {}
        factor_full(d, template)
        factor_full(m // d, template)
        for out, mult in targets[m]:
            for p, e in template.items():
                out[p] = out.get(p, 0) + e * mult

    # Smallest remainders first: they tend to split earliest, so
    # their groups finish (and stop costing steps) soonest.
    order.sort()
    for start in range(0, len(order), 5):
        alive = order[start:start + 5]
        c = 1
        y = 2
        r = 1
        q = 1
        modulus = 1
        for m in alive:
            modulus *= m
        while alive:
            x = y
            done = 0
            while done < r and alive:
                batch = 128 if r - done > 128 else r - done
                for _ in range(batch):
                    y = (y * y + c) % modulus
                    q = q * (x - y) % modulus
                done += batch
                g = gcd(q, modulus)
                q = 1
                if g > 1:
                    still = []
                    for m in alive:
                        d = gcd(g, m)
                        if d == 1:
                            still.append(m)
                        elif d < m:
                            finish(m, d)
                        else:
                            # Both factors collided inside one
                            # batch; split this one on its own.
                            finish(m, rho_one(m))
                    alive = still
                    if alive:
                        modulus = 1
                        for m in alive:
                            modulus *= m
                        y %= modulus
                        x %= modulus
            r <<= 1
            if r > 1 << 23 and alive:
                # Walk ran absurdly long without finishing: restart
                # it on the next polynomial rather than spin forever.
                c += 1
                y = 2
                r = 1
                q = 1


def solve(xs):
    jobs = []          # (position, factor dict) per input, in order
    seen = {}          # X -> factor dict, so repeats are free
    pending = []       # composite remainders for the batch walk
    for x in xs:
        out = seen.get(x)
        if out is not None:
            jobs.append(out)
            continue
        out = {}
        seen[x] = out
        jobs.append(out)
        rem = x
        prime_rem = False
        for product, group in CHUNKS:
            if gcd(rem, product) > 1:
                for p in group:
                    if rem % p == 0:
                        e = 0
                        while rem % p == 0:
                            rem //= p
                            e += 1
                        out[p] = e
                        if rem == 1:
                            break
                if rem == 1:
                    break
            # Every prime up to group[-1] has now been tested against
            # rem; a composite rem would need a factor <= sqrt(rem).
            if rem <= group[-1] * group[-1]:
                prime_rem = True
                break
        if rem == 1:
            continue
        if prime_rem or is_prime(rem):
            out[rem] = out.get(rem, 0) + 1
            continue
        root = isqrt(rem)
        if root * root == rem:
            if is_prime(root):
                out[root] = out.get(root, 0) + 2
            else:
                pending.append((root, out, 2))
            continue
        pending.append((rem, out, 1))
    if pending:
        batch_factor(pending)
    lines = []
    for out in jobs:
        sigma = 1
        for p, e in out.items():
            sigma *= p + 1 if e == 1 else (pow(p, e + 1) - 1) // (p - 1)
        lines.append(str(sigma))
    return lines


def main():
    try:
        names = [nm for nm in os.listdir("/input") if nm.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        ident = name[:-3]
    else:
        # Local runs only: the grader always provides /input/<id>.in.
        import sys
        data = sys.stdin.buffer.read()
        ident = None
    nums = list(map(int, data.split()))
    if not nums:
        return
    lines = solve(nums[1:1 + nums[0]])
    text = "\n".join(lines) + "\n"
    if ident is None:
        import sys
        sys.stdout.write(text)
    else:
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + ident + ".out", "w") as fh:
            fh.write(text)


main()
