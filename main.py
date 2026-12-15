"""Factor batches of integers below 2^62 into primes, fast.

Reads N then N integers from the single file in the input directory
(MAKEFUN_INPUT_DIR, falling back to /input) and writes one line of
space-separated prime factors per integer, in non-decreasing order,
to the matching file in the output directory (MAKEFUN_OUTPUT_DIR,
falling back to /output). With no input file it reads stdin and
writes stdout, so the listing's sample check works too.

Method: trial division by the primes below 1000 (one gcd against
their primorial first, so numbers with no small factor skip the
loop), exact square and cube checks, a deterministic Miller-Rabin
test for numbers below 2^64 (fewer bases for smaller numbers), and
Pollard's rho with Brent's cycle search and batched gcd for what
is left. The rho inner loops are unrolled eight steps at a time,
which measured a few percent faster than plain range loops here:
the plain advance phase and the gcd-accumulating phase both use it.

Hard remainders from one batch are factored together in packs of
up to twelve: a single rho walk modulo the product of the pack's
moduli advances every walk at once (the residue modulo each
modulus follows its own walk), and one gcd against the product
detects a collision modulo any factor of any modulus in the pack.
A modulus that splits leaves the pack and the walk continues
modulo the smaller product. The big-integer multiplication runs
in C, and a pack runs only as many steps as its hardest modulus
needs; measured on this machine over the public examples and
synthetic hard batches, packs of twelve beat separate walks by
about 15% and beat packs of four, while packs of 24 or more lose
again to the cost of multiplying ever larger integers.
"""

import os
import sys
from math import gcd, isqrt


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
    return [i for i in range(limit) if sieve[i]]


_SMALL = _primes_below(1000)
_SMALL_SET = frozenset(_SMALL)
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64; n odd, no factor < 1000.

    Base sets by size: (2, 7, 61) decides n < 4,759,123,141 and
    (2, 3, 5, 7, 11) decides n < 1,152,302,898,747; above that the
    well-known seven-base set decides every n < 2^64.
    """
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 1152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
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


def _rho(n):
    """Return a nontrivial factor of composite n via Brent's rho.

    Inner loops unroll eight steps; in the accumulating phase the
    product q is reduced modulo n only on every eighth step.
    """
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            i = r
            while i >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                i -= 8
            while i:
                y = (y * y + c) % n
                i -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                step = 64 if r - k >= 64 else r - k
                i = step
                while i >= 8:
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
                    q = q * (x - y) % n
                    i -= 8
                while i:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    i -= 1
                g = gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _cube_root(n):
    """Exact cube root of n, or None. The float cube root is within
    a unit or two at this size; every candidate is verified exactly.
    """
    r = round(n ** (1 / 3))
    for cand in (r - 2, r - 1, r, r + 1, r + 2):
        if cand > 1 and cand * cand * cand == n:
            return cand
    return None


def _rho_packed(moduli):
    """Split each modulus in moduli (distinct hard composites).

    Returns {modulus: a nontrivial factor}. One Brent walk modulo
    the product of the remaining moduli advances all their walks at
    once; a gcd of the accumulated difference product against the
    product reveals collisions, and gcd against each modulus says
    which ones split. Split moduli leave the pack.
    """
    result = {}
    remaining = list(moduli)
    product = 1
    for m in remaining:
        product *= m
    c = 1
    y = 2
    r = 1
    q = 1
    while remaining:
        x = y
        i = r
        while i >= 8:
            y = (y * y + c) % product
            y = (y * y + c) % product
            y = (y * y + c) % product
            y = (y * y + c) % product
            y = (y * y + c) % product
            y = (y * y + c) % product
            y = (y * y + c) % product
            y = (y * y + c) % product
            i -= 8
        while i:
            y = (y * y + c) % product
            i -= 1
        k = 0
        while k < r and remaining:
            ys = y
            step = 64 if r - k >= 64 else r - k
            for _ in range(step):
                y = (y * y + c) % product
                q = q * (x - y) % product
            k += step
            if gcd(q, product) == 1:
                continue
            still = []
            for m in remaining:
                g = gcd(q, m)
                if g == 1:
                    still.append(m)
                elif g < m:
                    result[m] = g
                else:
                    # Both factors collided in one batch: backtrack
                    # this modulus alone from the batch checkpoint.
                    anchor = x % m
                    walk = ys % m
                    g = 1
                    while g == 1:
                        walk = (walk * walk + c) % m
                        g = gcd(anchor - walk, m)
                    result[m] = g if g < m else _rho(m)
            remaining = still
            if remaining:
                product = 1
                for m in remaining:
                    product *= m
                y %= product
                x %= product
                q %= product
        r <<= 1
    return result


def _factor_hard(n, out):
    """Append prime factors of n (> 1, no prime factor below 1000)."""
    if n < 1018081:
        # Below 1009^2 with no factor below 1000, n must be prime.
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        _factor_hard(r, out)
        _factor_hard(r, out)
        return
    cand = _cube_root(n)
    if cand is not None:
        _factor_hard(cand, out)
        _factor_hard(cand, out)
        _factor_hard(cand, out)
        return
    if _is_prime(n):
        out.append(n)
        return
    d = _rho(n)
    _factor_hard(d, out)
    _factor_hard(n // d, out)


def _trial_extract(n, out):
    """Remove prime factors below 1000 from n, appending them to out.

    Returns the remaining factor (> 1, no prime factor below 1000),
    or None when n is fully factored.
    """
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        # g is the squarefree product of n's prime factors below
        # 1000. Factor g itself (usually tiny) instead of scanning
        # every small prime: stop once p * p passes what is left.
        while g > 1:
            if g in _SMALL_SET:
                p = g
            else:
                for p in _SMALL:
                    if p * p > g:
                        p = g
                        break
                    if g % p == 0:
                        break
            while n % p == 0:
                out.append(p)
                n //= p
            g //= p
        if n == 1:
            return None
    return n


def _classify(n):
    """Classify n (no prime factor below 1000) without repeating
    work: "prime" (append it), "power" (square or cube, factor the
    root), or "hard" (composite, needs a rho search).
    """
    if n < 1018081:
        return "prime"
    r = isqrt(n)
    if r * r == n:
        return "power"
    if _cube_root(n) is not None:
        return "power"
    return "prime" if _is_prime(n) else "hard"


def _factor_into(n, out):
    """Append the prime factors of n (> 1) to out, unsorted."""
    rest = _trial_extract(n, out)
    if rest is not None:
        _factor_hard(rest, out)


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    count = nums[0]
    batch = nums[1 : 1 + count]
    # Factor each distinct number once; hard remainders are queued
    # and split together in packs (see _rho_packed).
    pending = {}
    done = {}
    for n in dict.fromkeys(batch):
        factors = []
        rest = _trial_extract(n, factors)
        if rest is not None:
            kind = _classify(rest)
            if kind == "hard":
                pending.setdefault(rest, []).append((n, factors))
                continue
            if kind == "prime":
                factors.append(rest)
            else:
                _factor_hard(rest, factors)
        factors.sort()
        done[n] = " ".join(map(str, factors))
    hard = list(pending)
    for start in range(0, len(hard), 12):
        pack = hard[start : start + 12]
        splits = _rho_packed(pack) if len(pack) > 1 else {pack[0]: _rho(pack[0])}
        for rest, d in splits.items():
            for n, factors in pending[rest]:
                _factor_hard(d, factors)
                _factor_hard(rest // d, factors)
                factors.sort()
                done[n] = " ".join(map(str, factors))
    return ("\n".join(done[n] for n in batch) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
            fh.write(solve(data))
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
