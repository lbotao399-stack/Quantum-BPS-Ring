"""Check all odd shapes using Koornwinder Ward equations, independently of wrapping."""

import sys
from collections import Counter
from hashlib import sha256

from columns import (
    add,
    eigen,
    factors,
    leading,
    make,
    mul,
    one,
    plus,
    q,
    rm,
    shapes,
    simple,
    t,
    zero,
)


def check(s, data, digest):
    d = sum(s)
    left = right = zero, one
    for a, y, u in add(s, d):
        v, w = data[a]
        # All contents carry t**d. Moments carry L_lambda times the size scale.
        r = (1 - q) * t ** (d + 1) * w + (q - t) * q * y * v
        term = mul(u, (leading(s) * r, leading(a)))
        left = plus(left, simple(term))
    for a, (y, u) in rm(s, d):
        v, w = data[a]
        r = (1 - q) * t ** (d + 1) * w + (q - t) * t * y * v
        term = mul(u, (leading(s, True) * r * factors(d + 1, d - 1), leading(a, True)))
        right = plus(right, simple(term))
    assert left[0] * right[1] == left[1] * right[0], s
    digest.update(f"{s} {simple(left)}\n".encode())


def run(n):
    mats = {(): (one, zero)}
    data = {(): (one, zero)}
    for d in range(1, 2 * n + 1):
        rows, vals = make(mats, d, d)
        if d % 2:
            continue
        for a in rows:
            data[a] = eigen(mats, rows, vals, a)
        counts = Counter()
        digest = sha256()
        for s in shapes(d - 1):
            check(s, data, digest)
            counts[sum(s[::2]) - sum(s[1::2])] += 1
        print(d - 1, sorted(counts.items()), digest.hexdigest(), flush=True)


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
