"""Compute the rank derivative from the first wrapping instead of Ward equations."""

from columns import ctx, exact, q, t, one, zero, verify
from operator_moments import gen, ratio, shapes, splits
from functools import cache
from math import factorial, prod
import sys
from collections import Counter
from flint import fmpq as QQ


@cache
def rats(a):
    return sum(v * q**i for i, v in ratio(a).items())


@cache
def log(a):
    return QQ(
        (-1) ** (len(a) - 1) * factorial(len(a) - 1),
        prod(factorial(m) for m in Counter(a).values()),
    )


@cache
def half(h):
    if not h:
        return t * t * (1 - q * q) + (t - 1) ** 2 * q * q
    return (t - 1) * (t - q * q) * q**h


def convert(a):
    """Logarithmic derivative of the stable series and normalized rank insertion."""
    d = sum(a)
    n = d // 2
    weight = QQ(0)
    norms = zero
    fixed = zero
    for b, c in splits(a):
        j = sum(c)
        r = rats(b) * rats(c)
        if j == n:
            weight += log(b) * log(c)
        norms += half(abs(n - j)) * r
        fixed += (-1) ** j * r
    first = d * log(a)
    second = QQ(n * n) * weight
    assert int(first) == first and int(second) == second, (a, first, second)
    first = int(first) * (1 + q**n) * (1 - t**n)
    second = int(second) * (1 - q**n) * (1 + t**n)
    mom = first + second
    jet = exact(
        (q - t) * ((1 + t) * norms + (1 - t) * (t * t - q * q) * fixed),
        2 * (1 - q) * (1 - q * q),
    )
    return mom, jet


@cache
def scales(n, h):
    f = prod((1 - t ** (2 * j) for j in range(n - h + 1, n + 1)), start=one)
    return exact(f, 1 - t ** (2 * h)), exact(f, 1 - t * t) * t ** (n - h)


def build(d, n, mats, conv):
    for a in shapes(d, n + 1):
        conv[a] = convert(a)
        m = w = zero
        for b, c in splits(a):
            if not b or sum(b) % 2:
                continue
            x, y = conv[b]
            h = sum(b) // 2
            u, v = scales(d // 2, h)
            m += mats[c][0] * x * u
            w += mats[c][0] * y * v
        mats[a] = (exact(m, ctx.constant(d)), w)


def top(a):
    """Top type A operator at q inverse and t inverse, cleared by q**d."""
    d = sum(a)
    mm = {}
    for b, c in splits(a):
        if not b:
            continue
        r = ratio(b)
        x = sum(q ** (d - i) * v for i, v in r.items())
        for z, y in gen(c, sum(b)):
            mt = poly(tuple(map(int, y.coeffs())))
            f = x * mt
            mm[z] = mm.get(z, zero) + f
    return {z: v for z, v in mm.items() if v}


@cache
def poly(y):
    return ctx.from_dict({(0, i): int(c) for i, c in enumerate(y) if c})


def solve(n):
    mats = {(): (one, zero)}
    conv = {}
    stable = {(): one}
    for d in range(2, 2 * n + 1, 2):
        build(d, n, mats, conv)
        data = {}
        rows = {}
        vals = {}
        for a in shapes(d, n + 1):
            v, w = mats[a]
            data[a] = v * t**d, w * t ** (d // 2 - 1)
            mm = top(a)
            vals[a] = mm.pop(a)
            assert vals[a] and all(b < a for b in mm)
            rows[a] = mm
        verify(data, rows, vals, stable, d)


if __name__ == "__main__":
    solve(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
