"""Constant terms from the Koornwinder difference operator.

Polynomials use q (derivative), t (scalar), T=t**N (rank).
The flag B selects the odd orthogonal group. C uses B=False.
"""

from collections import Counter, defaultdict
from math import factorial, prod
from functools import cache

from flint import fmpz_mpoly_ctx, fmpz_poly

ctx = fmpz_mpoly_ctx.get(["q", "t", "T"])
q, t, T = ctx.gens()
one = ctx.constant(1)
var = fmpz_poly([0, 1])
unit = fmpz_poly([1])


@cache
def shapes(size, top=0):
    if not size:
        return ((),)
    return tuple(
        (r,) + tail
        for r in range(1, min(size, top or size) + 1)
        for tail in shapes(size - r, r)
    )


def merge(a, b):
    return tuple(sorted(a + b, reverse=True))


@cache
def splits(shape):
    if not shape:
        return (((), ()),)
    k = shape.count(shape[-1])
    return tuple(
        (a + (shape[-1],) * j, b + (shape[-1],) * (k - j))
        for a, b in splits(shape[:-k])
        for j in range(k + 1)
    )


@cache
def ratio(a):
    """Coefficient of a monomial in F(qz)/F(z), with the power of z omitted."""
    if not a:
        return {0: 1}
    c = Counter(a)
    length = len(a)
    w = (-1) ** (length - 1) * factorial(length - 1)
    b = prod(factorial(v) for v in c.values())
    c[0] = -length
    return {k: w * r // b for k, r in c.items()}


@cache
def shifts(a):
    """Difference of a reciprocal pair, keyed by inverse z power and q power."""
    if not a:
        return {}
    x = Counter()
    for b, c in splits(a):
        h = sum(c) - sum(b)
        for i, r in ratio(b).items():
            for j, s in ratio(c).items():
                x[h, i - j] += r * s
    return {(h, i): r for (h, i), r in x.items() if r}


@cache
def gen(m, n):
    """Entries of m_m H_n as a list of (shape, polynomial in t)."""
    if not n:
        return ((m, unit),)
    out = []
    for b in shapes(n + sum(m)):
        if len(b) < len(m) or any(i > j for i, j in zip(m, b)):
            continue
        h = expand(m, b)
        if h:
            out.append((b, h))
    return tuple(out)


@cache
def expand(m, b):
    """Coefficient of the monomial symmetric function indexed by b."""
    if not b:
        return unit if not m else fmpz_poly()
    if len(b) < len(m):
        return fmpz_poly()
    if not m:
        return (1 - var) ** len(b)
    if m[0] > b[0]:
        return fmpz_poly()
    a = (1 - var) * expand(m, b[1:])
    for idx, k in enumerate(m):
        if idx and k == m[idx - 1]:
            continue
        c = expand(m[:idx] + m[idx + 1 :], b[1:])
        if k < b[0]:
            c = c * (1 - var)
        a += c
    return a


def operator(shape, B):
    # all equations cleared by (qt)^d
    d = sum(shape)
    r = defaultdict(Counter)
    for m, a in splits(shape):
        for (h, i), co in shifts(a).items():
            # Extra residues at the two square roots of 1/t.
            if B and h % 2 == 1:
                base = (h - 1) // 2
                r[m][d + i, d + base + 1, 1] += co
                r[m][d + i, d + base, 1] -= co
            if h < 0:
                continue
            for k in range(1 + h // 2):
                for b, y in gen(m, h - 2 * k):
                    if k == 0:
                        f = y
                        z = i
                    elif B:
                        f = y * (var - 1).left_shift(k - 1)
                        z = i
                    else:
                        f = y * (1 - var)
                        z = i + k
                    for j, x in enumerate(f.coeffs()):
                        if not x:
                            continue
                        v = co * int(x)
                        # Laurent expansions at zero and infinity.
                        r[b][d + z, d + j, 0] += v
                        r[b][d - z, d - j + int(not B), 2] -= v
    return {b: ctx.from_dict(dict(y)) for b, y in r.items() if any(y.values())}


@cache
def denom(B, shape):
    return frozenset(
        (i, j)
        for i in range(1, sum(shape) + 1, 2)
        for j in range(1, sum(shape[: i + int(not B)]) // (i + int(not B)) + 1)
    )


def table(B, n):
    mats = {(): one}

    for d in range(1, 2 * n + 1):
        if not B and d % 2:
            continue
        for shape in shapes(d, n if B else 0):
            m = operator(shape, B)
            diag = m.pop(shape)
            z = ctx.constant(0)
            sub = {}
            for b, w in m.items():
                assert not (denom(B, b) - denom(B, shape)), (b, shape)
                key = denom(B, shape) - denom(B, b), sum(b) // 2
                sub[key] = sub.get(key, ctx.constant(0)) + w * mats[b]
            for (tail, h), v in sub.items():
                for i, j in sorted(tail):
                    v = v * (t**i - T * T * q**j)
                for i in range(h + 1, d // 2 + 1):
                    v = v * (1 - t ** (2 * i))
                z += v
            value, r = divmod(-z, diag)
            assert not r, (B, shape)
            assert all((sum(key), key) < (d, shape) and key in mats for key in m)
            mats[shape] = value
        print(
            "d",
            d,
            "items",
            len(mats),
            "lengths",
            sum(map(len, mats.values())),
            flush=True,
        )
    return mats
