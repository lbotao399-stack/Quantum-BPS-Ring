"""Finite root products and the balanced series without the Ward solver."""

from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import prod
from flint import fmpq as Q
from operator_moments import operator, shapes
from cycles import coefficient, adj


def multiply(a, b):
    out = Counter()
    for x, u in a.items():
        for y, v in b.items():
            out[tuple(i + j for i, j in zip(x, y))] += u * v
    return out


def powers(mu, size):
    if not mu:
        yield (0,) * size
    elif len(mu) <= size:
        if len(mu) < size:
            for tail in powers(mu, size - 1):
                yield (0,) + tail
        for k, a in enumerate(mu):
            if not k or a != mu[k - 1]:
                for tail in powers(mu[:k] + mu[k + 1 :], size - 1):
                    yield (a,) + tail


def integral(rank, B, base, k):
    zero = (0,) * rank
    short = [
        tuple(int(i == j) * (1 if B else 2) for j in range(rank)) for i in range(rank)
    ]
    pairs = [
        tuple(int(h == i) + s * int(h == j) for h in range(rank))
        for i, j in combinations(range(rank), 2)
        for s in (1, -1)
    ]
    roots = short + pairs
    density = {zero: 1}
    for z in roots:
        neg = tuple(-i for i in z)
        factor = {zero: 1}
        for j in range(k):
            b = base**j
            factor = multiply(factor, {zero: b * b + 1, z: -b, neg: -b})
        density = multiply(density, factor)
    unit = density[zero]

    @cache
    def monomial(mu):
        return Q(
            sum(
                density.get(tuple(x[i] - x[i + rank] for i in range(rank)), 0)
                for x in powers(mu, 2 * rank + int(B))
            ),
            unit,
        )

    @cache
    def insertion(mu):
        if not mu:
            return {zero: 1}
        raw = {tuple(h * s * mu[-1] for h in z): 1 for z in roots for s in (-1, 1)}
        return multiply(insertion(mu[:-1]), {zero: rank, **raw})

    def cycle(mu):
        return Q(sum(density.get(z, 0) * v for z, v in insertion(mu).items()), unit)

    return unit, monomial, cycle


def balanced(size, q, t):
    # Differentiate the exponential by u d/du + v d/dv.
    rows = {(0, 0): {(): Q(1)}}
    for d in range(1, size + 1):
        for a in range(d + 1):
            b = d - a
            f = defaultdict(Q)
            for n in range(1, d + 1):
                for h in range(min(a, b) // n + 1):
                    for i, j, s in ((1, 0, 1), (0, 1, 1), (1, 1, -1), (0, 0, -1)):
                        if not (i or j or h):
                            continue
                        r, ell = n * (i + h), n * (j + h)
                        if r > a or ell > b:
                            continue
                        w = (
                            Q(s * (r + ell), n * d)
                            * (1 - t**n)
                            / (1 - q**n)
                            * (t / q) ** (n * h)
                        )
                        for mu, x in rows[a - r, b - ell].items():
                            f[tuple(sorted(mu + (n,), reverse=True))] += w * x
            rows[a, b] = dict(f)
    return rows


def check(base, k, rank, size):
    q = Q(1, base)
    t = q**k
    args = (q, t, t**rank)

    def eval_at(f):
        return sum(
            int(c) * prod(s**n for s, n in zip(args, pw))
            for pw, c in f.to_dict().items()
        )

    diffs = defaultdict(Q)
    sha = sha256()
    ids = counts = 0
    for B in (True, False):
        unit, monomial, cycle = integral(rank, B, base, k)
        if B:
            normalization = unit
        else:
            assert normalization == unit
        for d in range(1, 2 * size + 1):
            if B or d % 2 == 0:
                for mu in shapes(d):
                    assert not sum(
                        eval_at(f) * monomial(b) for b, f in operator(mu, B).items()
                    )
                    ids += 1
        for d in range(1, size + 1):
            for mu in shapes(d):
                val = cycle(mu)
                assert val == sum(x * monomial(b) for b, x in adj(mu, B).items())
                sha.update(f"{B} {mu} {val}\n".encode())
                diffs[mu] += val if B else -val
                counts += 1
    num, den = map(eval_at, coefficient())
    assert den
    assert bool(num) == (rank >= 3)
    for mu, x in diffs.items():
        if sum(mu) < 3:
            assert not x
        if sum(mu) == 3:
            assert (
                x * prod((1 - t**n) / (1 - q**n) for n in mu)
                == (-1) ** len(mu) * q * num / den
            )
    rows = balanced(size, q, t)
    for (a, b), row in rows.items():
        assert not sum(diffs[mu] * x for mu, x in row.items()), (a, b)
    print(
        "rank",
        rank,
        "q",
        q,
        "t",
        t,
        "degree",
        size,
        "Ward",
        ids,
        "cycles",
        counts,
        "coefficients",
        len(rows) - 1,
        "H",
        num / den,
        "sha256",
        sha.hexdigest(),
    )


if __name__ == "__main__":
    for base, k, rank in ((2, 3, 3), (3, 4, 2), (3, 4, 3)):
        check(base, k, rank, 6)
