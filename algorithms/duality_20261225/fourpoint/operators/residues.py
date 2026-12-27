"""Direct instanton tests with the chiral character left in the integrand."""

import itertools
import math
import sys
from fractions import Fraction
from pathlib import Path

from flint import fmpq as Q, fmpq_series as Series

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import diagrams as young  # noqa: E402
import rectangles as grids  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def traces(g, u, e, sites):
    base = list(u) if g == "A" else grids.signed(u)
    if g == "B":
        base.append(Q(0))
    add = [x + h for x in sites for h in (e, -e)]
    remove = [x + h for x in sites for h in (1, -1)]
    return {
        j: sum(w**j for w in base + add) - sum(w**j for w in remove)
        for j in range(2, 9)
        if g == "A" or j % 2 == 0
    }


def recipes(g):
    from diagrams import partitions

    return [
        row
        for n in range(9)
        for row in partitions(n, n)
        if 1 not in row and (g == "A" or not any(j % 2 for j in row))
    ]


def moment(g, u, e, sites):
    power = traces(g, u, e, sites)
    return [math.prod((power[i] for i in row), start=Q(1)) for row in recipes(g)]


def amount(g, u, e, k):
    if g == "A":
        return (
            len(u)
            / e
            * sum((Q(1, p) / (1 + e) - Q(1, q) / (1 - e)) for p, q in grids.divisors(k))
        )
    return grids.constant(g, k, e, len(u)) / e


def raw_a(p, q, e, u, i):
    # Independent tangent weights of a full Young rectangle before telescoping.
    result = Q(1)
    for j, b in enumerate(u):
        for col, row in itertools.product(range(p), range(q)):
            arm = (p if i == j else 0) - col - 1
            leg = q - row - 1
            z = u[i] - b - arm * (1 + e) + (leg + 1) * (1 - e) - 1
            if i == j and arm == leg == 0:
                result *= 2 / (z * z - 1)
            else:
                result *= (z * z - e * e) / (z * z - 1)
    return result


def instantons(g, u, e, k):
    moving, fixed = (k, 0) if g == "A" else grids.sizes(g, k)
    for area, labels in ((moving, u if g == "A" else grids.signed(u)), (fixed, [None])):
        for p, q in grids.divisors(area):
            for i, v in enumerate(labels):
                sites = [
                    1 + x * (1 + e) + y * (1 - e) for x in range(p) for y in range(q)
                ]
                if v is None:
                    sites = [x - (p * (1 + e) + q * (1 - e)) / 2 for x in sites]
                else:
                    sites = [x + v for x in sites]
                    if g != "A":
                        sites = grids.signed(sites)
                if g == "A":
                    w = raw_a(p, q, e, u, i)
                else:
                    w = grids.raw(g, p, q, e, u, v)
                yield w, sites


def roots(g, n):
    for i, j in itertools.combinations(range(n), 2):
        for h in [-1] if g == "A" else [-1, 1]:
            yield (
                (i, j, h),
                [int(t == i) + h * int(t == j) for t in range(n)],
                2 if g == "C" else 1,
            )
    if g in "BC":
        for i in range(n):
            yield (
                (i, None, 0),
                [(1 if g == "C" else 2) * int(t == i) for t in range(n)],
                2 if g == "B" else 1,
            )


def root_value(g, u, line):
    i, j, h = line
    return (u[i] + h * u[j]) if j is not None else u[i] * (2 if g == "C" else 1)


def proposed(g, u, e, k):
    lines = list(roots(g, len(u)))
    for line, co, n in lines:
        if k % n:
            continue
        for a in [-1, 1]:
            for p, q in grids.divisors(k // n):
                s, t = p * (1 + e), q * (1 - e)
                w = [z + a * s * d for z, d in zip(u, co, strict=True)]
                ratio = math.prod(
                    root_value(g, w, b) / root_value(g, u, b)
                    for b, _, _ in lines
                    if b != line
                )
                yield (
                    (s - t)
                    / (e * (s + t))
                    * ratio
                    / (a * root_value(g, u, line) + s + t),
                    w,
                )


def residual(g, u, e, k):
    base = moment(g, u, e, [])
    out = [-x * amount(g, u, e, k) for x in base]
    for factor, sites in instantons(g, u, e, k):
        assert len(sites) == (k if g in "AC" else 2 * k)
        values = moment(g, u, e, sites)
        assert values[1] - base[1] == -2 * len(sites) * (1 - e * e)
        for i, x in enumerate(values):
            out[i] += factor * x
    for factor, w in proposed(g, u, e, k):
        for i, x in enumerate(moment(g, w, e, [])):
            out[i] -= factor * x
    assert not out[0]
    return out


def affine(g, n, i):
    u = [
        Q((j + 3) ** 3 + 71 * (j + 1) ** 2, 53) + i * Q((j + 1) ** 2 + 5, 31)
        for j in range(n)
    ]
    if g == "A":
        u = [x - sum(u) / n for x in u]
    return u


def check_polynomials():
    for g in "ABCD":
        tests = 0
        for n in [3, 4, 5]:
            if g == "D" and n == 3:
                continue
            for k, e in itertools.product(range(1, 9), [Q(1, 37), Q(3, 47)]):
                values = [residual(g, affine(g, n, i), e, k) for i in range(11)]
                for recipe, seq in zip(
                    recipes(g), zip(*values, strict=True), strict=True
                ):
                    if not recipe:
                        continue
                    for _ in range(sum(recipe) - 1):
                        seq = [y - x for x, y in zip(seq, seq[1:])]
                    assert not any(seq), (g, n, k, e, recipe, seq[:1])
                    tests += 1
        print("regular and lower degree", g, tests)


def diagrams(n, k):
    if n == 0:
        if k == 0:
            yield ()
        return
    for s in range(k + 1):
        for row in young.partitions(s, s):
            for rest in diagrams(n - 1, k - s):
                yield (row, *rest)


def round_a(u, k):
    e = Series([0, 1], prec=4)
    count = 0
    out = [0] * len(recipes("A"))
    for Y in diagrams(len(u), k):
        count += 1
        singular, constant = young.direct(Y, [-Fraction(str(v)) for v in u])
        if not singular and not constant:
            continue
        sites = [
            u[i] + 1 + a * (1 + e) + b * (1 - e)
            for i, shape in enumerate(Y)
            for a, height in enumerate(shape)
            for b in range(height)
        ]
        fac = Q(str(singular)) + e * Q(str(constant))
        for i, w in enumerate(moment("A", u, e, sites)):
            out[i] += fac * w
    expected = [0] * len(out)
    for p, q in grids.divisors(k):
        for v in u:
            s, t = p * (1 + e), q * (1 - e)
            wt = (t - s) / (s * t)
            for w in u:
                if w != v:
                    wt *= (v - w + s) * (v - w + t) / ((v - w) * (v - w + s + t))
            for j, row in enumerate(recipes("A")):
                vals = math.prod(
                    (
                        sum(x**a for x in u)
                        + (v + s) ** a
                        + (v + t) ** a
                        - v**a
                        - (v + s + t) ** a
                        for a in row
                    ),
                    start=Q(1),
                )
                expected[j] += wt * vals
    for row, x, y in zip(recipes("A"), out, expected, strict=True):
        assert not x[0] and not y[0] and x[1] == y[1], (row, x, y)
    return count


def young_diagrams():
    for n, k in [(3, 7), (4, 6), (5, 5)]:
        count = sum(round_a(affine("A", n, 1), j) for j in range(1, k + 1))
        print("all diagram tuples", n, k, count, "trace recipes", len(recipes("A")))


if __name__ == "__main__":
    young_diagrams()
    check_polynomials()
