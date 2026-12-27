"""Odd insertions from the equivariant contact integral and independent Cartan models."""

from itertools import combinations, product
from math import prod
from fractions import Fraction as Q
from pathlib import Path
import sys

from flint import fmpq_mat, fmpq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from marginal import system, dot, marginal  # noqa:E402

if not __debug__:
    raise RuntimeError("enable assertions")


def evaluate_simple(g, r, u, covariants):
    # Solve for the weights of the defining or minuscule representation
    # in the root lattice tensored with Q. Work at simple root values u.
    a, groups = system(g, r)
    (roots,) = groups.values()
    col = fmpq_mat(a).inv()
    seed = tuple(Q(int(col[j, 0].p), int(col[j, 0].q)) for j in range(r))
    orbit = {seed}
    pending = [seed]
    while pending:
        w = pending.pop()
        for i, row in enumerate(a):
            p = dot(row, w)
            v = w[:i] + (w[i] - p,) + w[i + 1 :]
            if v not in orbit:
                orbit.add(v)
                pending.append(v)
    if g == "E":
        assert len(orbit) == 27
    else:
        assert len(orbit) == 2 * r
    rep = sorted(orbit)
    if g == "D":
        rep = rep[r:]

    def value(z, alpha):
        xx = dot(alpha, u)
        v = tuple(
            x + (z - 1) * xx * Q(dot(row, alpha), 2)
            for x, row in zip(u, a, strict=True)
        )
        return covariants([dot(w, v) for w in rep])

    base = value(1, roots[0])
    assert all(base)
    allroots = [tuple(s * x for x in y) for y in roots for s in (1, -1)]
    data = []
    for alpha in allroots:
        h = -Q(dot(alpha, u), 2)
        ac = [dot(row, alpha) for row in a]
        w = [-dot(y, u) for y in allroots if dot(y, ac) == 1]
        data.append((h, w, alpha))

    def at(z):
        total = [Q(0)] * len(base)
        for h, w, alpha in data:
            coeff = Q(z, 2) * prod((q + (z - 1) * h) / q for q in w)
            v = value(z, alpha)
            for j, x in enumerate(v):
                total[j] += coeff * x / base[j]
        return total

    # Recover odd coefficients from values at positive arguments.
    d = 1 + len(data[0][1]) + (r if g == "D" else 5)
    xs = list(range(1, (d + 1) // 2 + 1))
    p = fmpq_mat([[x ** (2 * j + 1) for j in range(len(xs))] for x in xs])
    tab = [at(z) for z in xs]
    f = p.solve(
        fmpq_mat([[fmpq(x.numerator, x.denominator) for x in row] for row in tab])
    )
    for z in [-3, 0, len(xs) + 3]:
        assert [str(x) for x in at(z)] == [
            str(y)
            for y in (
                fmpq_mat([[z ** (2 * j + 1) for j in range(len(xs))]]) * f
            ).entries()
        ]
    return [
        tuple(Q(int(f[i, j].p), int(f[i, j].q)) for i in range(len(xs)))
        for j in range(len(base))
    ]


def trim(w):
    while not w[-1]:
        w = w[:-1]
    return w


def pfaffian(r):
    def cov(v):
        return [prod(v)]

    weights = evaluate_simple("D", r, (2,) * (r - 1) + (3,), cov)
    b = marginal("B", r, (1,) * r)
    d = marginal("D", r, (1,) * r)
    assert trim(weights[0]) == b[max(b)]

    # Check the complete polynomial at new Cartan arguments by direct rescaling.
    def trial(v):
        return 2 * sum(x**4 for x in v) - sum(x * x for x in v) ** 2

    def cubic(v):
        return sum(
            ((a * v[0] + b * v[1] + a * b * v[2]) / 2) ** 3
            for a, b in product((1, -1), repeat=2)
        )

    if r in (3, 4):
        f = trial if r == 4 else cubic
        for j in (1, 2):
            u = [Q(i**j + 5) for i in range(1, r + 1)]
            assert f(u)
            if r == 3:
                assert f(u) == 3 * prod(u)
            for z in [Q(-2), Q(0), Q(1, 3), Q(7, 4)]:
                t = 0
                for i, k in combinations(range(r), 2):
                    for s in (1, -1):
                        x = u.copy()
                        h = (z - 1) * (u[i] + s * u[k]) / 2
                        x[i] += h
                        x[k] += s * h
                        t += (
                            prod(
                                (x[h] ** 2 - x[t1] ** 2) / (u[h] ** 2 - u[t1] ** 2)
                                for h, t1 in combinations(range(r), 2)
                            )
                            * f(x)
                            / f(u)
                        )
                assert t == sum(c * z ** (2 * i + 1) for i, c in enumerate(weights[0]))
    c = weights[0][0] - d[max(d)][0]
    print("D", r, "corrected", c, "unsubtracted", 1 + c, "levels", *trim(weights[0]))


def exception():
    def power(x):
        return [sum(a**5 for a in x)]

    (v,) = evaluate_simple("E", 6, tuple(range(2, 8)), power)
    assert (v,) == tuple(
        evaluate_simple("E", 6, tuple(2**i + 3 for i in range(6)), power)
    )
    # Second realization by D5 and a scaled sixth coordinate x6/sqrt(3).
    # Read the last charge as the coefficient of that coordinate.
    roots = []
    for i, j in combinations(range(5), 2):
        for s in [1, -1]:
            roots.append(tuple(Q(int(h == i) + s * int(h == j)) for h in range(6)))
    for signs in product((1, -1), repeat=5):
        if signs[0] > 0:
            roots.append(tuple(Q(s, 2) for s in (*signs, 3 * prod(signs))))
    assert len(roots) == 36

    def f(x):
        return (
            (2 * x[5]) ** 5
            + sum((s * a - x[5]) ** 5 for a in x[:5] for s in (1, -1))
            + sum(
                ((dot(s, x[:5]) + x[5]) / 2) ** 5
                for s in product((1, -1), repeat=5)
                if prod(s) == -1
            )
        )

    for j in (0, 1, 3):
        x = [Q(2**i) for i in range(5)] + [Q(j, 7)]
        if not j:
            assert f(x) == -60 * prod(x[:5])
        for z in range(-2, 2 * len(v) + 4):
            t = 0
            for a in roots:
                step = (z - 1) * dot(x, a) / 2
                y = [b + step * c for b, c in zip(x, a, strict=True)]
                y[5] -= Q(2, 3) * step * a[5]
                t += prod(dot(b, y) / dot(b, x) for b in roots) * f(y) / f(x)
            assert t == sum(c * z ** (2 * i + 1) for i, c in enumerate(v))
    assert min(v) >= 0 and sum(v) == 36
    w = marginal("E", 6, (1,) * 6)[1]
    print("E6 degree 5 levels", *trim(v))
    print(
        "E6 connected",
        *[
            x - y
            for x, y in zip(trim(v), (*w, *[0] * (len(trim(v)) - len(w))), strict=True)
        ],
    )
    print("E6 constant first mode", v[0] - w[0])


if __name__ == "__main__":
    for r in range(3, 9):
        pfaffian(r)
    exception()
