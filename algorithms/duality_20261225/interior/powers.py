"""Successive analytic reductions with flags vs exact polynomial minors."""

from collections import Counter
from itertools import combinations, permutations
from math import factorial
from pathlib import Path
from random import Random
import sys

from flint import fmpq_poly as Poly

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "connection"))
from ranks import Mat, profile, select  # noqa: E402

rng = Random(261226)
counts = Counter()
z = Poly([0, 1])


def rank_pages(series, source, target):
    """Return (analytic order,input grade,output grade) for all resolved pivots."""
    pivots = []
    k = 0
    while series and source and target:
        p = profile(series[0], source, target)
        pivots.extend((k, source[c], target[r]) for c, r in p.pairs)
        if not p.pairs:
            k += 1
            series = series[1:]
            continue
        cc, rr = zip(*p.pairs)
        col, row = p.unmatched()
        if not col or not row:
            break
        inv = p.left.inv()
        transformed = [inv * s * p.right for s in series]
        a = [select(b, rr, cc) for b in transformed]
        d = [select(b, row, cc) for b in transformed]
        # Solve A X = B, with A_0=1, D_0=B_0=0,
        # and keep the coefficients of (E-DX)/z.
        x = [Mat(len(cc), len(col))]
        new = []
        for order in range(1, len(series)):
            s = select(transformed[order], rr, col)
            t = select(transformed[order], row, col)
            for i in range(1, order):
                s -= a[i] * x[order - i]
                t -= d[i] * x[order - i]
            x.append(s)
            new.append(t)
        series = new
        source = [source[c] for c in col]
        target = [target[r] for r in row]
        k += 1
    return sorted(pivots)


def minors(matrix, source, target):
    # The size-th exterior power has one common g exponent for each of its entries.
    prev = (0, 0)
    ans = []
    for size in range(1, min(len(target), len(source)) + 1):
        best = None
        for rows in combinations(range(len(target)), size):
            for cols in combinations(range(len(source)), size):
                counts["minors"] += 1
                val = Poly(0)
                for perm in permutations(cols):
                    n = sum(b < a for i, a in enumerate(perm) for b in perm[i + 1 :])
                    term = Poly((-1) ** n)
                    for r, c in zip(rows, perm):
                        term *= matrix[r][c]
                    val += term
                if val:
                    k = next(i for i, b in enumerate(val.coeffs()) if b)
                    pair = (
                        k,
                        size
                        + sum(target[r] for r in rows)
                        - sum(source[c] for c in cols),
                    )
                    if best is None or pair < best:
                        best = pair
        if best is None:
            break
        ans.append(tuple(a - b for a, b in zip(best, prev)))
        prev = best
    return ans


def verify(matrix, source, target):
    matrix = [[Poly(x) for x in row] for row in matrix]
    m, n = len(target), len(source)
    # Every nonzero minor has degree <= min(m,n) times the largest entry degree.
    order = min(m, n) * max([0] + [x.degree() for row in matrix for x in row])
    series = [
        Mat(m, n, [x[i] for row in matrix for x in row]) for i in range(order + 1)
    ]
    pivots = rank_pages(series, source, target)
    assert sorted((k, 1 + j - i) for k, i, j in pivots) == minors(
        matrix, source, target
    )
    counts["arrows"] += 1
    counts["pivots"] += len(pivots)
    counts["negative powers"] += sum(1 + j < i for k, i, j in pivots)
    counts["orders over one"] += sum(k > 1 for k, i, j in pivots)
    return pivots


def controls():
    for a in (0, 1):
        got = verify([[1, z], [z, a * z**2]], [0, 4], [0, 1])
        print("delayed", a, got)
        assert got == [(0, 0, 0)] + ([] if a else [(2, 4, 1)])
    got = verify([[1 + z, 1], [1, 1]], [0, 2], [2, 4])
    print("competing", got)
    assert got == [(0, 2, 2), (1, 0, 4)]
    for n in range(2, 7):
        a = [
            [int(i == j and i < n - 1) + z * int((i + 1) % n == j) for j in range(n)]
            for i in range(n)
        ]
        got = verify(a, list(range(n - 1)) + [n + 2], list(range(n)))
        assert got[-1] == (n, n + 2, n - 1)
        print("linear cycle", n, got[-1])


def arbitrary():
    for _ in range(512):
        m, n = rng.randint(1, 5), rng.randint(1, 5)
        source = [rng.randrange(6) for _ in range(n)]
        target = [rng.randrange(6) for _ in range(m)]
        a = [
            [Poly([rng.choice([0, 0, 0, 1, -1, 2]) for k in range(4)]) for i in source]
            for j in target
        ]
        for r, j in enumerate(target):
            for c, i in enumerate(source):
                if j < i:
                    a[r][c][0] = 0
        verify(a, source, target)


def frames():
    for _ in range(180):
        n = rng.randint(2, 5)
        source = [rng.randrange(5) for _ in range(n)]
        target = [rng.randrange(5) for _ in range(n)]
        orders = [rng.randrange(int(i > j), 5) for i, j in zip(source, target)]
        a = [
            [z ** orders[r] if r == c else Poly(0) for c in range(n)] for r in range(n)
        ]
        for k in range(3 * n):
            i, j = rng.sample(range(n), 2)
            if k % 2:
                # Adding a multiple of row i to j must preserve the output flag at zero.
                v = rng.choice([-1, 2]) * z ** rng.randint(
                    int(target[i] > target[j]), 2
                )
                for c in range(n):
                    a[j][c] += v * a[i][c]
            else:
                v = rng.choice([-2, 1]) * z ** rng.randint(
                    int(source[i] < source[j]), 2
                )
                for r in range(n):
                    a[r][j] += v * a[r][i]
        assert verify(a, source, target) == sorted(zip(orders, source, target))
        counts["analytic frames"] += 1


def fourier():
    # In units X=2 pi y the nth mode inverse requires (d/dX-n)f = h.
    # Test h=X^m exp(-bX) using both signs, including the resonance b=-n.
    for n in range(-6, 7):
        for b in range(1, 8):
            for m in range(9):
                start = z**m
                if n + b:
                    f = -sum(
                        (factorial(m) // factorial(m - i))
                        * z ** (m - i)
                        / (n + b) ** (i + 1)
                        for i in range(m + 1)
                    )
                else:
                    f = start.integral()
                    counts["resonant modes"] += 1
                # For n<0 subtracting f(Y) times the decaying homogeneous
                # exponential sets the lower endpoint without changing this test.
                assert f.derivative() - (n + b) * f == start
                counts["mode equations"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    controls()
    arbitrary()
    frames()
    fourier()
    for name, c in sorted(counts.items()):
        print(name, c)
