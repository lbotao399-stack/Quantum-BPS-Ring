"""Test determinant formulas against Ward, Gaussian, and root calculations."""

from collections import Counter
from functools import cache
from hashlib import sha256
from math import prod
from pathlib import Path
import sys

from flint import fmpq as Q, fmpq_mat

import operator_moments as ward
from determinant import Determinant, heights
from finite import integral
from wrapping import top

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "macdonald"))
from direct import power_sums, expand, torus  # noqa: E402


def ward_check(q, t, degree):
    prediction = Determinant(q, t)
    # The denominator-cleared numerator has degree at most the size in T**2.
    points = [Q(0)] + [
        Q(1, j)
        for j in (7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59)[:degree]
    ]
    assert len(points) == degree + 1

    def evaluate(poly):
        row = [Q(0)] * 3
        for (i, j, k), v in poly.to_dict().items():
            row[int(k)] += Q(v) * q ** int(i) * t ** int(j)
        return [row[0] + x * (row[1] + x * row[2]) for x in points]

    data = {(): [Q(1)] * len(points)}
    total = 0
    for d in range(1, degree + 1):
        digest = sha256()
        matrix = {}
        diag = {}
        bins = Counter()
        for a in ward.shapes(d):
            eq = ward.operator(a, True)
            u = evaluate(eq.pop(a))
            assert all(u)
            v = [Q(0)] * len(points)
            for b, c in eq.items():
                assert b in data
                for j, x in enumerate(evaluate(c)):
                    v[j] -= x * data[b][j]
            data[a] = [x / y for x, y in zip(v, u)]
            if d % 2:
                continue
            # Use the separate top operator, cleared by q**d.
            row = {
                b: sum(
                    Q(c) * q ** int(i) * t ** int(j)
                    for (i, j), c in p.to_dict().items()
                )
                for b, p in top(a).items()
            }
            diag[a] = row.pop(a)
            matrix[a] = row
            residual = Counter()
            moments = [Q(0)] * len(points)
            for b in reversed(matrix):
                if b == a:
                    weight = Q(1)
                elif residual[b]:
                    weight = residual[b] / (diag[a] - diag[b])
                else:
                    continue
                for e, c in matrix[b].items():
                    residual[e] += weight * c
                for j, x in enumerate(data[b]):
                    moments[j] += weight * x
            stable = prediction.stable(a, d)
            assert stable and moments[0] == stable, (a, stable, moments[0])
            for x, y in zip(points[1:], moments[1:]):
                assert y == stable * prediction.rank(a, x), (a, x)
            bins[len(prediction.split(a)[1])] += 1
            digest.update(f"{a} {moments}\n".encode())
            total += 1
        if bins:
            print("Ward", q, t, d, sorted(bins.items()), digest.hexdigest())
    print("Moments", total, len(points), total * len(points))


def moment_functions(q, t):
    """Return stable, translated fixed and translated Laurent Gaussian moments."""

    @cache
    def gaussian(n, m):
        if m == 0:
            return Q(1)
        mean = (1 + q ** (n // 2)) / (1 + t ** (n // 2)) if n % 2 == 0 else Q(0)
        return mean * gaussian(n, m - 1) + (
            (m - 1) * n * (1 - q**n) / (1 - t**n) * gaussian(n, m - 2) if m > 1 else 0
        )

    @cache
    def stable(a):
        return prod((gaussian(n, m) for n, m in Counter(a).items()), start=Q(1))

    @cache
    def shifted(a, fixed):
        if not a:
            return {0: Q(1)}
        n = a[-1]
        b = a[:-1]
        out = Counter()
        mean = (1 + q ** (n // 2)) / (1 + t ** (n // 2)) if n % 2 == 0 else 0
        # Store the coefficient after removing t**(-abs(exponent)/2).
        for i, c in shifted(b, fixed).items():
            out[i] += mean * c
            if fixed:
                if n % 2 == 0:
                    out[i] += 2 * (q**n - 1) * c / t ** (n // 2)
            else:
                for j in (n, -n):
                    out[i + j] += (q**n - 1) * c * t ** ((abs(i + j) - abs(i) - n) // 2)
        if b and b[-1] == n:
            for i, c in shifted(b[:-1], fixed).items():
                out[i] += b.count(n) * n * (1 - q**n) / (1 - t**n) * c
        return {i: c for i, c in out.items() if c}

    def inserted(a):
        fixed = shifted(a, True).get(0, Q(0))
        moving = Q(0)
        for i, c in shifted(a, False).items():
            assert i % 2 == 0
            j = abs(i) // 2
            coeff = (
                (t - 1) * (t - q * q) * q**j
                if j
                else t * t * (1 - q * q) + (t - 1) ** 2 * q * q
            )
            moving += c * coeff / (t ** (j + 2) * (1 - q * q))
        return moving, fixed

    return stable, inserted


def aux_constant(prediction, entries, z):
    """Extract (7) after clearing epsilon and the remaining pair poles."""
    t, q = prediction.t, prediction.q
    data = []
    for j in range(1, 2 * len(entries) + 4):
        x = Q(-j)
        p = prediction.phi(entries + (x, Q(0)), z) / prediction.phi(entries, z)
        data.append(
            [x**i for i in range(2 * len(entries) + 2)]
            + [x * p * prod((x - a * t) * (x - a / t) for a in entries)]
        )
    mat, rank = fmpq_mat(data).rref()
    assert rank == 2 * len(entries) + 2
    den = prod((a * a for a in entries), start=Q(1))
    assert mat[0, rank] == den * (1 - q)
    return (
        mat[1, rank] + (t + 1 / t) * sum(1 / x for x in entries) * mat[0, rank]
    ) / den


def components(prediction, a, d):
    """Return (moving, fixed) from (13)-(14), divided by the stable moment."""
    t, q = prediction.t, prediction.q
    s = 1 / t
    r = q / t
    dh = (1 - q) * (1 + s - r - 1 / q)
    even, odd = [], []
    for i, m in enumerate(heights(a, d)):
        (odd if m % 2 else even).append(q ** (d - 1 - i) * t**m)
    ex = aux_constant(prediction, tuple(even), 1)
    ey = aux_constant(prediction, tuple(odd), 0)
    x = sum(1 / v for v in even)
    y = sum(1 / v for v in odd)
    fixed = ex - ey - dh / (1 + s) * (x - y) + (1 - q) * (1 + q * s**2) / (1 + s)
    fixed *= q**d * (1 + s) / (1 - r**2)
    lam = q**d + (1 - q) * q ** (d - 1) * (x + y)
    moving = q**d * (ex + ey + (1 - q) * r) - (q - 1) * (q + t) / (t - 1) * lam
    moving *= (1 - s) / (1 - q * q)
    return moving, fixed


def gaussian_check(q, t, degree):
    prediction = Determinant(q, t)
    stable, inserted = moment_functions(q, t)
    s = 1 / t
    r = q / t
    cm = (1 + t) * (1 - r) / (1 - q) / (2 * (1 - s * s))
    cf = (1 - t) * ((1 - r) / (1 - q)) ** 2 * (1 + r) / (1 + q) / (2 * (1 - s * s))
    vacuum = inserted(())
    count = 0
    digest = sha256()
    for d in range(2, degree + 1, 2):
        basis = power_sums(q, t, d)
        jets = {a: inserted(a) for a in basis}
        for a, (row, _) in basis.items():
            m = sum(c * stable(b) for b, c in row.items())
            x, y = [sum(c * jets[b][j] for b, c in row.items()) for j in range(2)]
            derivative = cm * (x - m * vacuum[0]) + cf * (y - m * vacuum[1])
            if d <= 8:
                assert components(prediction, a, d) == (x / m, y / m)
            assert prediction.stable(a, d) == m
            assert m * prediction.derivative(a) == derivative, (a, d)
            digest.update(f"{a} {m} {x} {y} {derivative}\n".encode())
            count += 1
    print("Gaussian", q, t, degree, count, digest.hexdigest())


def root_check(base, k, rank, degree):
    """Use k >= degree to keep every determinant specialization regular."""
    q = Q(1, base)
    t = q**k
    prediction = Determinant(q, t)
    stable, _ = moment_functions(q, t)
    m1, unit = torus(rank, -1, base, k)
    unit2, m2, _ = integral(rank, True, base, k)
    assert unit == unit2
    digest = sha256()
    count = 0
    for d in range(2, degree + 1, 2):
        for a, (row, _) in power_sums(q, t, d).items():
            values = expand(row)
            assert all(m1(b) == m2(b) for b in values)
            actual = sum(c * m1(b) for b, c in values.items())
            infinity = sum(c * stable(b) for b, c in row.items())
            if len(a) > 2 * rank + 1:
                assert not actual
            else:
                assert actual == infinity * prediction.rank(a, t**rank), (q, t, a)
                count += 1
            digest.update(f"{a} {infinity} {actual}\n".encode())
    print("Torus", q, t, rank, degree, count, digest.hexdigest())


if __name__ == "__main__":
    gaussian_check(Q(2), Q(3), 10)
    gaussian_check(Q(1, 3), Q(1, 5), 10)
    ward_check(Q(2), Q(3), 14)
    ward_check(Q(1, 3), Q(1, 5), 12)
    root_check(2, 10, 3, 10)
