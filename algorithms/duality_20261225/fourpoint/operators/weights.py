"""Exact occupation weights. Coefficient of a specified output in the action on an input."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("enable assertions")


def sums(terms):
    result = defaultdict(Q)
    for scale, weights in terms:
        for n, w in weights.items():
            result[n] += scale * w
    return {n: w for n, w in sorted(result.items()) if w}


@cache
def coefficient(a, b, n):
    return sum(
        (-1) ** j * comb(b, j) * comb(a, n - j)
        for j in range(max(0, n - a), min(b, n) + 1)
    )


@cache
def pair(a, b, c, d):
    assert a > b >= 0 and c > d >= 0 and a + b == c + d
    total = a + b
    return {
        n: Q(coefficient(a, b, n) * coefficient(total - n, n, d), 2 ** (total - 1))
        for n in range(1, total + 1, 2)
    }


def levels(series, rank, row=()):
    assert (
        series in ("U", "B", "C", "D")
        and len(row) <= rank
        and list(row) == sorted(row, reverse=True)
    )
    assert all(x > 0 for x in row)
    base = tuple(
        x + rank - 1 - i for i, x in enumerate(tuple(row) + (0,) * (rank - len(row)))
    )
    return base if series == "U" else tuple(2 * x + int(series != "D") for x in base)


def remove(occupied, left):
    indices = [occupied.index(i) for i in left]
    a, b = sorted(indices)
    return a + b, occupied[a], occupied[b]


def norm(occupied):
    return prod(factorial(i) for i in occupied)


def pair_weights(series, n, m):
    assert len(n) == len(m) and sum(n) == sum(m)
    factor = 1 if series == "U" else 2
    left = set(n) - set(m)
    right = set(m) - set(n)
    if not left:
        return sums((factor, pair(a, b, a, b)) for a, b in combinations(n, 2))
    if len(left) != 2:
        return {}
    i, a, b = remove(n, left)
    j, c, d = remove(m, right)
    return sums([(factor * (-1) ** (i + j), pair(a, b, c, d))])


def matrix(series, rank, source, target=None):
    if target is None:
        target = source
    n, m, vac = [levels(series, rank, j) for j in (source, target, ())]
    axial = {}
    result = pair_weights(series, n, m)
    if n == m:
        result = sums([(1, result), (-1, pair_weights(series, vac, vac))])
        if series in ("B", "C"):
            axial = sums([(1, dict.fromkeys(n, 1)), (-1, dict.fromkeys(vac, 1))])
    assert not sum(axial.values()) and not sum(result.values())
    return (
        {1: axial, 2: result}
        if series == "C"
        else ({1: result, 2: axial} if series == "B" else {1: result})
    )


def weak_one(weights, order):
    # Coefficient y^(-order) in the first exponential sector, y=pi Im(tau).
    return sum(
        (
            Q(
                (-1) ** (order - j) * factorial(2 * order + 1),
                16**order * factorial(j) * factorial(order - j),
            )
            * x
            for n, x in weights.items()
            if (j := (n - 1) // 2) <= order
        ),
        Q(),
    )


def mellin(weights, s):
    # Polynomial multiplying pi/sin(pi*s) in the overlap. s need not be integral.
    def hyper(n):
        v = 1
        result = v
        for j in range(n):
            v = v * (j - n) * (s + j) * Q(2, (j + 1) ** 2)
            result += v
        return result

    return 2 * sum(v * hyper(n) for n, v in weights.items()) / (2 * s - 1)


def column(N, p, traceless):
    assert 0 <= p <= N and (not traceless or p != 1)
    if not traceless:
        return matrix("U", N, (1,) * p)[1]
    coefficients = [comb(N - p + j, j) * Q(-1, N) ** j for j in range(p + 1)]
    return sums(
        (w / sum(coefficients), column(N, p - j, False))
        for j, w in enumerate(coefficients)
    )


def show(weights):
    return " ".join(f"{i}={v}" for i, v in weights.items()) or "zero"


if __name__ == "__main__":
    for series in ["B", "C"]:
        for source, target in [
            ((2,), (1, 1)),
            ((1, 1, 1, 1),) * 2,
            ((2, 2, 2), (4, 1, 1)),
            ((3, 2, 1), (6,)),
        ]:
            print(series, 4, source, "to", target)
            for m, row in matrix(series, 4, source, target).items():
                print(m, show(row))
    for N in range(3, 9):
        for traceless in [False, True]:
            weights = column(N, N, traceless)
            print("SU" if traceless else "U", N, "column", show(weights))
            print(
                "Mellin polynomial",
                *(mellin(weights, Q(s)) for s in (2, 3, 4, 5)),
                "one instanton",
                *(weak_one(weights, r) for r in range(4)),
            )
