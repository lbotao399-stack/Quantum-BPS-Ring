"""Truncated Wick series and trace oscillator projection of mixed baryons."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations
from math import factorial, prod, comb


@cache
def powers(size, n):
    """Weight of each assignment in the determinant of a size-square matrix to power n."""
    if size == 0:
        return {(): 1}
    terms = []
    for indices in permutations(range(size)):
        mon = tuple(int(indices[i] == j) for i in range(size) for j in range(size))
        sign = (-1) ** sum(
            indices[i] > indices[j] for i, j in combinations(range(size), 2)
        )
        terms.append((mon, sign))
    result = {(0,) * (size**2): 1}
    for _ in range(n):
        updated = Counter()
        for m, coeff in result.items():
            for e, sign in terms:
                updated[tuple(a + b for a, b in zip(m, e))] += sign * coeff
        result = {m: c for m, c in updated.items() if c}
    return {m: c * c * prod(factorial(k) for k in m) for m, c in result.items()}


def mul(x, y):
    return tuple(sum(x[i] * y[k - i] for i in range(k + 1)) for k in range(len(x)))


def gaussian(rows, cols, n, degree):
    """Auxiliary determinant computed by the entrywise Gaussian moments."""
    values = [x * y for x in rows for y in cols]
    total = [0] * (degree + 1)
    for m, c in powers(len(rows), n).items():
        p = [c]
        exps = [sum(k * z**j for k, z in zip(m, values)) for j in range(1, degree + 1)]
        for j in range(1, degree + 1):
            value = sum(exps[i - 1] * p[j - i] for i in range(1, j + 1))
            assert value % j == 0
            p.append(value // j)
        for j, x in enumerate(p):
            total[j] += x
    return total


def kernel(n, a, b, u, w):
    size = a + b
    degree = a * b

    def choices(v):
        for indices in combinations(range(size), a):
            plus = tuple(v[i] for i in indices)
            minus = tuple(v[i] for i in range(size) if i not in indices)
            signs = [
                sum(x**k for x in plus) - sum(x**k for x in minus)
                for k in range(1, degree + 1)
            ]
            div = prod(x - y for x in plus for y in minus)
            yield plus, minus, signs, div

    total = 0
    unproj = 0
    for p, m, s, d in choices(u):
        for pp, mm, t, e in choices(w):
            projection = [Q(1)]
            for j in range(1, degree + 1):
                projection.append(
                    sum(
                        s[i - 1] * t[i - 1] * projection[j - i] for i in range(1, j + 1)
                    )
                    / (2 * j)
                )
            raw = mul(gaussian(p, pp, n, degree), gaussian(m, mm, n, degree))
            total += Q(mul(raw, projection)[degree], d * e)
            unproj += Q(raw[-1], d * e)
    return total, unproj


def check(n, a, b):
    size = a + b
    ans, old = kernel(n, a, b, list(range(size)), list(range(1, size + 1)))
    if size < 6:
        assert (ans, old) == kernel(
            n, a, b, [i * i + 1 for i in range(size)], [-i - 2 for i in range(size)]
        )
    c = prod(
        factorial(a + i) * factorial(b + i) // (factorial(i) ** 2) for i in range(n)
    )
    tableaux = factorial(a * b) * prod(
        Q(factorial(j), factorial(b + j)) for j in range(a)
    )
    assert ans >= c * Q(2 ** (a * b) * tableaux**2, factorial(a * b)) > 0
    if (a, b) == (1, 1):
        assert (
            ans == 2 * (n + 1) * factorial(n) ** 2 and old == 2 * n * factorial(n) ** 2
        )
    predicted = comb(a + b, a) * prod(
        factorial(a + b + i) // factorial(i) for i in range(n)
    )
    assert predicted == ans
    print(n, a, b, old, ans, ans / c)


if __name__ == "__main__":
    for n in range(3, 7):
        for a, b in [(1, 0), (2, 0), (1, 1), (2, 1), (2, 2), (3, 1)]:
            check(n, a, b)
    check(3, 3, 2)
    check(3, 3, 3)
    check(3, 4, 2)
    check(4, 3, 2)
