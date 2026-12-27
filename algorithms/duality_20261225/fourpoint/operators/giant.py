"""Three independent evaluations of the giant graviton spectral overlap."""

from math import comb, factorial, prod
from fractions import Fraction as Q
from functools import cache
from weights import column, mellin, weak_one

if not __debug__:
    raise RuntimeError("enable assertions")


def up(x, j):
    return prod(x + i for i in range(j))


def choose(x, j):
    return Q(up(x - j + 1, j), factorial(j))


@cache
def edge(n, s):
    return n * sum(
        Q(up(1 - n, j) * up(1 - s, j) * up(s, j), factorial(j + 1) ** 2 * factorial(j))
        for j in range(n)
    )


def hole(n, h, s):
    # Denominator-free at integral s, obtained from the two-particle generating function.
    return sum(
        Q(
            up(1 - s, h - j) * up(s, j) * up(2 - s, n - j),
            factorial(h - j) * factorial(j) * factorial(n - j),
        )
        for j in range(h + 1)
    )


def density(n, h, s):
    # Equation (4.25) of 2612.11912v1 with the prefactor combined term by term.
    return sum(
        Q(
            comb(h, j) * up(s, j) * up(s - 1, j) * up(2 - s, n - j),
            factorial(n) * factorial(j),
        )
        for j in range(h + 1)
    )


def centre(n, k, h):
    return comb(n - k + h, h) * Q(-1, n) ** h


def overlap(n, k, s, special):
    def value(h):
        return hole(n, h, 1 - s) - hole(n, h, s)

    if special:
        coeff = [centre(n, k, j) for j in range(k + 1)]
        v = sum(z * value(n - k + j) for j, z in enumerate(coeff)) / sum(coeff)
    else:
        v = value(n - k)
    return -2 * edge(n, s) + 2 * v / (2 * s - 1)


def small(n, m):
    # Integer spectral argument m>=2, new expression of length independent of N.
    tail = Q()
    for j in range(1, m):
        tail += (
            comb(m - 1, j)
            * choose(n + m - j, m - j)
            * sum(choose(n + 1, j - i) * Q(-1, n + 1) ** i for i in range(j))
        )
    finite = -(n + 1) * sum(
        comb(m - 2, j)
        * choose(n + m - j - 1, m - 1)
        * sum(n**i * comb(m - 1, j - i) for i in range(j + 1))
        for j in range(m - 1)
    )
    return tail + finite


def branch(n, m):
    return sum(
        comb(m - 1, j) * choose(n + m - j, m - j) * Q(-1, n + 1) ** j for j in range(m)
    )


def integer(n, m):
    return -2 * edge(n, m) + Q(2, 2 * m - 1) * (
        branch(n, m) + small(n, m) / (1 - (-n) ** (n + 1))
    )


def paper(n, s):
    return edge(n, s) + (choose(n + 1 - s, n) - choose(n + s, n)) / (2 * s - 1)


def polynomials():
    count = 0
    for n in range(3, 13):
        for k in range(n + 1):
            for special in [False, True]:
                if special and k == 1:
                    continue
                w = column(n, k, special)
                for a in range(2 * n + 2):
                    s = Q(a + 1, 2 * n + 3)
                    out = overlap(n, k, s, special)
                    assert out == mellin(w, s)
                    assert out == overlap(n, k, 1 - s, special)
                    h = n - k
                    assert hole(n, h, s) == density(n, h, s)
                    if k == n and not special:
                        assert out == -2 * paper(n, s)
                    count += 1
    print("rational spectral arguments (all columns, both groups)", count)


def additional():
    for n in range(3, 26):
        for m in range(2, 19):
            assert integer(n, m) == overlap(n, n, Q(m), True)
        assert not small(n, 2)
        assert small(n, 3) == -Q(n * (n * n - 1) * (n + 2), 2)
        assert integer(n, 2) == -Q(2 * n * n, 3)
        bracket = Q(3 * n * (n + 1) ** 2 + 2, n * (n + 1)) + Q(
            (n * n - 1) * (n + 2), n * (1 - (-n) ** (n + 1))
        )
        assert integer(n, 3) == -Q(n * n, 5) * bracket
        # Integrated moment map one-instanton check using the direct one-loop Gaussian norm.
        u = overlap(n, n, Q(2), False)
        assert u == -Q(2 * (n * n - 1), 3)
    print("integer spectral arguments", 3, 25, 2, 18)
    for m in range(3, 13):
        degree = 3 * m - 9
        vals = [
            Q(small(n, m) * (n + 1) ** (m - 4), n * (n - 1) * (n + 2))
            if m >= 4
            else Q(small(n, m), n * (n - 1) * (n + 2) * (n + 1))
            for n in range(3, degree + 9)
        ]
        start = vals[0]
        for _ in range(degree):
            vals = [y - x for x, y in zip(vals, vals[1:])]
        assert all(x == -Q(factorial(degree), factorial(m - 1)) for x in vals)
        print(
            "degree",
            m,
            degree,
            "value at N=3",
            start,
            "top",
            vals[0] / factorial(degree),
        )
    for n in [3, 4, 5, 9]:
        s = Q(2)
        print("U", n, "at 2, (33), integrated", paper(n, s), overlap(n, n, s, False))
        print("SU", n, "at 2,3,4,5", *(integer(n, m) for m in [2, 3, 4, 5]))
        print("one instanton", *(weak_one(column(n, n, True), j) for j in range(4)))


if __name__ == "__main__":
    polynomials()
    additional()
