"""Independent multiplicities, using permutation characters on the scalar slots."""

from collections import Counter
from functools import cache
from math import comb, factorial, prod
from fractions import Fraction as Q
from sys import argv

if not __debug__:
    raise RuntimeError("enable assertions")


def partitions(n, maximum=None, minimum=1):
    if not n:
        yield ()
        return
    for j in range(min(n, maximum or n), minimum - 1, -1):
        for tail in partitions(n - j, j, minimum):
            yield (j,) + tail


def flavour(pi):
    c = Counter(pi)
    a, b = c[1], c[2]
    even = 3 * comb(a, 4) + b * comb(a, 2) + 3 * comb(b, 2) + c[4]
    # Exterior fourth power of the standard permutation representation minus a line.
    coeff = [(-1) ** i for i in range(5)]
    for j in pi:
        for i in range(4, j - 1, -1):
            coeff[i] -= (-1) ** j * coeff[i - j]
    return even, coeff[4]


@cache
def strips(shape, j):
    # Move a single bead to an unoccupied site j places lower.
    d = len(shape)
    p = [x + d - i - 1 for i, x in enumerate(shape)]
    terms = []
    for i, x in enumerate(p):
        if x < j:
            break
        if x - j in p:
            continue
        w = sorted([x - j, *p[:i], *p[i + 1 :]], reverse=True)
        small = tuple(row for k, v in enumerate(w) if (row := v + k + 1 - d))
        terms.append((small, (-1) ** (w.index(x - j) - i)))
    return terms


@cache
def symmetric(shape, pi):
    if not pi:
        return int(not shape)
    j, tail = pi[0], pi[1:]
    s = sum(sign * symmetric(mu, tail) for mu, sign in strips(shape, 2 * j))
    s += sum(
        sign * second * symmetric(nu, tail)
        for mu, sign in strips(shape, j)
        for nu, second in strips(mu, j)
    )
    assert s % 2 == 0
    return s // 2


def multiplicity(n, r):
    shapes = [
        tuple(a for x in part for a in (x, x))
        for part in partitions(n)
        if len(part) <= r
    ]
    result = [Q(0), Q(0)]
    for pi in partitions(n):
        ch = flavour(pi)
        if not any(ch):
            continue
        z = prod(j**b * factorial(b) for j, b in Counter(pi).items())
        gauge = sum(symmetric(shape, pi) for shape in shapes)
        for i, x in enumerate(ch):
            result[i] += Q(gauge * x, z)
    assert all(p.denominator == 1 for p in result)
    return tuple(map(int, result))


def counts(r):
    n = 2 * r + 2
    assert sum(flavour((1,) * n)) == (n - 1) ** 2 * (n - 2) * (n - 3) // 6
    print(
        "rank",
        r,
        "length",
        n,
        "physical",
        *multiplicity(n, r),
        "stable",
        *multiplicity(n, n),
        flush=True,
    )
    strips.cache_clear()
    symmetric.cache_clear()


if __name__ == "__main__":
    for r in range(2, int(argv[1]) + 1 if len(argv) > 1 else 7):
        counts(r)
