"""Check the pair rule against whole alternants and independent one-instanton integrals."""

from fractions import Fraction as Q
from itertools import combinations, permutations
from math import prod, factorial
from functools import cache

from weights import levels, matrix, norm, weak_one, show

if not __debug__:
    raise RuntimeError("enable assertions")


def partitions(n, r, top=None):
    if n == 0:
        yield ()
    elif r > 0:
        for i in range(1, min(top or n, n) + 1):
            for rest in partitions(n - i, r - 1, i):
                yield (i, *rest)


def sign(row):
    return (-1) ** sum(i > j for i, j in combinations(row, 2))


def determinant(matrix):
    # Bareiss.
    a = [list(r) for r in matrix]
    last = 1
    factor = 1
    for j in range(len(a)):
        p = next((i for i in range(j, len(a)) if a[i][j]), None)
        if p is None:
            return Q(0)
        if p != j:
            a[p], a[j] = a[j], a[p]
            factor = -factor
        for i in range(j + 1, len(a)):
            for k in range(j + 1, len(a)):
                a[i][k] = Q(a[i][k] * a[j][j] - a[i][j] * a[j][k], last)
        last = a[j][j]
    return factor * last


def alt(exponents, x):
    return determinant([[z**j for j in exponents] for z in x])


def projected(series, rank, scale):
    axial = (series == "C" and scale == 1) or (series == "B" and scale == 2)
    if axial:
        for i in range(rank):
            yield [int(t == i) for t in range(rank)]
    else:
        for i, j in combinations(range(rank), 2):
            for s in [-1] if series == "U" else [-1, 1]:
                yield [int(t == i) + s * int(t == j) for t in range(rank)]


def elementary(g, r, k):
    ground = levels(g, r)
    y = [2 + i * i + 3 * i for i in range(r)]
    rows = list(partitions(k, r))
    counts = 0
    for scale in [1, 2] if g in ("B", "C") else [1]:
        directions = list(projected(g, r, scale))
        for z in [Q(-2, 3), Q(4, 5), Q(3, 7)]:
            images = []
            for b in directions:
                d = (
                    (z - 1)
                    * sum(i * j for i, j in zip(b, y, strict=True))
                    / sum(x * x for x in b)
                )
                images.append([a + d * t for a, t in zip(y, b, strict=True)])
            expected = sum(alt(ground, x) for x in images) / alt(ground, y)
            outputs = [alt(levels(g, r, row), y) for row in rows]
            for a, source in enumerate(rows):
                value = (
                    sum(alt(levels(g, r, source), x) for x in images)
                    - outputs[a] * expected
                )
                reconstruction = 0
                for t, target in enumerate(rows):
                    weights = matrix(g, r, source, target)[scale]
                    reconstruction += outputs[t] * sum(
                        w * z**n for n, w in weights.items()
                    )
                assert value == reconstruction, (g, r, k, scale, z, source)
                counts += 1
    return counts


def selection(g, r, k):
    rows = list(partitions(k, r))
    counts = [0, 0, 0]
    for a, source in enumerate(rows):
        n = levels(g, r, source)
        for target in rows[a:]:
            m = levels(g, r, target)
            distance = len(set(m) - set(n))
            if distance > 2:
                counts[2] += 1
            else:
                counts[distance // 2] += 1
            mat = matrix(g, r, source, target)
            rev = matrix(g, r, target, source)
            for scale, weights in mat.items():
                if n == m:
                    continue
                assert {i: v * norm(m) for i, v in weights.items()} == {
                    i: v * norm(n) for i, v in rev[scale].items()
                }
                axial = (g, scale) in [("B", 2), ("C", 1)]
                assert bool(weights) == (not axial and distance == 2)
                if weights:
                    assert weights[1]
            if n == m and g == "C":
                first = r - len(source)
                for i in range(first):
                    assert not weak_one(mat[1], i)
                assert weak_one(mat[1], first) == -Q(
                    factorial(2 * first + 1), 16**first * factorial(first)
                )
    return counts


@cache
def hermite(n):
    # Monic with weight exp(-x^2).
    return {
        n - 2 * j: Q(
            (-1) ** j * factorial(n), 4**j * factorial(j) * factorial(n - 2 * j)
        )
        for j in range(n // 2 + 1)
    }


def basis_norm(g, r, row):
    n = levels(g, r, row)
    return n, prod(Q(factorial(i), 2**i) for i in n)


@cache
def gauss(n):
    assert n % 2 == 0
    return Q(factorial(n), 4 ** (n // 2) * factorial(n // 2))


def expanded_moment(poly, d):
    return sum(v * gauss(i + d) for i, v in poly.items())


def times(u, v, top):
    result = [Q()] * (top + 1)
    for i, a in enumerate(u):
        for j, b in enumerate(v[: top + 1 - i]):
            result[i + j] += a * b
    return result


def determinant_series(entries, top):
    result = [Q()] * (top + 1)
    for p in permutations(range(len(entries))):
        row = [sign(p)]
        for i, j in enumerate(p):
            row = times(row, entries[i][j], top)
        for k, value in enumerate(row):
            result[k] += value
    assert sign(tuple(range(len(entries)))) == 1
    return result


def remove_letter_in_determinant(n, order):
    # Complete symmetric polynomials change by h_j -> h_j - t h_{j-1}.
    # Vertical strips in a Schur expansion are equivalently distinct
    # one-step downshifts of occupied indices (omit collisions / underflow).
    for removed in combinations(range(len(n)), order):
        w = tuple(v - 2 * int(i in removed) for i, v in enumerate(n))
        if min(w) >= 1 and len(set(w)) == len(w):
            yield w


def explicit_shifted_hermites(n, w):
    # Expansion of the Hermite determinant in bare monomials.
    # q(w) is the coefficient of this monomial alternant in det H_n.
    return determinant([[hermite(j).get(i, Q()) for j in n] for i in w])


def polynomials(n):
    choices = list(sorted(set(i for j in n for i in hermite(j)), reverse=True))
    for w in combinations(choices, len(n)):
        f = explicit_shifted_hermites(n, w)
        if f:
            yield w, f


@cache
def entry(j, level, order):
    # coefficient of b^order in x^j H_l(x) x^2 / (x^2+b)
    return (-1) ** (order - 1) * expanded_moment(hermite(level), j + 2 * order)


@cache
def shifted(g, r, source, target, top):
    n = levels(g, r, source)
    m, gamma = basis_norm(g, r, target)
    degree = len(source)
    result = [Q()] * (degree + top + 1)
    for w, co in polynomials(n):
        for j in range(degree + 1):
            for terms in remove_letter_in_determinant(w, j):
                upto = top + j
                matrix_entries = [
                    [[Q()] + [entry(a, b, d) for d in range(1, upto + 1)] for b in m]
                    for a in terms
                ]
                values = determinant_series(matrix_entries, upto)
                for i, v in enumerate(values):
                    result[i - j + degree] -= co * v / gamma
    assert not any(result[:degree])
    return tuple(result[degree + i] / 4**i for i in range(top + 1))


def sp_check(r, top):
    # x_i=2 sqrt(y) a_i. b=4y. Remove a square-letter with value -b.
    vac = shifted("C", r, (), (), top)
    count = 0
    for k in range(1, r + 2):
        for source in partitions(k, r):
            for target in partitions(k, r):
                direct = shifted("C", r, source, target, top)
                answer = matrix("C", r, source, target)[1]
                for i, x in enumerate(direct):
                    assert x - (vac[i] if source == target else 0) == weak_one(
                        answer, i
                    ), (r, source, target, i, x, vac[i], weak_one(answer, i))
                    count += 1
    return count


if __name__ == "__main__":
    for g in ["U", "B", "C", "D"]:
        r = 4 if g != "U" else 5
        print(g, "alternant evaluations", sum(elementary(g, r, k) for k in range(1, 8)))
        tests = [selection(g, 6, k) for k in range(1, 13)]
        print(
            g,
            "diagonal, one pair, forbidden",
            *(sum(q) for q in zip(*tests, strict=True)),
        )
    for r in range(2, 5):
        print("USp one instanton direct", r, sp_check(r, 6))
    print("off-diagonal", show(matrix("B", 4, (2,), (1, 1))[1]))
