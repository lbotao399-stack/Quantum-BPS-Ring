"""Exact rational polynomial identities and independent integer weight blocks at five."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import comb

from flint import fmpq_mpoly_ctx, fmpz_mat
from fibres import powers, coefficients

if not __debug__:
    raise RuntimeError("enable assertions")


def det(x, y, z):
    return sum(
        x[i] * (y[(i + 1) % 3] * z[(i + 2) % 3] - z[(i + 1) % 3] * y[(i + 2) % 3])
        for i in range(3)
    )


def polynomial():
    names = [
        "q11",
        "q12",
        "q13",
        "q22",
        "q23",
        "q33",
        "x1",
        "x2",
        "x3",
        "u1",
        "u2",
        "u3",
        "v1",
        "v2",
        "v3",
        "a",
        "b",
    ]
    var = fmpq_mpoly_ctx.get(names).gens()
    q11, q12, q13, q22, q23, q33 = var[:6]
    x, u, v = var[6:9], var[9:12], var[12:15]
    a, b = var[-2:]
    col = ((q11, q12, q13), (q12, q22, q23), (q13, q23, q33))
    pairs = list(combinations_with_replacement(range(3), 2))
    q = [(u[i] * v[j] + u[j] * v[i]) / 2 for i, j in pairs]
    rep = [*q, *var[6:]]
    plane = [*q, *(a * t + b * w for t, w in zip(u, v)), *var[9:]]
    delta = u[0] * v[1] - u[1] * v[0]
    D = det(u, v, x)
    C = sum(x[i] * det(*(x if j == i else col[j] for j in range(3))) for i in range(3))
    H = (
        det(col[0], col[1], x)
        * (q22 * x[0] ** 2 - 2 * q12 * x[0] * x[1] + q11 * x[1] ** 2)
        * (q11 * x[0] * x[1] - q12 * x[0] ** 2)
    )
    assert C.compose(*rep) * (-4) == D**2
    assert det(*col).compose(*rep) == 0
    assert 8 * (H.compose(*rep) // D).compose(*plane) == delta**4 * a * b * (
        b**2 * v[0] ** 2 - a**2 * u[0] ** 2
    )
    assert q[0] * q[3] - q[1] ** 2 == -(delta**2) / 4
    assert q[1] * u[0] ** 2 - q[0] * u[0] * u[1] == delta * u[0] ** 2 / 2

    def act(f, i, j):
        # The elementary infinitesimal replacement j -> i.
        out = f.derivative(6 + j) * x[i]
        for h, (r, s) in enumerate(pairs):
            if r == j:
                out += f.derivative(h) * col[i][s]
            if s == j:
                out += f.derivative(h) * col[r][i]
        return out

    for k, shape, f in [
        (2, (5, 2, 2), C * x[0] ** 3),
        (3, (7, 2, 2), det(*col) * x[0] ** 5),
        (4, (7, 5, 1), H),
    ]:
        assert f and not f.compose(*plane)
        for i in range(3):
            assert act(f, i, i) == shape[i] * f
            if i:
                assert not act(f, i - 1, i)
            gradient = f.derivative(6 + i).compose(*plane)
            assert all((m[-2], m[-1]) in [(3, 1), (1, 3)] for m in gradient.monoms())
        print("highest", k, shape, "terms", len(f), "zero tests")
    print("skew coefficient and two recurrences verified")


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


zero = (0, 0, 0)
seed = dict(zip(powers(5), coefficients(2, (zero, zero))))


@cache
def power(m):
    # Expand a product of entries of the Gram matrix on the two planes.
    if not m:
        return {(zero, zero): 1}
    d = Counter()
    for (a, b), v in power(m[1:]).items():
        d[add(m[0], a), b] += v
        d[a, add(m[0], b)] += v
    return d


def value(e, m):
    r = Counter()
    for (h, (a, b)), v in seed[e].items():
        for (x, y), z in power(m).items():
            r[h, tuple(sorted((add(a, x), add(b, y))))] += v * z
    return r


def expected(k):
    residual = sum(
        (2 * k + 3 - 2 * i) * (2 * k + 4 - i) * (i + 1) // 2 for i in range(4, k + 1)
    )
    return (
        21 * (comb(k + 5, 5) - comb(k + 2, 5))
        - 10 * (comb(k + 3, 5) - comb(k, 5))
        - residual
    )


def test(k):
    weights = defaultdict(list)
    for m in combinations_with_replacement(powers(2), k):
        shift = tuple(map(sum, zip(zero, *m)))
        for e in seed:
            w = add(e, shift)
            if w[0] >= w[1] >= w[2]:
                weights[w].append((e, m))
    rank = count = 0
    for w, cases in weights.items():
        orbit = len(set(permutations(w)))
        rows = [value(e, m) for e, m in cases]
        index = {c: j for j, c in enumerate(sorted(set().union(*rows)))}
        matrix = fmpz_mat(len(cases), len(index))
        for i, row in enumerate(rows):
            for c, n in row.items():
                matrix[i, index[c]] = n
        rank += matrix.rank() * orbit
        count += len(rows) * orbit
    assert count == 21 * comb(k + 5, 5) and rank == expected(k)
    print(k, len(weights), count, rank, count - rank, flush=True)


if __name__ == "__main__":
    polynomial()
    numerator = [21, 0, -10, -21, -60, 164, -144, 60, -10]
    for k in range(101):
        assert expected(k) == sum(
            c * comb(k + 5 - i, 5) for i, c in enumerate(numerator) if i <= k
        )
    print("numerator", *numerator)
    print("degree dominant-weights columns image kernel")
    for k in range(7):
        test(k)
