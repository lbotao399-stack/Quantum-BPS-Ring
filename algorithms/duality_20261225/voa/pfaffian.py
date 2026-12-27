"""Pfaffian cancellation from independent trace powers and skew slot removals."""

from functools import cache
from itertools import combinations
from random import Random

from flint import fmpz_poly as Poly


def product(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def difference(a, b):
    return [[x - y for x, y in zip(row, col)] for row, col in zip(a, b)]


def multiply_add(a, b):
    return [[x + y for x, y in zip(row, col)] for row, col in zip(a, b)]


def trace(a):
    return sum(row[j] for j, row in enumerate(a))


def trace_test(x, y, c, kmax):
    # The trace exponential and its infinitesimal variation come from
    # matrix powers, without enumerating Pfaffian minors.
    dx = difference(product(x, c), product(c, x))
    run = product(x, y)
    drun = product(dx, y)
    z, dz = run, drun
    F, Q = [Poly([1])], [Poly()]
    tr = [None]
    dt = [None]
    for k in range(1, kmax + 1):
        tr.append(trace(z))
        dt.append(trace(dz))
        h = sum(tr[j] * F[k - j] for j in range(1, k + 1))
        g = sum(dt[j] * F[k - j] + tr[j] * Q[k - j] for j in range(1, k + 1))
        F.append((-h) // (2 * k))
        Q.append((-g) // (2 * k))
        assert 2 * k * F[k] == -h and 2 * k * Q[k] == -g
        dz = multiply_add(product(dz, run), product(z, drun))
        z = product(z, run)
    return F, Q


def pair_test(n, x, y, c, kmax):
    # Form oriented derivatives of principal Pfaffians.
    def pfaffians(matrix):
        @cache
        def pf(indices):
            if not indices:
                return Poly([1])
            return sum(
                (-1) ** (a - 1)
                * matrix[indices[0]][indices[a]]
                * pf(indices[1:a] + indices[a + 1 :])
                for a in range(1, len(indices))
            )

        return pf

    left, right = pfaffians(x), pfaffians(y)

    # Four times the trace metric pairing of [e^ij,e^kl] with c,
    # computed directly from the two nonzero entries of each generator.
    @cache
    def pairing(i, j, k, ell):
        total = Poly()
        for u, v, s in ((i, j, -1), (j, i, 1)):
            for a, b, t in ((k, ell, -1), (ell, k, 1)):
                if v == a:
                    total += s * t * c[b][u]
                if b == u:
                    total -= s * t * c[v][a]
        return total

    F = [Poly([1])]
    S4 = [Poly()]
    for k in range(1, kmax + 1):
        value = Poly()
        pairs = Poly()
        for indices in combinations(range(n), 2 * k):
            value += left(indices) * right(indices)
            entries = []
            for i, j in combinations(range(len(indices)), 2):
                rest = indices[:i] + indices[i + 1 : j] + indices[j + 1 :]
                entries.append(
                    (
                        indices[i],
                        indices[j],
                        (-1) ** (i + j - 1) * left(rest),
                        (-1) ** (i + j - 1) * right(rest),
                    )
                )
            for i, j, dx, _ in entries:
                for u, v, _, dy in entries:
                    h = pairing(i, j, u, v)
                    if h:
                        pairs += h * dx * dy
        assert pairs[0] == 0
        F.append(value)
        S4.append(pairs.right_shift(1))
    return F, S4


def test(n):
    rng = Random(413 + n)

    def skew(lo, hi):
        mat = [[Poly() for _ in range(n)] for _ in range(n)]
        for i, j in combinations(range(n), 2):
            u = Poly([0] * lo + [rng.randrange(-4, 5) for _ in range(lo, hi + 1)])
            mat[i][j] = u
            mat[j][i] = -u
        return mat

    x, y, c = skew(0, 4), skew(0, 0), skew(1, 6)
    r = (n - 1) // 2
    K = r + 3
    F, Q = trace_test(x, y, c, K)
    G, S4 = pair_test(n, x, y, c, K)
    assert F == G
    for k in range(1, K + 1):
        assert Q[k - 1][0] == 0
        assert S4[k] == 2 * (n - 2 * k + 1) * Q[k - 1].right_shift(1)
        if 2 <= k <= r:
            assert S4[k] and Q[k - 1]
        # BRST residual on the corrected coefficient, expressed by the
        # direct Taylor entries of the two independent calculations.
        weight = 1
        value = residual = 0
        terms = []
        for j in range(k + 1):
            terms.append(weight)
            value += weight * F[k - j][j]
            residual += weight * (4 * Q[k - j][j] + S4[k - j][j])
            weight *= -((n - 2 * k + 1 + 2 * j) // 2)
        assert not residual
        if k > r:
            assert not value and not terms[k - r] and terms[k - r - 1]
        print(
            n,
            k,
            "minor",
            F[k][0],
            "split-at-1",
            Q[k][1],
            "four-times-pair-at-0",
            S4[k][0],
            "coeff",
            terms,
            "value",
            value,
            "residual",
            residual,
        )


if __name__ == "__main__":
    for n in (7, 9, 11):
        test(n)
