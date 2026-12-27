"""Independent Wick, Casimir, and Jack checks. Positions are formal or rational."""

from collections import Counter, defaultdict
from functools import cache
from itertools import permutations, product
from math import prod
from flint import fmpq as Q
from six import C, sign, expected, mix2, symmetric


def direct(n, mixed=False):
    """Expand the operator itself in a symmetric entry basis."""
    mono = Counter()
    if mixed:
        assert n == 3
        # Label the three linear signed Pfaffians by a separate alphabet.
        for i, j in product(range(3), repeat=2):
            mono[tuple(sorted([(-1, i), (-1, j), tuple(sorted((i, j)))]))] += 1
    else:
        for p in permutations(range(n)):
            key = tuple(sorted(tuple(sorted(t)) for t in enumerate(p)))
            mono[key] += sign(p)
    bytotal = defaultdict(list)
    for block in product(mono, repeat=3):
        legs = defaultdict(list)
        for i, h in enumerate(block):
            for u in h:
                legs[u].append(i)
        total = tuple(sorted((h, len(v)) for h, v in legs.items()))
        bytotal[total].append(
            (tuple(tuple(legs[h]) for h, k in total), prod(mono[h] for h in block))
        )

    @cache
    def wick(rows, cols):
        return sum(prod(C[i][j] for i, j in zip(rows, p)) for p in permutations(cols))

    val = 0
    for total, entries in bytotal.items():
        scale = 2 ** sum(k for (a, b), k in total if a == b)
        for r, x in entries:
            for s, y in entries:
                val += x * y * scale * prod(wick(i, j) for i, j in zip(r, s))
    return val


def casimir(p, m):
    """Act on monomials in p by p open pairings, keeping all graph coefficients."""
    pos = [1, 5, 10, 13, 19, 23, 28, 39, 67, 71][: 2 * p]

    def r(i, j):
        return Q(1, pos[i] - pos[j])

    def sg(i):
        return 1 if i < p else -1

    @cache
    def t(i, j, graph):
        # The slots are two distinguishable edges at every vertex.
        def adj(k):
            return [a for a, e in enumerate(graph) if k in e]

        result = Counter()
        for x, y in product(adj(i), adj(j)):
            if x == y:
                result[graph] -= m
            else:
                g = list(graph)
                h, b = g[x], g[y]
                if i < p and j < p or i >= p and j >= p:
                    factor = 1
                else:
                    factor = -1
                g[x] = (h[0], b[1])
                g[y] = (b[0], h[1])
                result[tuple(sorted(g))] += factor
        return result

    def act(i, a, power=1):
        out = defaultdict(int)
        for j in range(2 * p):
            if i == j:
                continue
            c = r(i, j) ** power / 2
            for graph, x in a.items():
                for h, v in t(i, j, graph).items():
                    out[h] += c * x * v
        return out

    result = defaultdict(int)
    for perm in permutations(range(p, 2 * p)):
        edges = tuple((i, j) for i, j in enumerate(perm) for _ in range(2))
        term = prod(r(i, j) for i, j in enumerate(perm))
        for i in range(2 * p):
            mate = perm[i] if i < p else perm.index(i)
            scalar = term * sg(i)
            deriv = r(i, mate)
            result[edges] += scalar * (
                2 * deriv**2
                - 2
                * sum(r(i, j) ** 2 for j in range(2 * p) if j != i and sg(i) == sg(j))
            )
            a = {edges: scalar}
            b = act(i, a)
            for g, v in b.items():
                result[g] -= 2 * deriv * v
            for g, v in act(i, a, 2).items():
                result[g] -= v
            for g, v in act(i, b).items():
                result[g] += v
    assert not any(result.values())
    t.cache_clear()
    return len(result)


def partitions(d, p, cap=None):
    if not p:
        if not d:
            yield ()
        return
    for n in range(min(d, cap if cap is not None else d), -1, -1):
        for lam in partitions(d - n, p - 1, n):
            yield (n,) + lam


def jack(d, p):
    """Construct Jack polynomials directly in symmetric monomials."""
    shapes = list(partitions(d, p))

    def energy(lam):
        return sum(a * (a - 1 + 4 * (p - i - 1)) for i, a in enumerate(lam))

    @cache
    def action(lam):
        out = Counter()
        for u in set(permutations(lam)):
            for j in range(p):
                for i in range(j):
                    hi, lo = u[i], u[j]
                    if hi <= lo:
                        continue
                    for h in range(1, hi - lo):
                        v = list(u)
                        v[i] -= h
                        v[j] += h
                        if sorted(v, reverse=True) == v:
                            out[tuple(v)] += 4 * (hi - lo)
        return out

    for lam in shapes:
        val = {lam: Q(1)}
        dif = defaultdict(int)
        for mu in shapes:
            if dif[mu]:
                assert energy(lam) > energy(mu)
                val[mu] = dif[mu] / (energy(lam) - energy(mu))
            if mu in val:
                for h, v in action(mu).items():
                    dif[h] += val[mu] * v
        yield lam, val


def at(poly, x):
    return sum(
        c * sum(prod(t**i for t, i in zip(x, u)) for u in set(permutations(lam)))
        for lam, c in poly.items()
    )


def jack_weight(lam, n):
    k = len(lam)
    coef = Q(1)
    for i, h in enumerate(lam):
        for j in range(h):
            a = h - j - 1
            b = sum(x > j for x in lam[i + 1 :])
            coef *= Q(a + 2 * b + 2, a + 2 * b + 1) * Q(
                n + 2 * (k - i) + j, 2 * (k - i) + j
            )
    return coef


def series(n, limit):
    # Expand the quaternion integral on C_ij=(1-t*x_i*y_j)^(-1) directly.
    from flint import fmpz_series

    x = (2, 7, -1)
    y = (1, -3, 4)
    t = fmpz_series([0, 1], prec=limit + 1)
    mat = tuple(tuple(1 / (1 - i * j * t) for j in y) for i in x)
    rhs = symmetric(mat, n) * prod(z**2 for row in mat for z in row)
    for d in range(limit + 1):
        coef = sum(
            jack_weight(lam, n) * at(poly, x) * at(poly, y)
            for lam, poly in jack(d, len(x))
        )
        assert rhs[d] == coef * rhs[0], (d, rhs[d], coef * rhs[0])
    return coef


if __name__ == "__main__":
    from flint import ctx

    ctx.cap = 18
    for n in 3, 4:
        val = direct(n)
        assert val == symmetric(C, n)
        print("direct symmetric", n, len(val))
    val = direct(3, True)
    assert val == mix2(C, expected(C, 3))
    print("direct mixed", 3, len(val))
    for n, p in [(5, 3), (7, 4), (9, 5)]:
        print("mixed differential", n, p, casimir(p, n))
    for n in [3, 4, 5, 6, 9, 10]:
        print("Jack", n, 14, series(n, 14))
