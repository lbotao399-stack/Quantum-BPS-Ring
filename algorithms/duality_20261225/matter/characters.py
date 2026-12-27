"""Invert the charged electric integral.  Independently specialize a class S trinion."""

from collections import Counter
from functools import cache
from itertools import permutations, combinations, product
from math import prod, isqrt


def scalar(z, b):
    return sum(x * y for x, y in zip(z, b, strict=True))


def sign(w):
    return (-1) ** sum(a > b for a, b in combinations(w, 2))


def pleth(v, exps):
    """Multiply by a product of (1-x^d)^(-e_d)."""
    v = list(v)
    for d, e in exps.items():
        assert d >= 1
        for _ in range(e):
            for j in range(d, len(v)):
                v[j] += v[j - d]
        for _ in range(-e):
            for j in range(len(v) - 1, d - 1, -1):
                v[j] -= v[j - d]
    return v


def denominator(n, L):
    """Affine Weyl orbit of twice rho, before the finite permutations."""
    rho = tuple(range(n - 1, -n, -2))
    b = (isqrt(scalar(rho, rho) + 4 * n * L) + n - 1) // (2 * n)
    vectors = []
    for init in product(range(-b, b + 1), repeat=n - 1):
        shifts = init + (-sum(init),)
        u = tuple(a + 2 * n * k for a, k in zip(rho, shifts))
        h = (scalar(u, u) - scalar(rho, rho)) // (4 * n)
        if h <= L:
            assert h >= 0 and h % 2 == 0
            vectors.append((h, u))
    return vectors


def charged(n, L):
    # Haar denominator times the ghosts is a product of two affine
    # denominators. Fix the Weyl permutation of the first one.
    M = L // (n - 1)
    D = L + M
    vectors = denominator(n, D)
    perms = [(w, sign(w)) for w in permutations(range(n))]
    data = Counter()
    for (a, z), (b, y) in product(vectors, repeat=2):
        if a + b > D:
            continue
        for w, s in perms:
            d = tuple(sorted((z[i] - y[j]) // 2 for i, j in enumerate(w)))
            # Triangle bound must include all baryon shifts.
            if sum(map(abs, d)) <= D - a - b + n * M:
                data[a + b, d] += s
    data = {k: v for k, v in data.items() if v}
    # Positive hyper with one torus weight. Number and twice-weight.
    hy = [[0] * (D + 1) for _ in range(D + 1)]
    hy[0][0] = 1
    for step in range(1, D + 1, 2):
        for _ in range(2 * n):
            for d in range(step, D + 1):
                for j in range(1, d - step + 2):
                    hy[d][j] += hy[d - step][j - 1]

    @cache
    def both(charge):
        out = [0] * (D + 1)
        for x in range(charge, D + 1):
            for a in range(x, D + 1, 2):
                for b in range(x - charge, D - a + 1, 2):
                    out[a + b] += hy[a][x] * hy[b][x - charge]
        return out

    @cache
    def combine(ds):
        if len(ds) == 1:
            return both(ds[0])
        f = both(ds[0])
        g = combine(ds[1:])
        v = [0] * (D + 1)
        for i in range(ds[0], D + 1, 2):
            for j in range(sum(ds[1:]), D - i + 1, 2):
                v[i + j] += f[i] * g[j]
        return v

    answer = []
    for number in range(M + 1):
        v = [0] * (D + 1)
        for (h, d), value in data.items():
            ds = tuple(sorted(abs(number - x) for x in d))
            if h + sum(ds) > L + number:
                continue
            a = combine(ds)
            for i in range(sum(ds), L + number - h + 1, 2):
                v[i + h] += value * a[i]
        answer.append(v[: L + number + 1])
    print(
        "electric",
        n,
        "twice weight",
        L,
        "shifts",
        len(vectors),
        "orbit rows",
        len(data),
    )
    return answer


def reconstruct(n, L):
    sectors = charged(n, L)
    v = [0] * (L + 1)
    for m, series in enumerate(sectors):
        assert all(x >= 0 for x in series)
        assert not any(series[: m * n])
        for d, c in enumerate(series):
            if not c:
                continue
            v[d - m] += (m + 1) * c
            if m and d + m <= L:
                v[d + m] -= (m - 1) * c
    return pleth(v, {j: 2 for j in range(2, L + 1, 2)})


def puncture(shape):
    return sorted(j for r in shape for j in range(1 - r, r, 2))


def degrees(shape):
    # Twice the spins of End_0 in the specified embedding.
    c = Counter(
        j + 2
        for a, b in product(shape, repeat=2)
        for j in range(abs(a - b), a + b - 1, 2)
    )
    c[2] -= 1
    return c


def trinion(n, L):
    full = (1,) * n
    tail = (n - 2, 1, 1)
    principal = (n,)
    y = puncture(tail)
    r = puncture(principal)
    rho = tuple(range(n - 1, -1, -1))
    shifts = [a - b for a, b in zip(y, r)]
    costs = [sum(shifts[:j]) for j in range(1, n)]
    assert min(costs) > 0

    def parts(t, b, v):
        if t == n - 1:
            yield tuple(sum(v[j:]) for j in range(n))
            return
        for i in range(b // costs[t] + 1):
            yield from parts(t + 1, b - i * costs[t], v + [i])

    # The specialized character at y is a ratio of alternants. Resolve
    # repeated torus arguments by the confluent Vandermonde.
    distinct = [i for i in range(n) if i == 0 or y[i] != y[i - 1]]
    blocks = list(zip(distinct, distinct[1:] + [n]))
    p = [
        (w, sign(w))
        for w in permutations(range(n))
        if all(tuple(sorted(w[i:j])) == w[i:j] for i, j in blocks)
    ]

    def alt(mu):
        a = Counter()
        for w, s in p:
            v = [mu[j] for j in w]
            power = scalar(v, y) - scalar(mu, y)
            if power <= L:
                a[power] += s * prod(
                    v[i] - v[j]
                    for b, e in blocks
                    for i, j in combinations(range(b, e), 2)
                )
        return a

    rows = [0] * (L + 1)
    den = alt(rho)
    pairs = list(combinations(range(n), 2))
    cnt = 0
    for lam in parts(0, L, []):
        cnt += 1
        min_degree = scalar(lam, shifts)
        mu = tuple(a + b for a, b in zip(lam, rho))
        dim = prod(mu[i] - mu[j] for i, j in pairs) // prod(j - i for i, j in pairs)
        terms = [0] * (L + 1 - min_degree)
        for j, c in alt(mu).items():
            if j < len(terms):
                terms[j] = c * dim * dim
        # Reciprocal of principal specialization.
        terms = pleth(terms, Counter(2 * (mu[i] - mu[j]) for i, j in pairs))
        for j, c in enumerate(terms):
            rows[min_degree + j] += c
    for i in range(L + 1):
        rows[i] -= sum(c * rows[i - j] for j, c in den.items() if 0 < j <= i)
        rows[i], rem = divmod(rows[i], den[0])
        assert rem == 0
    factors = Counter()
    for a, shape in ((2, full), (1, tail), (-1, principal)):
        for j, c in degrees(shape).items():
            for d in range(j, L + 1, 2):
                factors[d] += a * c
    factors.subtract(2 * (j - i) for i, j in pairs)
    print("trinion", n, "finite highest weights", cnt)
    return pleth(rows, factors)


def exceptional_ode(L):
    def sigma(j, a):
        return sum(i**a for i in range(1, j + 1) if j % i == 0)

    v = [1]
    for d in range(1, L // 2 + 1):
        z = sum(
            (715 * sigma(i, 3) - (12 * (d - i) + 13) * sigma(i, 1)) * v[d - i]
            for i in range(1, d + 1)
        )
        q, r = divmod(z, 3 * d * (d + 2))
        assert not r
        v.append(q)
    return [v[j // 2] if j % 2 == 0 else 0 for j in range(L + 1)]


if __name__ == "__main__":
    for n, L in [(3, 60), (4, 30), (5, 20), (6, 16), (7, 10)]:
        a = reconstruct(n, L)
        b = trinion(n, L)
        assert a == b, (a, b)
        if n == 3:
            assert a == exceptional_ode(L)
        print("common", *a)
