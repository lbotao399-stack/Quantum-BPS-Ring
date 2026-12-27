"""Dimension-four singlets of all simple types from Weyl characters and crossing."""

from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from math import prod, factorial
from pathlib import Path
import sys

from flint import fmpq as Q, fmpq_mat as M

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from marginal import system, dot, cartan, marginal, weak  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def pair(x, h, y):
    return dot(x, tuple(dot(a, y) for a in h))


@cache
def components(g, r):
    # Racah-Speiser cancellation applied to Sym^2(ad).
    h, orbits = system(g, r)
    cart = cartan(g, r)
    roots = [x for vs in orbits.values() for x in vs]
    t = max(orbits) // 2
    lengths = [h[j][j] // 2 for j in range(r)]
    weights = roots + [tuple(-a for a in root) for root in roots] + [(0,) * r] * r
    d = len(weights)
    mult = Counter(
        tuple(a + b for a, b in zip(v, w, strict=True))
        for v, w in combinations_with_replacement(weights, 2)
    )
    highest = Counter()
    for mu, m in mult.items():
        y = list(mu)
        while True:
            b = [dot(row, y) + 1 for row in cart]
            if 0 in b:
                break
            if min(b) > 0:
                highest[tuple(y)] += m
                break
            j = b.index(min(b))
            y[j] -= b[j]
            m = -m

    def casimir(w):
        return Q(pair(w, h, w) + 2 * dot(w, lengths), t)

    def dimension(w):
        p = tuple(dot(row, w) + k for row, k in zip(h, lengths, strict=True))
        v = prod(Q(dot(p, a), dot(lengths, a)) for a in roots)
        assert v.q == 1
        return int(v)

    C = casimir(max(roots, key=sum))
    result = []
    for w, m in highest.items():
        if m:
            assert m == 1
            result.append((casimir(w) / 2 - C, dimension(w)))
    result.sort(reverse=True)
    assert result[0][0] == 2 and result[-1] == (-C, 1)
    assert sum(n for value, n in result) == d * (d + 1) // 2
    assert sum(value * n for value, n in result) == C * d / 2
    assert sum(value**2 * n for value, n in result) == 3 * C * C * d / 4
    return d, C, tuple(result)


def diagonal(a):
    return M([[x * int(i == j) for j in range(len(a))] for i, x in enumerate(a)])


def mixing(d, C, comp):
    c = [x for x, n in comp]
    z = [n for x, n in comp]
    n = len(c)
    W = diagonal(z)
    Id = diagonal([1] * n)
    L = diagonal(c)
    v = M([[x] for x in c])
    B = v * v.transpose() * W / (C * d)
    K = M(n, n)
    for i, x in enumerate(c):
        for j, y in enumerate(c):
            if C + x + y:
                K[i, j] = ((C + x) * int(i == j) / 2 - B[i, j]) / (C + x + y)
            else:
                assert i == j
        if C + 2 * x == 0:
            K[i, i] = Q(1, 2) - sum(K[i, j] for j in range(n))
    assert W * K == K.transpose() * W
    assert 2 * K * K == Id + K and 2 * K * v == -v
    assert 2 * K * L * K == B - L - C * Id
    G = 48 * W * (6 * Id + 2 * K)
    H = -12 * L - 4 * L * K + 8 * B
    assert G * H == H.transpose() * G
    assert H == 8 * C * Id - 4 * L + 16 * K * L * K - 4 * L * K
    Hq = G.inv() * diagonal([Q(144 * 80**2, 7)] + [0] * (n - 1))
    assert G * Hq == Hq.transpose() * G
    return H, Hq


def polynomial(H, B):
    # The first variation of det(x-H) is minus the resolvent numerator.
    # At rank one linearity in the perturbation is exact.
    a = H.charpoly()
    b = a - (H + B).charpoly()
    assert (H + 2 * B).charpoly() == a - 2 * b
    return a, b


def coefficient(g, r):
    a = marginal(g, r, (1,) * r)
    b = weak(a[max(a)], r)
    k = next(i for i, x in enumerate(b) if x)
    s = b[k]
    return k, Q(s.numerator, s.denominator)


def unitary(N):
    # Eq. (A.8), (A.9) and (3.19) of arXiv:1610.01425.
    n = Q(N)
    m = n**2
    G = M(
        [
            [(7 * m + 2) / 2, m + 6, (7 * m - 8) / n, (9 * m - 16) / (2 * n)],
            [0, 2 * (3 * m - 2), 2 * (m - 4) / n, (7 * m - 8) / n],
            [0, 0, (3 * m * m - 8 * m + 24) / m, (m * m - 16 * m + 48) / (2 * m)],
            [0, 0, 0, (7 * m * m - 32 * m + 96) / (4 * m)],
        ]
    )
    H = M(
        [
            [13 - 2 * m, -6 * (2 * m + 7), (21 * m + 16) / n, (32 - 53 * m) / (2 * n)],
            [0, -12 * (6 * m + 1), 6 * (m + 16) / n, -3 * (33 * m - 32) / n],
            [
                0,
                0,
                (-11 * m * m + 96 * m - 128) / m,
                (3 * m * m + 112 * m - 256) / (2 * m),
            ],
            [0, 0, 0, (-59 * m * m + 64 * m - 512) / (4 * m)],
        ]
    )
    for i in range(4):
        for j in range(i):
            G[i, j] = G[j, i]
            H[i, j] = H[j, i]
    G *= 3 * (m - 1)
    H *= -6 * n * (m - 1)
    kappa = Q(
        3 * factorial(5) ** 2 * factorial(2 * N - 2),
        7 * 4 ** (N - 1) * factorial(N - 1) * factorial(N - 2),
    )
    b = M([[1, 0, 1, 0]])
    V = -kappa * b.transpose() * b
    if N == 3:
        assert G.rank() == 3 and (G + H + V).rank() == 3
        G, H, V = (
            M([[a[i, j] for j in range(3)] for i in range(3)]) for a in (G, H, V)
        )
    return G.inv() * H, G.inv() * V


def check(g, r):
    d, C, comp = components(g, r)
    H, B = mixing(d, C, comp)
    k, mode = coefficient(g, r)
    a, b = polynomial(H, B * mode)
    inactive = a.gcd(b).degree()
    assert a[0] and inactive == (2 if (g, r) == ("D", 4) else 0)
    if g == "A":
        assert (a, b) == polynomial(*unitary(r + 1))
    if g == "C":
        assert k == r - 1
        assert B[0, 0] * d / 8 == Q(24 * 16 * 25, 2 * 7 * (2 * r + 2) * (2 * r + 3))
        from traces import rows

        mat, row = rows(r, False, 1)
        assert row == [0, 0, 24, 24]
        assert a == (M([[Q(z.get(j, 0), 2) for j in range(4)] for z in mat])).charpoly()
    print(
        g + str(r),
        "symmetric square",
        [(str(x), m) for x, m in comp],
        "power in 1/y",
        k,
        "sphere",
        mode,
        "trace",
        B[0, 0] * mode,
        "inactive",
        inactive,
    )
    if g + str(r) in ("A2", "B3", "B4", "C3", "C4", "D4", "G2", "F4"):
        print("denominator", a)
        print("numerator divided by sphere", b / mode)


if __name__ == "__main__":
    for g, lo, hi in (
        ("A", 2, 9),
        ("B", 3, 10),
        ("C", 2, 10),
        ("D", 4, 10),
        ("E", 6, 8),
        ("F", 4, 4),
        ("G", 2, 2),
    ):
        for r in range(lo, hi + 1):
            check(g, r)
