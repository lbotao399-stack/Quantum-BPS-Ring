"""Independent exterior multiplication, free Gaussian and numerical-frame checks."""

from collections import defaultdict, Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import factorial as fac, prod

from flint import fmpz_mat

if not __debug__:
    raise RuntimeError("enable assertions")


def sign(seq):
    return (-1) ** sum(a > b for a, b in combinations(seq, 2))


def total(terms):
    r = defaultdict(int)
    for a, c in terms:
        for x, v in a.items():
            r[x] += c * v
    return {x: v for x, v in r.items() if v}


def single(i):
    return {1 << i: 1}


def reverse_mask(m):
    # k-th bit counts the parity of the support strictly above k.
    m >>= 1
    m ^= m >> 1
    m ^= m >> 2
    m ^= m >> 4
    m ^= m >> 8
    m ^= m >> 16
    return m


def times(a, b):
    out = defaultdict(int)
    for x, c in a.items():
        m = reverse_mask(x)
        for y, d in b.items():
            if not x & y:
                out[x | y] += (-1) ** ((y & m).bit_count()) * c * d
    return {x: v for x, v in out.items() if v}


def det(a):
    if not a:
        return {0: 1}
    return total(
        (times(x, det([row[:j] + row[j + 1 :] for row in a[1:]])), (-1) ** j)
        for j, x in enumerate(a[0])
    )


def matrix_product(a, b):
    return [
        [
            total((times(x, y), 1) for x, y in zip(row, col, strict=True))
            for col in zip(*b, strict=True)
        ]
        for row in a
    ]


def commutator(a, b):
    return [
        [total([(x, 1), (y, -1)]) for x, y in zip(row, col, strict=True)]
        for row, col in zip(matrix_product(a, b), matrix_product(b, a), strict=True)
    ]


def tr(a):
    return total((row[i], 1) for i, row in enumerate(a))


def modes(m):
    return [[single(m * i + j) for j in range(m)] for i in range(4)]


def bilinear(q, v):
    return total((times(x, v[i ^ 1]), (-1) ** i) for i, x in enumerate(q))


def tensor(q):
    return [[bilinear(u, v) for v in q] for u in q]


def scalar(u, v):
    return [
        [
            total(
                [
                    (times(u[i], v[j ^ 1]), -((-1) ** j)),
                    (times(v[i], u[j ^ 1]), (-1) ** j),
                ]
            )
            for j in range(len(u))
        ]
        for i in range(len(u))
    ]


def potential(r):
    m = 2 * r - 2
    nu = modes(m)
    labels = list(combinations(range(4), 2))
    dual = [sign(a + labels[5 - i]) for i, a in enumerate(labels)]
    S = [scalar(nu[i], nu[j]) for i, j in labels]
    w = total(
        (
            tr(matrix_product(commutator(S[i], S[j]), commutator(S[5 - i], S[5 - j]))),
            dual[i] * dual[j],
        )
        for i, j in product(range(6), repeat=2)
    )
    t = det(tensor(nu))
    assert w == {x: 48 * c for x, c in t.items()} and w
    # Antisymmetric Yukawa source on a single unconstrained transverse index.
    for d in range(m):
        a = total(
            (
                times(S[labels.index(tuple(sorted((i, j))))][d][k], nu[h][k]),
                sign((i, j, h)),
            )
            for i, j, h in permutations([0, 1, 2])
            if i < j
            for k in range(m)
        )
        assert not a
    print(
        "rank",
        r,
        "nonzero eight-mode monomials",
        len(t),
        "potential coefficient",
        -Q(48, 2 * 64 * 6),
    )


def profiles(p):
    x = modes(2 * p)
    t = tensor(x)
    h = det([row[:2] for row in t[:2]])
    z = scalar(x[0], x[1])
    a = z
    powh = {0: 1}
    e = [{0: 1}]
    traces = []
    for j in range(1, p + 1):
        if j > 1:
            a = matrix_product(a, z)
        a = matrix_product(a, z)
        powh = times(powh, h)
        w = tr(a)
        assert w == {x: -2 * (-1) ** j * c for x, c in powh.items()}
        traces.append(w)
        b = total((times(v, w), -1) for v, w in zip(e, traces[::-1], strict=True))
        assert all(c % (2 * j) == 0 for c in b.values())
        e.append({x: c // (2 * j) for x, c in b.items()})
        assert e[-1] == {x: (-1) ** j * c for x, c in powh.items()}
    assert powh == {(1 << (4 * p)) - 1: fac(2 * p + 1)}
    print("maximal scalar power", p, "top coefficient", next(iter(powh.values())))


def exterior(r):
    m = 2 * r - 2
    t = tensor(modes(m))
    a = det([row[:2] for row in t[:2]])
    b = det([row[2:] for row in t[2:]])
    w = times(a, b)
    u = det(t)
    whole = (1 << (4 * m)) - 1
    powers = [{0: 1}]
    for _ in range(r - 1):
        powers.append(times(powers[-1], u))
    v = {0: 1}
    for p in range(1, r + 1):
        x = times(v, powers[r - p])
        expected = fac(2 * p - 1) * fac(2 * r - 1) * fac(2 * r + 1) // fac(2 * p + 1)
        assert x == {whole: expected}
        print("mode integral", r, p, expected)
        if p < r:
            v = times(v, w)


def character(r, p):
    # Characteristic coefficient by direct principal minors of a symmetric
    # complex Gaussian times the symplectic form.
    c = Counter()
    for indices in combinations(range(2 * r), 2 * p):
        for J in permutations(indices):
            key = tuple(
                sorted(
                    tuple(sorted((i, j ^ 1))) for i, j in zip(indices, J, strict=True)
                )
            )
            c[key] += sign(J) * (-1) ** sum(J)
    value = Q(0)
    for key, v in c.items():
        value += (
            v
            * v
            * prod(fac(h) for h in Counter(key).values())
            * Q(1, 2 ** sum(i != j for i, j in key))
        )
    assert value == Q(fac(2 * r + 1), 4**p * fac(2 * r - 2 * p + 1))
    print("Gaussian", r, p, value)


def exact_modes(spacetime, polarizations):
    a = []
    for x, (u, v) in zip(spacetime, polarizations, strict=True):
        for y in (u, v):
            for i in range(2):
                s = [int(i == 0), int(i == 1), *x[i]]
                a.append([p * t for p in y for t in s])
    return int(fmpz_mat(a).det())


def checks():
    e = [[int(i == j) for i in range(4)] for j in range(4)]
    x = [
        [[a, b], [c, d]]
        for a, b, c, d in [(1, 2, 3, 4), (2, 1, 5, 3), (4, 5, 8, 2), (5, 9, 7, 1)]
    ]
    pol = [(e[0], e[1]), (e[2], e[3])] * 2

    def diff(i, j):
        return int((fmpz_mat(x[i]) - fmpz_mat(x[j])).det())

    det0 = exact_modes(x, pol)
    assert det0 == diff(0, 2) ** 2 * diff(1, 3) ** 2 and det0
    y = [[[2 * j + 1, 0], [0, j * j]] for j in range(4)]
    schur = [([1, j * j, 0, 0], [0, 0, 1, 3 * j + 1]) for j in range(4)]
    assert exact_modes(y, schur) == 0
    print("exact modes", det0, "Schur", exact_modes(y, schur))
    for r in range(2, 101):
        for p in range(1, r + 1):
            n = 2 * p + 2
            d = r - p
            # Strip powers of pi and of the coupling.
            mode = Q(fac(2 * p - 1) * fac(2 * r - 1) * fac(2 * r + 1), fac(2 * p + 1))
            sphere_norm = Q(fac(2 * r + 1), 4**p * fac(2 * d + 1))
            amplitude = (
                Q(1, 4**r * fac(2 * r - 1))
                * mode
                * Q(1, 16**d * fac(d))
                * (6 * (n - 2) * (n - 1)) ** 2
            )
            response = -2 * amplitude / sphere_norm / 72 / (n - 2) / (n - 1)
            assert response == -Q(fac(2 * d + 1), 64**d * fac(d))
            # Hook and content formula on the transposed four-row shape.
            shape = [n - 2, n - 2, 2, 2]
            hook = prod(
                length - j + sum(v > j for v in shape[i + 1 :])
                for i, length in enumerate(shape)
                for j in range(length)
            )
            specht = fac(2 * n) // hook
            assert specht == Q(
                fac(2 * n) * (n - 1) * (n - 2) ** 2 * (n - 3), 12 * fac(n + 1) * fac(n)
            )

            def rising(a, j):
                return prod(range(a, a + j))

            plane = Q(
                rising(2 * p, 4) * rising(2, 2), rising(2 * r, 4) * rising(2 * p, 2)
            )
            for j in range(1, p):
                plane *= Q(rising(2 * j, 2), rising(2 * d + 2 * j, 2))
            pairs = 3 * Q(fac(n), 24 * fac(n - 4))
            vol = Q(fac(n - 1), 24 * fac(n - 5)) if n > 4 else 0
            length = Q(fac(2 * n), 2**n * fac(n) * specht) * plane * (pairs - vol)
            k = (
                Q(4**n, 4**r * fac(2 * r - 1) * (n + 2) * (n + 3))
                * Q(1, 16**d * fac(d))
                * Q(mode, fac(2 * p - 1) ** 2)
            )
            assert -k * length / response == Q(
                24 * n**2 * (n + 1) ** 2, (n - 2) * (n + 3) * (2 * r + 2) * (2 * r + 3)
            )
    print("mode, response and signed trace formulas", 5049)


if __name__ == "__main__":
    checks()
    for r in (2, 3):
        potential(r)
    for p in range(1, 5):
        profiles(p)
    for r in range(2, 5):
        exterior(r)
        for p in range(1, r + 1):
            character(r, p)
