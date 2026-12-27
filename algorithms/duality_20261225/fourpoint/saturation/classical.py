"""Classical series. Polynomial identities over Q[t] and independent stress residues."""

from math import factorial, prod
from itertools import permutations, combinations

from flint import fmpq as Q, fmpq_poly as Poly

from singlet import coefficient, components, mixing

if not __debug__:
    raise RuntimeError("enable assertions")


def det(A):
    n = len(A)
    return sum(
        (-1) ** sum(x > y for x, y in combinations(s, 2))
        * prod(A[i][x] for i, x in enumerate(s))
        for s in permutations(range(n))
    )


def polynomial(series):
    t = Poly([0, 1])
    C = 2 * t
    if series == "A":
        v, w, offset = -2, -t, -4 * t
        expected = -122880 * t**2
        cyc = 983040 * t * (t - 3) * (t - 2) ** 2 * (12 * t**2 + 43 * t + 15)
    elif series == "BD":
        v, w, offset = -4, 2 - t, -8 * (t - 2)
        expected = -245760 * t * (t - 2)
        cyc = 983040 * (t - 6) ** 2 * (t - 2) ** 2 * (12 * t**2 + 59 * t - 49)
    else:
        v, w, offset = -1, -t - 1, -2 * (t + 1)
        expected = -61440 * t * (t + 1)
        cyc = 491520 * (t - 2) ** 2 * (t + 1) * (t + 3) * (2 * t - 3) * (12 * t + 23)
    a = 2 + v + w
    b = 2 * v + 2 * w + v * w
    c = 2 * v * w
    H = [
        [0, 0, 0, -16 * c],
        [2 * C, 12 * C, 0, -16 * offset],
        [-10, -12, 6 * C, 16 * b - C * C],
        [0, 0, -10, -16 * a - C],
    ]
    row = [1, 0, 2, 4]
    orbit = []
    for _ in range(4):
        orbit.append(row)
        row = [
            sum(x * y for x, y in zip(row, col, strict=True))
            for col in zip(*H, strict=True)
        ]
    assert det(H) == expected and det(orbit) == cyc
    print(series, "determinant", det(H), "cyclic", det(orbit))


def binomial(a, k):
    return prod(((a - i) / (i + 1) for i in range(k)), start=Q(1))


def orthogonal(M):
    moving = -16 * sum(
        binomial(Q(1, 2), M - j) * (-1) ** M * (2 - j) / 3 ** (j + 2)
        for j in range(M + 1)
    )
    fixed = (-1) ** (M + 1) * Q(32 * M - 76, 3 ** (M + 2))
    return moving + fixed, moving - fixed


def cases():
    for N in range(3, 14):
        m = Q(2 * N - 3, 2)
        v = 4 * binomial(m, N + 1) + 6 * binomial(m, N)
        h = -Q(3 * factorial(2 * N - 2), 4**N * factorial(N - 1) * factorial(N - 2))
        assert v * (N**2 - 1) / 4 == h == coefficient("A", N - 1)[1]
    print("unitary moving residues", 3, 13)
    for M in range(5, 25):
        a, b = orthogonal(M)
        assert a > 0
        if M == 5:
            assert not b
            continue
        s = (
            coefficient("D" if M % 2 == 0 else "B", M // 2)[1]
            if M > 6
            else coefficient("A", 3)[1]
        )
        assert b > 0 and -b * M * (M - 1) / 4 == s
    assert orthogonal(7)[0] / orthogonal(5)[0] > Q(148, 84 * 9)
    print(
        "orthogonal fixed and moving residues",
        5,
        24,
        "cut ratio",
        orthogonal(7)[0] / orthogonal(5)[0],
    )
    for family, r in [
        ("A", 2),
        ("D", 4),
        ("G", 2),
        ("F", 4),
        ("E", 6),
        ("E", 7),
        ("E", 8),
    ]:
        d, C, comp = components(family, r)
        H, B = mixing(d, C, comp)
        t = C / 2
        assert sorted(set(x for x, _ in comp)) == [-C, -2 - t / 3, 2]
        row = [1, 0, 2]
        orbit = []
        b = -2 - t / 3
        # L^2=(2+b)L-2b I+(C+2)(C+b)D/d.
        h = [
            [0, 0, 20 * b],
            [2 * C, 12 * C, -10 * (C + 2) * (C + b) / d],
            [-10, -12, 6 * C - 10 * (2 + b)],
        ]
        for _ in range(3):
            orbit.append(row)
            row = [
                sum(x * y for x, y in zip(row, col, strict=True))
                for col in zip(*h, strict=True)
            ]
        assert det(orbit) and det(h)
        assert H.det() == det(h) * (64**2 if family == "D" else 1)
        print(family + str(r), "three channels", det(h), det(orbit))
    for r in range(2, 16):
        k, c = coefficient("C", r)
        assert k == r - 1 and c == -Q(
            r * (2 * r + 1) * factorial(2 * r - 1), 8 * 16 ** (r - 1) * factorial(r - 1)
        )
    print("symplectic leading sphere coefficients", 2, 15)


if __name__ == "__main__":
    for name in ("A", "BD", "C"):
        polynomial(name)
    cases()
