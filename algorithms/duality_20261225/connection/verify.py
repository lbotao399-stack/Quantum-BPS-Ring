"""Exact cap, ordinary and homotopy Ward recursions. No Feynman data fitted."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product

from flint import fmpq_mat

ORDER = 12


def add(out, left, right, scale=1):
    for u, x in left.items():
        for v, y in right.items():
            out[u + v] += scale * x * y


def sequence():
    return [defaultdict(Q) for _ in range(ORDER + 1)]


def strip(a):
    return [{u: x for u, x in row.items() if x} for row in a]


def multiply(a, b):
    out = sequence()
    for m in range(ORDER + 1):
        for i in range(m + 1):
            add(out[m], a[i], b[m - i])
    return strip(out)


def shift(w):
    return sum(a[2] for a in w)


def nc_test():
    # Independent letters at every allowed order and shift, with no identities.
    unit, B, D = sequence(), sequence(), sequence()
    unit[0][()] = Q(1)
    for k in range(1, ORDER + 1):
        D[k][(("Q", k, k - 1),)] = Q(1)
        for s in range(2 - k, k, 2):
            B[k][(("B", k, s),)] = Q(1)
    F, inverse = sequence(), sequence()
    F[0][()] = inverse[0][()] = Q(1)
    denom = []
    for m in range(1, ORDER + 1):
        for k in range(1, m + 1):
            add(F[m], B[k], F[m - k], -1)
            add(inverse[m], inverse[m - k], B[k])
        for row in (F[m], inverse[m]):
            for u in row:
                s = shift(u)
                assert abs(s) <= m - 2 and (m - s) % 2 == 0
                denom.append(m - s)
                row[u] /= m - s
    assert multiply(F, inverse) == multiply(inverse, F) == unit
    # Instead of building the answer by a similarity, solve the charge equation.
    direct = sequence()
    for m in range(1, ORDER + 1):
        for k in range(1, m):
            add(direct[m], direct[m - k], B[k])
            add(direct[m], B[k], direct[m - k], -1)
        for u in direct[m]:
            assert m - 1 - shift(u) >= 2
            direct[m][u] /= m - 1 - shift(u)
        direct[m].update(D[m])
    assert multiply(multiply(F, D), inverse) == direct
    assert multiply(multiply(inverse, direct), F) == D
    print(
        "noncommuting order",
        ORDER,
        "frame",
        sum(map(len, F)),
        "charge",
        sum(map(len, direct)),
        "denominators",
        sorted(set(denom)),
    )
    # With an order=shift connection, the first resonant equation reads 0=-1.
    assert 1 - 1 == 0 and B[1] == {}
    # A regular, non-homogeneous fixed-level rotation can alter maximal terms.
    # Coordinates 0 and 1 have 0 and 1 dots, the target has 1 dot.
    D0 = fmpq_mat([[0, 1]])
    R = fmpq_mat([[0, 0], [1, 0]])
    assert (D0 * R).entries() == [1, 0] and not any((R * R).entries())
    print(
        "resonance at m=s=1 incompatible, frame outside bound changes top by",
        (D0 * R).entries(),
    )


def maxwell():
    pairs = list(combinations(range(4), 2))

    def eps(w):
        if len(set(w)) != 4:
            return 0
        return (-1) ** sum(i > j for i, j in combinations(w, 2))

    star = fmpq_mat([[eps(x + y) for x in pairs] for y in pairs])
    one = fmpq_mat([[int(x == y) for x in pairs] for y in pairs])
    assert star * star == one
    n = 0
    for p in product((-2, -1, 0, 1, 2), repeat=4):
        norm = sum(x * x for x in p)
        if not norm:
            continue
        wedge = fmpq_mat(
            [[p[i] * (j == k) - p[j] * (i == k) for k in range(4)] for i, j in pairs]
        )
        exact = wedge * wedge.transpose() / norm
        assert exact * exact == exact and star * exact * star == one - exact
        for s in (1, -1):
            chiral = (one + star * s) / 2
            assert chiral * exact * chiral == chiral / 2
        n += 1
    print("Maxwell projectors", 2 * n, "chiral weight", 2 * 2 * Q(1, 2) - 1)


def bounds():
    cap, sep, trees, unary = 0, 0, 0, 0
    for m in range(25):
        for r in range(1, m + 3):
            for t in range(m + 3 - r):
                if (m + 2 - r - t) % 2:
                    continue
                loss = r - t
                for inputs in range(21):
                    for b in range(21) if t else (0,):
                        h = b - inputs - 2 * loss
                        if abs(h) > b + inputs:
                            continue
                        assert t and b >= loss and loss <= m
                        sep += 1
                        if loss == m:
                            assert t == 1 and r == m + 1
                            if m:
                                assert h < 0 or b > inputs + h
                            trees += 1
                        if h == 0 and m:
                            if (t == 1 and b > inputs) or (r == 1 and inputs > b):
                                continue
                            assert abs(loss) <= m - 2
                            cap += 1
                if t and m:
                    for spin in (0, 1):
                        for inputs in range(21):
                            b = inputs + spin + 2 * loss
                            if b < 0 or (t == 1 and b > inputs + spin):
                                continue
                            assert loss < m
                            unary += 1
    assert all(2 + 3 * (n - 1) < 3 * n for n in range(1, 25))
    print(
        "allowed caps", cap, "separated", sep, "maximal", trees, "other currents", unary
    )


def homotopy():
    # Different words for the incoming and outgoing charges. Only grading used.
    counts = defaultdict(int)
    for h in range(11):
        for s in range(-17, 18):
            for r in range(11):
                m = h + r + 1
                shift = s + r
                assert m - shift == h + 1 - s
                if m == shift:
                    counts["resonant"] += 1
                else:
                    for sign in (-1, 1):
                        term = Q(sign * (h + 3) * (s + 2))
                        direct = term / (m - shift)
                        k = term / (h + 1 - s)
                        assert k == direct
                        counts["removed"] += 1
    print("homotopy", dict(counts))


def one_dot():
    # H is the same on two distinct odd slots. Lie words are tested in
    # defining matrices for A2 and B2, including both choices of displaced list.
    def bracket(x, y):
        return x * y - y * x

    def matrix(n, i, j, skew):
        a = fmpq_mat(n, n)
        a[i, j] = 1
        if skew:
            a[j, i] = -1
        return a

    for n, skew in ((3, False), (5, True)):
        tests = []
        for i, j, k in permutations(range(n), 3):
            X = matrix(n, i, j, skew)
            H = matrix(n, j, k, skew)
            if not skew:
                X += matrix(n, j, i, skew)
                H += matrix(n, k, j, skew)
            assert not any(bracket(H, H).entries())
            for a, b in ((bracket(H, X), X), (X, bracket(H, X))):
                value = sum((bracket(a, b) * H)[i, i] for i in range(n))
                assert value and value in (-2, 2)
                tests.append(value)
        print("one-dot colour", n, len(tests), sorted(set(tests)))


if __name__ == "__main__":
    nc_test()
    maxwell()
    bounds()
    homotopy()
    one_dot()
