"""Direct slot determinants, signs and defining-trace polarizations."""

from itertools import permutations, product
from math import factorial

from flint import fmpz_mat

from last import data, sign, trace

if not __debug__:
    raise RuntimeError("enable assertions")


def odd(m, planar):
    if planar:
        edges = [(0, j) for j in range(1, m)]
        slots = [0] + [1] * (m - 1)
        moves = [(j, 2) for j in range(1, m)]
    else:
        edges = [(0, 1)] + [(i, j) for j in range(2, m) for i in range(2)]
        slots = [0, 1] + [2] * (m - 2)
        moves = [(0, 2)] + [(j, i) for j in range(2, m) for i in range(2)]
    n = len(edges)
    # At the top all 2n distinguished slot derivatives and all n common
    # translations must enter the odd incidence product.
    inc = [[i for i, e in enumerate(edges) if j in e] for j in range(m)]
    assert len(moves) == n
    total = 0
    checked = 0
    for placed in product(*(permutations(row) for row in inc)):
        M = fmpz_mat(3 * n, 3 * n)
        pos = 0
        correction = 1
        for j, row in enumerate(placed):
            # The original fields are odd. The independent odd coefficients
            # for their polarized derivatives are taken in original order.
            correction *= sign(row)
            for k in row:
                M[3 * k + slots[j], pos] = 1 if edges[k][0] == j else -1
                pos += 1
        for j, c in moves:
            for k in inc[j]:
                M[3 * k + c, pos] = 1 if edges[k][0] == j else -1
            pos += 1
        det = int(M.det())
        assert abs(det) == 1
        total += correction * det
        checked += 1
        if not planar and m > 2:
            # Exchange one pair of cubic labels, retaining leg order.
            # The new order of the two odd survivors contributes -1.
            L = fmpz_mat(M)
            for i in range(3):
                for k in range(3 * n):
                    L[i + 3, k], L[i + 6, k] = M[i + 6, k], M[i + 3, k]
            assert -L.det() == det
    assert abs(total) == checked
    return total


def coefficient(x, rest):
    # Expands tr(x+t_1 A_1+...+t_k A_k)^(2k), retaining 0 or 1
    # occurrence of each label. No assumption about alternating positions.
    d, k = x.ncols(), len(rest)
    unit = fmpz_mat(d, d)
    for i in range(d):
        unit[i, i] = 1
    terms = {0: unit}
    for _ in range(2 * k):
        new = {}
        for mask, v in terms.items():
            for bit, a in [(0, x)] + [(1 << j, u) for j, u in enumerate(rest)]:
                if mask & bit:
                    continue
                new[mask | bit] = new.get(mask | bit, fmpz_mat(d, d)) + v * a
        terms = new
    return trace(terms[(1 << k) - 1])


def check(m, planar):
    degree = m - 1
    for family in ("A", "B", "C", "D"):
        s, gh, _ = data(family, m, planar)
        for x in s[: 1 if planar else 2]:
            for test in range(3):
                rest = [
                    (j + 1) * x.transpose() + gh[(j + test) % len(gh)] + (j + 3) * x
                    for j in range(degree)
                ]
                ans = 2 * factorial(degree)
                for a in rest:
                    ans *= trace(x * a)
                got = coefficient(x, rest)
                assert got * x.rank() ** (degree - 1) == ans
    print(
        "plane" if planar else "three",
        m,
        odd(m, planar),
        "trace tests",
        (12 if planar else 24),
    )


if __name__ == "__main__":
    for m in range(2, 6):
        check(m, False)
        check(m, True)
