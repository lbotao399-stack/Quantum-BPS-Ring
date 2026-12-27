"""Free Fock calculation on independent symmetric component fields of USp(4)."""

from collections import defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import prod, factorial
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("enable assertions")


colours = list(combinations_with_replacement(range(4), 2))
flavours = list(combinations(range(4), 2))
letters = [(R, i) for R in flavours for i in colours]
index = {letter: i for i, letter in enumerate(letters)}


def symplectic(i, j):
    return (-1) ** i if j == (i ^ 1) else 0


def sign(seq):
    return (-1) ** sum(x > y for x, y in combinations(seq, 2))


def pfaff(word):
    if not word:
        yield (), 1
        return
    (R, i) = word[0]
    for a, (S, j) in enumerate(word[1:], 1):
        if R == S:
            continue
        assert R < S
        x = index[(R, S), tuple(sorted([i, j]))]
        for row, weight in pfaff(word[1:a] + word[a + 1 :]):
            yield (x, *row), (-1) ** (a - 1) * weight


def averaged():
    result = defaultdict(int)
    for i, j in flavours:
        for k, m in flavours:
            w = (
                2 * symplectic(i, j) * symplectic(k, m)
                + symplectic(i, k) * symplectic(j, m)
                - symplectic(i, m) * symplectic(j, k)
            )
            if not w:
                continue
            basis = [(t, v) for t in [0, 1] for v in range(4)] + [
                (2, i),
                (2, j),
                (3, k),
                (3, m),
            ]
            for row, c in pfaff(basis):
                result[tuple(sorted(row))] += c * w
    return {row: c for row, c in result.items() if c}


def reflect(row):
    sign0 = 1
    result = []
    for a in row:
        f, i = letters[a]
        if f in [(0, 2), (1, 3)]:
            f = (1, 3) if f == (0, 2) else (0, 2)
        if f in [(0, 3), (1, 2)]:
            sign0 *= -1
        result.append(index[(f, i)])
    return tuple(sorted(result)), sign0


def parity(poly, pi):
    out = defaultdict(int)
    for row, c in poly.items():
        other, phase = reflect(row)
        out[other] += phase * pi * c
        out[row] += c
    return {row: c for row, c in out.items() if c}


def inner(a, b):
    result = 0
    for row, c in a.items():
        if row not in b:
            continue
        # Multiply the product of the diagonal and off-diagonal covariances by 2^length.
        weight = prod(factorial(row.count(i)) for i in set(row))
        weight *= 2 ** sum(letters[i][1][0] == letters[i][1][1] for i in row)
        result += weight * c * b[row]
    return result


def R_tensor(F, G):
    yield F, G, 2
    yield G, F, -2
    if len(set(F + G)) == 4:
        for A in flavours:
            B = tuple(j for j in range(4) if j not in A)
            yield A, B, sign(F + G) * sign(A + B)


def C_tensor(first, second):
    for i, h in (first, first[::-1]):
        for j, k in (second, second[::-1]):
            yield tuple(sorted([j, h])), tuple(sorted([i, k])), 1
            if symplectic(i, j):
                for a in range(4):
                    yield (
                        tuple(sorted([a, h])),
                        tuple(sorted([a ^ 1, k])),
                        -symplectic(i, j) * symplectic(a, a ^ 1),
                    )


@cache
def interactions(a, b):
    F, first = letters[a]
    G, second = letters[b]
    result = defaultdict(int)
    for f, g, s in R_tensor(F, G):
        for i, j, t in C_tensor(first, second):
            u, v = sorted([index[(f, i)], index[(g, j)]])
            result[u, v] -= s * t
    return [(u, v, w) for (u, v), w in result.items() if w]


def apply(poly):
    out = defaultdict(int)
    for row, c in poly.items():
        for i, j in combinations(range(len(row)), 2):
            if letters[row[i]][0] == letters[row[j]][0]:
                continue
            base = row[:i] + row[i + 1 : j] + row[j + 1 :]
            for a, b, w in interactions(row[i], row[j]):
                out[tuple(sorted((*base, a, b)))] += c * w
    return {row: c for row, c in out.items() if c}


def control():
    # Tr(Phi^first Phi_I): free scalar singlet, with both orientations of each flavour.
    a = defaultdict(int)
    for F in flavours:
        G = tuple(i for i in range(4) if i not in F)
        for i, j in colours:
            u = index[F, (i, j)]
            v = index[G, tuple(sorted((i ^ 1, j ^ 1)))]
            a[tuple(sorted([u, v]))] += (
                (-1) ** (i + j) * sign(F + G) * (1 + int(i != j))
            )
    assert apply(a) == {x: 72 * w for x, w in a.items()}
    print("twice D2 on quadratic singlet", 72)


if __name__ == "__main__":
    control()
    state = averaged()
    print("support", len(state))
    for pi in [1, -1]:
        initial = parity(state, pi)
        norm = Q(inner(initial, initial), 2**6 * 4 * 100)
        print("reflection", pi, len(initial), "squared length", norm)
        nxt = apply(initial)
        print(
            "once",
            len(nxt),
            "D2 expectation",
            Q(inner(initial, nxt), 2 * inner(initial, initial)),
        )
