"""Full binomial rows, including negative shifts, and a direct classical marker test."""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, prod
from flint import fmpq, fmpq_mat, fmpz_mat


def multiply(a, b):
    if a & b:
        return 0
    return (-1) ** sum(
        (b & ((1 << i) - 1)).bit_count() for i in range(a.bit_length()) if (a >> i) & 1
    )


def add(A, B):
    C = Counter(A)
    C.update(B)
    return {k: v for k, v in C.items() if v}


def times(A, B):
    C = Counter()
    for (i, a), u in A.items():
        for (j, b), v in B.items():
            C[i + j, a | b] += multiply(a, b) * u * v
    return {k: v for k, v in C.items() if v}


def scale(A, b):
    return {k: u * b for k, u in A.items() if u * b}


def classical():
    # Assign independent coefficients eta_H,E,F, xi_H,E,F, then all L_i and M_i.
    # Marker degree tracks linear slots. The u exponent is fixed by dimensions.
    one = {(0, 0): 1}
    for r in range(3, 7):
        B = []
        Ks = []
        for i in range(r):
            L = {(0, 1 << (6 + i)): 1}
            M = {(0, 1 << (6 + r + i)): 1}
            Ks.append(times(L, M))
            v = [(i + 1) ** p + (-1) ** p for p in (1, 2, 3)]
            coeff = []
            for j in range(3):
                h = add(times({(1, 1 << j): 1}, L), times({(1, 1 << (j + 3)): 1}, M))
                coeff.append(add({(1, 0): v[j]}, h))
            B.append(
                scale(add(times(coeff[0], coeff[0]), times(coeff[1], coeff[2])), -1)
            )
        # Direct coefficients of the plane Pfaffian with a marked LM term.
        direct = [one] + [{} for _ in B]
        for b, K in zip(B, Ks):
            direct = [
                add(times(add(one, b), u), scale(times(K, v), 4))
                for u, v in zip(direct, [{}] + direct[:-1])
            ]
        # Build H and a independently, using a finite inverse for the formal resolvent.
        H = one
        A = {}
        for i, b in enumerate(B):
            H = times(H, add(one, b))
            term = scale(Ks[i], 2)
            for _ in range(r + 2):
                A = add(A, term)
                term = times(term, scale(b, -1))
        # H a^m, keeping only markers with at most the displayed degree.
        cur = H
        total = 0
        six = 0
        for m in range(r + 2):
            rhs = scale(direct[m] if m <= r else {}, factorial(m))
            lhs = scale({k: x for k, x in cur.items() if k[0] <= 2 * (r + 1)}, 2**m)
            assert lhs == rhs
            total += len(lhs)
            six += sum((mask & 63) == 63 for j, mask in lhs)
            cur = times(cur, A)
            cur = {k: x for k, x in cur.items() if k[0] <= 2 * (r + 1)}
        assert six
        print("plane coefficient", r, "terms, with all six markers", total, six)


def coeff(j, c, m, s):
    return sum(
        2**i * comb(2 * j - c, i) * comb(m - j, j - s - i)
        for i in range(max(0, j - s - (m - j)), min(2 * j - c, j - s) + 1)
    )


@lru_cache(None)
def row(d, m, j):
    c = m - d + 1
    poly = [1]
    for k in [2] * (2 * j - c) + [1] * (m - j):
        poly = [v + k * u for u, v in zip([0] + poly, poly + [0])]
    assert len(poly) == j + d
    for i, x in enumerate(poly):
        assert x == coeff(j, c, m, j - i)
    return {j - i: x for i, x in enumerate(poly) if (j - i) % 2 == 0}


def bound(c):
    return max(0, 2 * ((c + 1) // 2) - 1)


@lru_cache(None)
def pencil(d, m):
    c = m - d + 1
    lo = max(0, (c + 1) // 2)
    last = bound(c)
    assert last <= m
    rows = [row(d, m, j) for j in range(lo, last + 1)]
    A = fmpz_mat([[v.get(s, 0) for s in range(0, last + 1, 2)] for v in rows])
    assert A.nrows() == A.ncols() and A.det()
    beta = fmpq_mat(A).inv()
    rem = {}
    for s in range(-((d - 1) // 2) * 2, last + 1, 2):
        x = sum((beta[0, i] * v.get(s, 0) for i, v in enumerate(rows)), fmpq(0))
        if s >= 0:
            assert x == int(s == 0)
        elif x:
            rem[s] = -x
    return rem


def all_rows():
    total = negative = short = 0
    for N in range(5, 82):
        r = N // 2
        if N == 6:
            continue
        R = bound(N - r - 3)
        solved = set()
        for p in range(r + 1, r + 11):
            d = 2 * p - N
            for m in range(p + 1):
                total += 1
                n = 2 * (p - m)
                rem = pencil(d, m)
                for s in rem:
                    assert s < 0 and not s % 2
                    if n + 3 * s < 0:
                        continue
                    j = p + s // 2
                    mm = m - s
                    assert r + 1 <= j < p and (j, mm) in solved
                    assert 2 * j - N == d + s and 2 * (j - mm) == n + 3 * s
                    negative += 1
                if m <= p - 3:
                    assert bound(m - d + 1) <= R
                    short += 1
                solved.add((p, m))
    print(
        "plane shifts: tested, shortened, retained negative columns",
        total,
        short,
        negative,
    )
    print(
        "systems",
        pencil.cache_info().currsize,
        "independent rows",
        row.cache_info().currsize,
    )
    for N, p, m in [(13, 9, 6), (14, 10, 7), (21, 14, 11), (30, 19, 16)]:
        d = 2 * p - N
        rem = pencil(d, m)
        rem = {s: str(x) for s, x in rem.items() if 2 * (p - m) + 3 * s >= 0}
        assert rem
        print(N, p, m, "R_c", bound(m - d + 1), "negative", rem)


def degree_three():
    # All products of three quadratic coefficients occur in three squares.
    # Independent exterior markers for squares distinguish their ordered factors.
    slots = [(i, j) for i in range(5) for j in range(i, 5) if i != j or i < 3]
    counts = []
    for degree in (1, 2, 3):
        picks = Counter()
        for tup in combinations(range(len(slots) + degree - 1), degree):
            multiset = tuple(t - i for i, t in enumerate(tup))
            parity = [sum(z >= 3 for z in slots[t]) % 2 for t in multiset]
            if any(a == b and odd for a, b, odd in zip(multiset, multiset[1:], parity)):
                continue
            coeff = prod(1 if i == j else 2 for i, j in (slots[t] for t in multiset))
            coeff *= prod(factorial(x) for x in Counter(multiset).values())
            # The chosen coefficient in each square fixes its unordered slot pair.
            key = tuple(tuple(sorted(slots[t])) for t in multiset)
            assert key not in picks and coeff
            picks[key] = coeff
        counts.append(len(picks))
    print("quadratic coefficient tests of degrees 1,2,3", counts)


if __name__ == "__main__":
    all_rows()
    degree_three()
    classical()
