"""Least total input derivative degree with a nonzero single-tree kernel."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial

from binary import Forest, vertex
from moments import trees


def children(word):
    if word[1] != "(":
        return word[1], word[2:-1]
    depth = 0
    for i, c in enumerate(word[1:], 1):
        depth += int(c == "(") - int(c == ")")
        if not depth:
            return word[1 : i + 1], word[i + 1 : -1]
    raise ValueError(word)


def counts(a, b):
    return a.count("A"), b.count("A"), a.count("B"), b.count("B")


@lru_cache(maxsize=20000)
def bounds(word):
    if len(word) == 1:
        return 0, 0
    u, v = children(word)
    a, b, c, d = counts(u, v)
    low, left = bounds(u)
    high, right = bounds(v)
    return max(int(a * d == b * c), low + high), left + right + int(a * b * c * d > 0)


@lru_cache(maxsize=8192)
def integrate(i, j):
    return tuple(
        ((r, s), comb(i, r) * comb(j, s) * factorial(i + j - r - s))
        for r in range(i + 1)
        for s in range(j + 1)
    )


@lru_cache(maxsize=65536)
def weight(a, b, c, d, ia, ib, ic, id_):
    return vertex((a, b, c, d), (ia, ib, ic, id_))


def merge(branch, k, f, h, g):
    row = Counter()
    for (i, j), x in f.items():
        for (p, q), y in g.items():
            z = x * y * weight(*branch, k[0] + i, h[0] + p, k[1] + j, h[1] + q)
            if not z:
                continue
            for u, s in integrate(i + p, j + q):
                row[u] += z * s
    return {ij: t for ij, t in row.items() if t}


def insert(pivots, row):
    while row:
        pivot = max(row)
        coeff = row[pivot]
        if pivot not in pivots:
            pivots[pivot] = {key: Q(val, coeff) for key, val in row.items()}
            return
        for key, v in pivots[pivot].items():
            row[key] = row.get(key, 0) - coeff * v
            if not row[key]:
                del row[key]


@lru_cache(maxsize=20000)
def spaces(word, degree):
    if len(word) == 1:
        result = {}
        for d in range(degree + 1):
            i = degree - d
            k = (i, 0) if word == "A" else (0, i)
            ex = (d, 0) if word == "A" else (0, d)
            result[k] = ({ex: Q(1)},)
        return result
    a, b = children(word)
    branch = counts(a, b)
    table = defaultdict(dict)
    for r in range(bounds(a)[0], degree - bounds(b)[0] + 1):
        for k, left in spaces(a, r).items():
            for h, right in spaces(b, degree - r).items():
                target = k[0] + h[0], k[1] + h[1]
                for f in left:
                    for g in right:
                        row = merge(branch, k, f, h, g)
                        if row:
                            insert(table[target], row)
    return {k: tuple(rows.values()) for k, rows in table.items()}


def first(word):
    low, high = bounds(word)
    for d in range(low, high + 1):
        if any((0, 0) in p for rows in spaces(word, d).values() for p in rows):
            return d
    raise ArithmeticError(word)


def direct(word, k):
    f = Forest([word])
    if k == 0:
        return bool(f.undifferentiated())
    orders = [(0, 0)] * len(f.leaves)

    def go(index, remain):
        if index == len(orders):
            return not remain and bool(f.kernel([(1, 0)], (0, 1), orders))
        for i in range(remain + 1):
            for j in range(remain - i + 1):
                orders[index] = i, j
                if go(index + 1, remain - i - j):
                    return True
        return False

    return go(0, k)


if __name__ == "__main__":
    for n in range(1, 11):
        totals = Counter()
        extra = []
        for word in trees(n):
            d = first(word)
            totals[d] += 1
            if n <= 7:
                assert all(not direct(word, j) for j in range(d))
                assert direct(word, d)
            if d > bounds(word)[0]:
                extra.append((word, d))
        print(
            n,
            len(trees(n)),
            dict(sorted(totals.items())),
            "above lower",
            len(extra),
            extra[:1],
        )
    fork = "((AB)(AB))"
    t = fork
    for m in range(1, 8):
        assert first(t) == m
        print("one more fork", m, t.count("("))
        t = "(" + t + fork + ")"
    t = fork
    for a, b in ((3, 2), (1, 1), (6, 5)):
        branch = "(" * (a + b - 2) + "(AB)" + "A)" * (a - 1) + "B)" * (b - 1)
        t = "(" + t + branch + ")"
    assert bounds(t) == (1, 4) and first(t) == 2
    assert not direct(t, 1) and direct(t, 2)
    print("strict example", t.count("("), bounds(t), first(t))
