"""Exterior rank before coefficient extraction, using ordinary integer matrices."""

from collections import Counter
from itertools import combinations
from math import comb

from flint import fmpz_mat

if not __debug__:
    raise RuntimeError("enable assertions")


def ranks(points, edges):
    """One new cubic per edge, with each original spoke displaced separately."""
    m, n = len(points), len(edges)
    full = fmpz_mat(6 * n, 3 * (m + n) + 2 * n)
    reduced = fmpz_mat(n, 2 * m)
    for j, ends in enumerate(edges):
        a, b = ends
        x, y = (points[a][i] - points[b][i] for i in range(2))
        for s, u in enumerate(ends):
            for k, d in enumerate((*points[u], 1)):
                row = 6 * j + 3 * s + k
                full[row, 3 * u + k] = 1
                full[row, 3 * (m + j) + k] = -1
                full[row, 3 * (m + n) + 2 * j + s] = d
            for k, diff in enumerate((x, y)):
                reduced[j, 2 * u + k] = (-1) ** s * diff
    r, h = full.rank(), reduced.rank()
    assert r == 5 * n + h
    return h


def sparse(edges, cuts):
    for pairs, bound in cuts:
        if (edges & pairs).bit_count() > bound:
            return False
    return True


def check(points):
    m = len(points)
    slots = list(combinations(range(m), 2))
    cuts = []
    for size in range(2, m + 1):
        for vertices in combinations(range(m), size):
            mask = sum(
                1 << i
                for i, (v, w) in enumerate(slots)
                if v in vertices and w in vertices
            )
            cuts.append((mask, 2 * size - 3))
    total = Counter()
    target = 2 * m - 3
    for chosen in combinations(range(len(slots)), target):
        edges = [slots[i] for i in chosen]
        mask = sum(1 << i for i in chosen)
        r = ranks(points, edges)
        assert (r == target) == sparse(mask, cuts), (points, edges, r)
        total[r] += 1
    assert sum(total.values()) == comb(len(slots), target)
    print(
        "all",
        m,
        sum(total.values()),
        "independent",
        total[target],
        "rank counts",
        sorted(total.items()),
    )
    return total[target]


def special():
    count = 0
    for m in range(3, 26):
        book = [(0, 1)] + [(i, j) for j in range(2, m) for i in range(2)]
        p = [(1, 0), (0, 1)] + [(0, 0)] * (m - 2)
        assert ranks(p, book) == len(book)
        # Projectively the same three polarizations as the coordinate axes.
        # A generic collinear configuration makes only the incidence rank.
        line = [(i, 0) for i in range(m)]
        assert ranks(line, book) == m - 1
        assert ranks(line, book + [(0, 1)]) == m - 1
        assert ranks(p, book + [(0, 1)]) == len(book)
        count += 4
    print("special", count)


if __name__ == "__main__":
    sample = [(0, 0), (1, 0), (0, 1), (3, 7), (19, -3), (-13, -29)]
    hits = [check(sample[:m]) for m in range(2, len(sample) + 1)]
    assert hits == [1, 1, 6, 100, 3355]
    special()
