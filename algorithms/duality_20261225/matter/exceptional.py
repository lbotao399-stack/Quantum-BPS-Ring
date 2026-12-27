"""Affine E6 through weight two from current commutators over the rationals."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement, product
from flint import fmpz_mat


# The central node is 2, with arms of lengths 2,2,1.
EDGES = ((0, 1), (1, 2), (2, 3), (3, 4), (2, 5))
SIMPLE = [tuple(int(j == i) for j in range(6)) for i in range(6)]
ZERO = (0,) * 6


def add(u, v):
    return tuple(a + b for a, b in zip(u, v))


def scale(k, u):
    return tuple(k * a for a in u)


@cache
def dot(u, v):
    return 2 * sum(a * b for a, b in zip(u, v)) - sum(
        u[i] * v[j] + u[j] * v[i] for i, j in EDGES
    )


def make_roots():
    todo = SIMPLE.copy()
    result = set(todo)
    while todo:
        x = todo.pop()
        for r in SIMPLE:
            y = add(x, scale(-dot(x, r), r))
            if y not in result:
                result.add(y)
                todo.append(y)
    return sorted(result)


ROOTS = make_roots()
assert len(ROOTS) == 72
ID = {x: i + 6 for i, x in enumerate(ROOTS)}
WEIGHTS = [ZERO] * 6 + ROOTS
GEN = range(78)
HIGHEST = max(ROOTS, key=sum)


def cocycle(x, y):
    return (-1) ** (
        (sum(a * b for a, b in zip(x, y)) - sum(x[j] * y[i] for i, j in EDGES)) % 2
    )


@cache
def bracket(i, j):
    if i < 6:
        if j < 6:
            return ()
        val = dot(SIMPLE[i], WEIGHTS[j])
        return ((j, val),) if val else ()
    if j < 6:
        return tuple((a, -b) for a, b in bracket(j, i))
    x, y = WEIGHTS[i], WEIGHTS[j]
    z = add(x, y)
    if z == ZERO:
        return tuple((k, -v) for k, v in enumerate(x) if v)
    if z not in ID:
        return ()
    return ((ID[z], cocycle(x, y)),)


@cache
def form(i, j):
    if i < 6 and j < 6:
        return dot(SIMPLE[i], SIMPLE[j])
    return -int(i >= 6 and j >= 6 and add(WEIGHTS[i], WEIGHTS[j]) == ZERO)


def verify():
    for i, j, k in product(GEN, repeat=3):
        assert sum(b * form(a, k) for a, b in bracket(i, j)) == sum(
            b * form(i, a) for a, b in bracket(j, k)
        )
        if i < j < k:
            residual = Counter()
            for x, y, z in ((i, j, k), (j, k, i), (k, i, j)):
                for a, b in bracket(x, y):
                    for c, d in bracket(a, z):
                        residual[c] += b * d
            assert not any(residual.values())
    assert all(
        dict(bracket(i, j)) == {a: -b for a, b in bracket(j, i)}
        for i, j in product(GEN, repeat=2)
    )
    assert sum(dot(root, HIGHEST) == 0 for root in ROOTS) == 30


def tensor_columns(k):
    # Coefficients of J_1(z) in the weight-one basis and J_2(z) on the vacuum.
    blocks = defaultdict(list)
    for i in GEN:
        row = Counter()
        for z in GEN:
            for a, b in bracket(z, i):
                row[z, a] += b
            row[z, -1] += 2 * k * form(z, i)
        blocks[WEIGHTS[i]].append(row)
    for i, j in combinations_with_replacement(GEN, 2):
        row = Counter()
        for z in GEN:
            for a, b in bracket(z, i):
                for c, d in bracket(a, j):
                    row[z, c] += b * d
                row[z, -1] += k * b * form(a, j)
            if form(z, i):
                row[z, j] += k * form(z, i)
            if form(z, j):
                row[z, i] += k * form(z, j)
        blocks[add(WEIGHTS[i], WEIGHTS[j])].append(row)
    return blocks


def exceptional_report():
    verify()
    adj = Counter(dot(x, HIGHEST) for x in WEIGHTS)
    print("E6 currents", sorted(adj.items()))
    answers = []
    for level in (-3, -2):
        v = Counter()
        ker = Counter()
        blocks = tensor_columns(level)
        for weight, rows in blocks.items():
            keys = sorted({key for row in rows for key, val in row.items() if val})
            rank = (
                fmpz_mat([[row[key] for key in keys] for row in rows]).rank()
                if keys
                else 0
            )
            h = dot(weight, HIGHEST)
            v[h] += rank
            ker[h] += len(rows) - rank
        print(
            "E6 level",
            level,
            "blocks",
            len(blocks),
            "grade 2",
            v.total(),
            "radical",
            ker.total(),
            "singlets",
            v[0] - v[2],
            "null singlets",
            ker[0] - ker[2],
        )
        print("weights", sorted(v.items()))
        if level == -3:
            assert (ker.total(), v.total(), v[0] - v[2]) == (650, 2509, 631)
            answers.append(v)
        else:
            assert ker.total() == 0
    return adj, answers[0]


if __name__ == "__main__":
    exceptional_report()
