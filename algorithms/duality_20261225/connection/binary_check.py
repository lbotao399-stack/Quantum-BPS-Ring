"""Independent circuit derivatives and old triangle / two-loop / fork charts."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import prod, factorial
from functools import lru_cache
from flint import fmpq, fmpq_mat, fmpq_mpoly_ctx

from binary import Forest
from moments import forests, eye, incidence, jacobian


def circuit(words, seed):
    # Lexicographic incidence, including internal edges before spokes.
    forest = Forest(words)
    n = forest.n
    edges = {}
    for _, typ, path in forest.leaves:
        for (v, side), (w, _) in zip(path, path[1:]):
            edges[v, side] = v, w
        v, side = path[-1]
        edges[v, side] = v, n + typ
    assert sorted(edges.values()) == [edges[k] for k in sorted(edges)]
    inc = incidence(sorted(edges.values()), range(n + 1))
    g = eye(2 * n)
    for i in range(2 * n):
        g[i, i] = fmpq(1 + (seed + 7 * i) % 29, 3 + (5 * seed + 11 * i) % 23)
    lap = inc * g * inc.transpose()
    lap[n, n] += 1
    inv = lap.inv()
    injection = fmpq_mat(n + 1, 2)
    root = 0
    roots = []
    for i, (a, b) in enumerate(forest.trees):
        roots.append(root)
        injection[root, 0], injection[root, 1] = 3 + i, 1 - i
        root += a + b - 1
    injection[n, 0], injection[n, 1] = -7, 9
    potentials = inv * injection
    drops = inc.transpose() * potentials
    currents = g * drops
    # The resistance and conductance charts differ in orientation by
    # (-1)^(2n)=1. Use the latter, retaining the minus of every chord.
    direct = (-1) ** n * jacobian(inc, g, inv, drops)
    internal = incidence(sorted(edges.values()), range(n))
    base = (internal * g * internal.transpose()).inv()
    test = fmpq_mat(n, 1)
    for root in roots:
        test[root, 0] = 1
    heights = base * test
    masses = g * internal.transpose() * heights
    # Solve for a, s and the Jacobian in (logit p, log H) by direct
    # differentiation. p is the left conditional fraction of the unit test.
    df = fmpq_mat(2 * n, 2 * n)
    factors = []
    zv = []
    prefix = {}
    parent = {}
    fractions = {}
    total = fmpq(1)
    for _, __, path in forest.leaves:
        for d, (v, side) in enumerate(path):
            prefix[v] = path[:d]
            parent[v] = None if not d else path[d - 1][0]
    for v in range(n):
        fractions[v] = masses[2 * v, 0] / (masses[2 * v, 0] + masses[2 * v + 1, 0])
    for v in range(n):
        h = heights[v, 0]
        vals = [[fmpq(0), fmpq(0)] for _ in range(2)]
        for _, typ, path in forest.leaves:
            last, side = path[-1]
            mass = masses[2 * last + side, 0]
            for ancestor, choice in path:
                if ancestor == v:
                    vals[typ][choice] += mass
        a, b = map(sum, vals)
        frac = a / (a + b)
        val = 1 / h
        z = (
            (a + b)
            * frac
            * (1 - frac)
            * (val - (0 if parent[v] is None else 1 / heights[parent[v], 0]))
        )
        assert z > 0
        zv.append(z)
        total += z
        factors.append(vals[0][0] / a - vals[1][0] / b)
        for side in range(2):
            row = 2 * v + side
            head = edges[v, side][1]
            # dc_e/c_e=du_e/u_e-d(H_v-H_head)/(H_v-H_head)
            cond = g[row, row]
            for u, choice in prefix[v] + ((v, side),):
                df[row, 2 * u] = cond * ((1 - choice) - fractions[u])
            child = heights[head, 0] if head < n else 0
            df[row, 2 * v + 1] = -cond * h / (h - child)
            if head < n:
                df[row, 2 * head + 1] = cond * child / (h - child)
    w = [potentials[n, j] for j in range(2)]
    u = [injection[n, j] for j in range(2)]
    for i, root in enumerate(roots):
        a = sum(
            masses[2 * path[-1][0] + path[-1][1], 0]
            for tree, kind, path in forest.leaves
            if tree == i and not kind
        )
        for j in range(2):
            u[j] += a * injection[root, j]
    assert u == [total * t for t in w]
    for tree, kind, path in forest.leaves:
        v, side = path[-1]
        mass = masses[2 * v + side, 0]
        q = fmpq(0)
        for p, _ in path:
            den = sum(
                masses[2 * other[-1][0] + other[-1][1], 0]
                for _, k, other in forest.leaves
                if k == kind and any(i == p for i, _ in other)
            )
            q += zv[p] * mass / den
        for j in range(2):
            calc = mass * injection[roots[tree], j] + (2 * kind - 1) * q * w[j]
            assert currents[2 * v + side, j] == calc
    # In the log chart log H is decreasing in inverse height, contributing
    # one negative sign per vertex. The height/fraction determinant is triangular.
    expected = prod(factors) / total**2
    for v in range(n):
        m1, m2 = masses[2 * v, 0], masses[2 * v + 1, 0]
        # leaf simplex du and dz_v in logit(p_v), log(H_v)
        alpha = sum(
            masses[2 * p[-1][0] + p[-1][1], 0]
            for _, t, p in forest.leaves
            if not t and any(v == h for h, _ in p)
        ) / (m1 + m2)
        expected *= -m1 * m2 * alpha * (1 - alpha) / heights[v, 0]
    for rt, (a, b) in zip(roots, forest.trees):
        expected *= (injection[rt, 0] * w[1] - injection[rt, 1] * w[0]) ** (a + b - 1)
    assert direct * df.det() == expected, (words, direct * df.det(), expected)
    return bool(direct)


@lru_cache(maxsize=16384)
def integrate_power(exps, blocks):
    out = Q(1)
    for block in blocks:
        a = [exps[i] for i in block]
        out *= Q(prod(factorial(i) for i in a), factorial(sum(a) + len(a)))
    return out


def old(words, roots, source, weight, blocks, spokes, depth):
    forest = Forest(words)
    count = nonzero = 0
    for degree in range(depth + 1):
        for labels in combinations_with_replacement(range(2 * len(spokes)), degree):
            poly = weight
            orders = [[0, 0] for _ in spokes]
            for pos in labels:
                i, j = divmod(pos, 2)
                poly *= spokes[i][j]
                orders[i][j] += 1
            expected = sum(
                Q(int(x.p), int(x.q)) * integrate_power(tuple(map(int, e)), blocks)
                for e, x in poly.to_dict().items()
            )
            got = forest.kernel(roots, source, orders)
            assert got == expected, (words, orders, got, expected)
            factor = prod(factorial(k) for pair in orders for k in pair)
            assert (
                forest.kernel(roots, source, orders, displacement=True, divided=True)
                * factor
                == (-1) ** degree * got
            )
            count += 1
            nonzero += bool(got)
    print("charts", words, "moments", count, "nonzero", nonzero)


def charts():
    ctx = fmpq_mpoly_ctx.get(tuple("abcdef"))
    a, b, c, d, e, f = ctx.gens()
    base = [(1, 0)]
    point = (0, 1)
    old(["(AB)"], base, point, a * 0 + 1, ((0, 1),), [(a, -b), (1 - a, b)], 7)
    # Depth-first leaf order at topology A is 23,24,13. Strip all
    # exterior and vertex factors before comparing scalar chord orientations.
    old(
        ["((AB)A)"],
        base,
        point,
        -b * (1 - a) * (1 - c - d),
        ((0,), (1,), (2, 3)),
        [
            (-b * (a * (1 - c) - d), -b * (1 - c - d)),
            (1 - a * c - d, 1 - c - d),
            (a * b + (1 - b) * (a * c + d), -(1 - b) * (1 - c - d)),
        ],
        4,
    )
    old(
        ["((AB)B)"],
        base,
        point,
        a * b * d,
        ((0,), (1,), (2, 3)),
        [
            (a * c, -d),
            (a * b * (1 - c), b * d),
            (1 - a * b - a * (1 - b) * c, (1 - b) * d),
        ],
        4,
    )
    # Two disjoint triangles, independent injections.
    roots = [(1, 0), (0, 1)]
    source = (2, 3)
    us = (a + 2, c + 3)
    spokes = []
    for i, z in enumerate((b, d)):
        spokes.extend(
            tuple((h * roots[i][j] + sign * z * us[j]) for j in (0, 1))
            for h, sign in (((a, c)[i], -1), (1 - (a, c)[i], 1))
        )
    old(
        ["(AB)", "(AB)"],
        roots,
        source,
        -(1 - b - d) * us[0] * us[1],
        ((0,), (2,), (1, 3)),
        spokes,
        3,
    )
    # Published paired star-triangle chart for the fork.
    vals = [(e, -f), (1 - e, f)]
    mark = e, 1 - f
    spokes = [
        tuple(scale * vals[i][j] + (2 * i - 1) * z * mark[j] for j in (0, 1))
        for x, y, z in ((a, b, c), (1 - a, 1 - b, d))
        for i, scale in enumerate((x, y))
    ]
    old(
        ["((AB)(AB))"],
        base,
        point,
        (a - b) * (1 - c - d) * e * (1 - e - f),
        ((0,), (1,), (2, 3), (4, 5)),
        spokes,
        3,
    )


if __name__ == "__main__":
    for n in range(1, 8):
        rows = forests(n)
        nonzero = sum(circuit(w, 1) for w in rows)
        print("oriented circuits", n, len(rows), "nonzero", nonzero)
    charts()
