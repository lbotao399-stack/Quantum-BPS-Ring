"""Chern numbers of projective adjoint varieties from the ordinary tangent class."""

from math import comb, prod
from fractions import Fraction as Q
from marginal import system, dot, marginal, weak

if not __debug__:
    raise RuntimeError("enable assertions")


def adjoint(g, r, specialization):
    h, orbit = system(g, r)
    roots = [
        tuple(s * a for a in y) for vs in orbit.values() for y in vs for s in [1, -1]
    ]
    values = {v: dot(v, specialization) for v in roots}
    ordinary = None
    for v in roots:
        u = [dot(row, v) for row in h]
        if dot(v, u) != max(orbit):
            continue
        # The adjoint variety uses the line of weight v.
        weights = [-values[v]] + [
            -values[w] for w in roots if dot(w, u) * 2 == max(orbit)
        ]
        d = len(weights)
        if ordinary is None:
            ordinary = [Q(0)] * (d + 1)
        assert d % 2 and len(ordinary) == d + 1
        c = [1]
        for w in weights:
            c = [x + w * y for x, y in zip(c + [0], [0] + c, strict=True)]
        for i, x in enumerate(c):
            ordinary[i] += Q(x * (-values[v]) ** (d - i), prod(weights))
    # c_i(TY) H^(d-i), H the adjoint hyperplane class.
    assert ordinary and all(x.denominator == 1 for x in ordinary)
    d = len(ordinary) - 1
    assert ordinary[-1] == 2 * len(orbit[max(orbit)])
    assert ordinary[1] == ordinary[0] * (d + 1) // 2
    shifted = [
        sum(
            (-1) ** (i - j) * comb(d + 1 - j, i - j) * x / 2 ** (d - j)
            for j, x in enumerate(ordinary[: i + 1])
        )
        for i in range(d + 1)
    ]
    assert not any(shifted[1::2])
    return ordinary, shifted[-2::-2]


def run(g, r):
    ordinary, v = adjoint(g, r, tuple(range(2, r + 2)))
    assert (ordinary, v) == adjoint(g, r, tuple(j * j + 1 for j in range(1, r + 1)))
    d = marginal(g, r, (1,) * r)
    w = d[max(d)]
    assert len(v) == len(w)
    assert w == tuple(sum(v[i:]) for i in range(len(v)))
    assert weak(w, 1)[0] == -3 * v[0] / 8
    if g == "C":
        assert v == [Q(0)] * (r - 1) + [1]
    print(
        g + str(r),
        "dimension",
        len(ordinary) - 1,
        "degree",
        ordinary[0],
        "Euler",
        ordinary[-1],
        "stress",
        -3 * v[0] / 8,
    )
    if (g, r) in (("B", 4), ("C", 4), ("G", 2), ("F", 4), ("E", 6), ("E", 7), ("E", 8)):
        print("ordinary", *ordinary)
        print("curvature", *v)


if __name__ == "__main__":
    for g, lo, hi in (
        ("A", 2, 9),
        ("B", 3, 10),
        ("C", 2, 10),
        ("D", 4, 10),
        ("E", 6, 8),
        ("F", 4, 4),
        ("G", 2, 2),
    ):
        for r in range(lo, hi + 1):
            run(g, r)
