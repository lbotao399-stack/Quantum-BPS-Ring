"""Checks on the four-to-three polarization and the odd first reduction."""

from collections import Counter
from itertools import combinations_with_replacement, product

from flint import fmpq as Q, fmpq_mat as Mat
from cascade import strip
from labels import states, PLANE, level, name
from data34 import diagram, horizontal, target
from associativity import column


def lowest():
    G = states()
    t, u = diagram("FECB"), diagram("EDBBB")
    assert target(t) == u
    print("four-plane state input", "classical", "incoming", "outgoing", "diagonal")
    for group, tab in G.items():
        for a in (diagram("FCCB"), t, u):
            n = sum(a) - 2
            s = tab[a, n]
            print(group, name(a), n, s.classical, s.incoming, s.outgoing, PLANE[a, n])
        s = tab[u, 13]
        assert s.incoming == s.outgoing == s.stable == 0
        assert s.classical == (1 if group == "SO9" else 2)
        parents = {
            name(v): (level(v), s.classical)
            for (v, n), s in tab.items()
            if n == 11 and sum(v) == 13 and horizontal(v, u)
        }
        assert sorted(parents) == ["DCBBB", "DDBBA", "EBBBB", "ECBBA", "EDBB"]
        assert all(
            h == int(group == "Sp4" and a == "EBBBB") for a, (_, h) in parents.items()
        )
        print(group, "all odd parents", sorted(parents.items()))


def dual():
    # The linear combination of monomials x^3 y^2 used at the chosen vacuum.
    src = {
        ((1, 1, 2), (2, 3)): 1,
        ((1, 1, 3), (2, 2)): -1,
        ((1, 2, 2), (1, 3)): -1,
        ((1, 2, 3), (1, 2)): 1,
    }
    x = Counter()
    for (p, q), k in src.items():
        x.update(column({p: k}, {q: 1}))
    assert not any(x.values()) and all(q != (1, 1) for p, q in src)
    retained = {(p[2], q): k for (p, q), k in src.items() if p[:2] == (1, 1)}
    assert retained == {(2, (2, 3)): 1, (3, (2, 2)): -1}
    T = diagram("FECB")
    J = diagram("EDCB")
    X = {k: v for k, v in strip(diagram("EDC"), T).items()}
    # Nonzero overlap with adding the spectator pair before the two dots.
    assert any(v and set(k[-2:]) == {3} for k, v in X.items())
    assert any(v and set(k[:2]) == {3} for k, v in X.items())
    print("no free quadratic", sorted(retained.items()))
    a = diagram("DCC")
    b = diagram("DCCB")
    for t in (J, diagram("FCCB")):
        paths = strip(a, t)
        through = {
            i + j: v * w for i, v in strip(a, b).items() for j, w in strip(b, t).items()
        }
        assert through.keys() <= paths.keys() and sum(through.values()) == 1
        print("free quadratic through DCCB", name(t), len(paths), len(through))


def assoc():
    # Symmetrize the three slots, multiply the remaining pair in both orders.
    x = list(range(3))
    y = list(combinations_with_replacement(x, 2))
    weights = list(product(x, combinations_with_replacement(x, 4)))
    cols = list(product(x, y, y))
    A = Mat(len(weights), len(cols))
    for j, (p, q, r) in enumerate(cols):
        for a, b, sign in [(q, r, 1), (r, q, -1)]:
            for (i, s), v in column({(p,) + a: 1}, {b: 1}).items():
                A[weights.index((i, s)), j] += sign * Q(v, 3)
    z = A[weights.index((1, (0, 0, 0, 1))), cols.index((0, (0, 0), (1, 1)))]
    assert z == Q(-2, 3)
    assert A.rank() == 24
    print("rank-three alternating difference", A.nrows(), A.ncols(), A.rank(), z)


if __name__ == "__main__":
    lowest()
    dual()
    assoc()
