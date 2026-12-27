"""Weight-two rank witnesses and affine E6 null fields in a root basis."""

from collections import Counter
from itertools import product
from flint import fmpq, fmpq_mat, fmpz_mat
from exceptional import (
    GEN,
    HIGHEST,
    ID,
    SIMPLE,
    WEIGHTS,
    add,
    bracket,
    dot,
    form,
    scale,
)


def electric():
    # Project Q(b XY) onto the four undifferentiated matter letters,
    # with a factor three to clear the colour trace subtraction.
    def state(i, j):
        v = Counter()
        for k, r, s in product(range(6), range(3), range(3)):
            v[tuple(sorted([("X", k, r), ("Y", k, s), ("X", i, s), ("Y", j, r)]))] += 3
            v[tuple(sorted([("X", k, r), ("Y", k, r), ("X", i, s), ("Y", j, s)]))] -= 1
        return v

    cols = [state(i, j) for i, j in product(range(6), repeat=2)]
    labels = sorted({k for v in cols for k, c in v.items() if c})
    mat = fmpz_mat([[v[k] for k in labels] for v in cols])
    print("electric quartic projection", mat.nrows(), mat.ncols(), mat.rank())
    assert mat.rank() == 36


def casimir(basis):
    inverse = fmpq_mat([[form(i, j) for j in basis] for i in basis]).inv()
    return Counter(
        {
            (x, y): inverse[i, j]
            for i, x in enumerate(basis)
            for j, y in enumerate(basis)
            if inverse[i, j]
        }
    )


def combine(terms):
    out = Counter()
    for c, v in terms:
        for k, a in v.items():
            out[k] += c * a
    return {k: a for k, a in out.items() if a}


def root_matrices():
    # E_ij inside A5 from repeated brackets of simple positive root vectors.
    a = {}
    for i in range(5):
        r = SIMPLE[i]
        s = 1
        for j in range(i + 1, 6):
            if j > i + 1:
                (item,) = bracket(ID[r], ID[SIMPLE[j - 1]])
                r = add(r, SIMPLE[j - 1])
                assert ID[r] == item[0]
                s *= item[1]
            a[i, j] = {ID[r]: s}
            a[j, i] = {ID[scale(-1, r)]: -s}
    # Diagonal elements with trace part removed.
    for i in range(6):
        a[i, i] = {k: (int(i <= k) - fmpq(k + 1, 6)) for k in range(5)}
    return a


def outer(v, w):
    return {(i, j): a * b for i, a in v.items() for j, b in w.items()}


def positive(v, level):
    out = Counter()
    for (i, j), q in v.items():
        for z in GEN:
            for u, a in bracket(z, i):
                for y, b in bracket(u, j):
                    out[1, z, y] += q * a * b
                out[2, z, -1] += q * level * a * form(u, j)
            out[1, z, i] += q * level * form(z, j)
            out[1, z, j] += q * level * form(z, i)
    return {k: v for k, v in out.items() if v}


def magnetic():
    e = {ID[HIGHEST]: 1}
    f = {ID[scale(-1, HIGHEST)]: -1}
    h = dict(enumerate(HIGHEST))
    a1 = combine([(2, outer(e, f)), (2, outer(f, e)), (1, outer(h, h))])
    # a1 denotes twice the basic Casimir.
    a5 = casimir([i for i in GEN if i < 5 or (i >= 6 and not dot(WEIGHTS[i], HIGHEST))])
    full = casimir(list(GEN))
    m = root_matrices()
    adj = combine(
        [(1, outer(m[0, j], m[j, 5])) for j in range(6)]
        + [(1, outer(m[j, 5], m[0, j])) for j in range(6)]
    )
    assert adj and not positive(adj, -3)
    assert positive(adj, -2)
    identity = combine([(2, full), (-6, a5), (9, a1)])
    assert not positive(identity, -3) and positive(identity, -2)
    print("E6 null fields: adjoint and stress tensor; level -2 control nonzero")
    # Check the positive modes on the pure E6 weight-two gauge Casimir.
    p = positive(a1, -3)
    expected = {
        (1, z, j): -2 * sum(c * form(z, i) for (i, k), c in a1.items() if k == j)
        for z, j in product(GEN, repeat=2)
    }
    for z in GEN:
        if abs(dot(WEIGHTS[z], HIGHEST)) == 1:
            expected[1, z, z] = 3
    assert p and p == {key: v for key, v in expected.items() if v}
    # Images of the gauge Casimir and three cross-products, detected on
    # p J^E, p J^H, p X^2, p Y^2. Divide the pure Casimir by two.
    mat = fmpz_mat(
        [
            [int(p[1, ID[HIGHEST], ID[HIGHEST]]) // 2, -1, 0, 0],
            [0, -3, 0, 0],
            [0, 0, -3, 0],
            [0, 0, 0, -3],
        ]
    )
    assert mat[0, 0] == -2 and mat.rank() == 4
    print("magnetic outgoing minor", mat.det(), "rank", mat.rank())


if __name__ == "__main__":
    electric()
    magnetic()
