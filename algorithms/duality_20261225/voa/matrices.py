"""The doubled pentagon from explicit adjoint bases. No ribbon projectors."""

from itertools import combinations_with_replacement as pairs
from math import factorial
from fractions import Fraction
from flint import fmpz_mat


def trace(z):
    return sum(int(z[i, i]) for i in range(z.nrows()))


def basis(n, symplectic):
    # Each basis is orthogonal for the Frobenius pairing, real, and
    # stable as a space under ordinary transpose.
    def unit(i, j):
        z = fmpz_mat(n, n)
        z[i, j] = 1
        return z

    if not symplectic:
        return [unit(i, j) - unit(j, i) for i in range(n) for j in range(i)]
    r = n // 2
    assert n == 2 * r
    out = [unit(i, j) - unit(r + j, r + i) for i in range(r) for j in range(r)]
    for i, j in pairs(range(r), 2):
        z = unit(i, j + r)
        if j != i:
            z += unit(j, i + r)
        out.extend((z, z.transpose()))
    return out


def doubled(rank, symplectic):
    n = 2 * rank if symplectic else 2 * rank + 1
    g = basis(n, symplectic)
    dim = len(g)
    assert dim == rank * (2 * rank + 1)
    norms = [int(trace(z * z.transpose())) for z in g]
    assert set(norms) <= {1, 2}
    assert all(
        trace(g[i] * g[j].transpose()) == 0 for i in range(dim) for j in range(i)
    )
    # The trace form dual to each basis vector is its transpose / norm.
    xx = [z.transpose() for z in g]
    u = list(pairs(range(dim), 2))
    adj = [x * y for x in g for y in g]
    mix = [x * y for x in g for y in xx]
    plain = fmpz_mat([x.entries() for x in adj])
    g1 = plain * plain.transpose()
    g2 = (
        fmpz_mat([x.entries() for x in mix])
        * fmpz_mat([x.transpose().entries() for x in mix]).transpose()
    )

    def matrixentry(i, j, k, ell):
        # Three unoriented cyclic orders.
        t = (
            g1[i * dim + j, ell * dim + k]
            + g1[i * dim + j, k * dim + ell]
            + g2[i * dim + k, j * dim + ell]
        )
        return (2 - (k == ell)) * int(t) * (4 // (norms[k] * norms[ell]))

    a = fmpz_mat([[matrixentry(i, j, k, ell) for k, ell in u] for i, j in u])

    def cycle(points):
        return Fraction(trace(a**points) * (factorial(4) // 2) ** points, 12**points)

    t = tuple(cycle(i) for i in range(3, 6))
    print(
        "Sp" if symplectic else "SO",
        n,
        "adjoint",
        dim,
        "symmetric square",
        len(u),
        "cycles 3 4 5",
        *t,
    )
    return t


if __name__ == "__main__":
    for r in (3, 4):
        b, c = doubled(r, False), doubled(r, True)
        assert b[:2] == c[:2]
        assert b[-1] - c[-1] == -128 * r * (r - 1) * (r + 1) * (2 * r - 1) * (
            2 * r + 1
        ) * (2 * r + 3)
        if r == 3:
            assert b == (63336, 1028496, 18569376)
            assert c == (63336, 1028496, 19537056)
