"""Opposite-root checks in defining matrices. All coefficients are integers or rationals."""

from itertools import permutations, product
from math import lcm, prod
from fractions import Fraction
from flint import fmpz_mat


def roots(family, r):
    # weight order starts with positive indices and continues with their negatives.
    n = 2 * r + (family == "B") if family != "A" else r + 1
    if family == "A":
        w = [tuple(int(k == i) - int(i == r) for k in range(r)) for i in range(n)]
    else:
        w = [tuple(int(k == i) - int(k + r == i) for k in range(r)) for i in range(n)]
    flip = [i if family == "A" or i >= 2 * r else (i + r) % (2 * r) for i in range(n)]
    signs = [1 if i < r or family != "C" else -1 for i in range(n)]
    basis = {}
    for i, j in permutations(range(n), 2):
        root = tuple(a - b for a, b in zip(w[i], w[j]))
        if root in basis:
            continue
        mat = {i: (j, 1)}
        if family != "A":
            s, t = flip[j], flip[i]
            if s == i:
                if signs[i] == signs[j]:
                    continue
            else:
                mat[s] = (t, -signs[i] * signs[j])
        basis[root] = mat
        basis[tuple(-a for a in root)] = {j: (i, x) for i, (j, x) in mat.items()}
    assert (
        len(basis)
        == {"A": r * (r + 1), "B": 2 * r * r, "C": 2 * r * r, "D": 2 * r * (r - 1)}[
            family
        ]
    )
    return w, basis, flip, signs


def dot(v, t):
    return sum(a * b for a, b in zip(v, t))


def neg(v):
    return tuple(-a for a in v)


def det(A):
    if len(A) == 1:
        return A[0][0]
    if len(A) == 2:
        (a, b), (c, d) = A
        return a * d - b * c
    (a, b, c), (d, e, f), (g, h, i) = A
    return a * (e * i - f * h) + b * (f * g - d * i) + c * (d * h - e * g)


def word_trace(word, ys, zs, x, plus=None, minus=None):
    # ys,zs are actual matrix entries, with the full signed transpose piece.
    pos_y, pos_z = iter(ys), iter(zs)
    matrices = []
    for letter in word:
        if letter == "X":
            matrices.append(None)
        elif letter == "Y":
            matrices.append(next(pos_y))
        elif letter == "Z":
            matrices.append(next(pos_z))
        elif letter == "+":
            matrices.append(plus)
        else:
            assert letter == "-"
            matrices.append(minus)
    j = next(i for i, m in enumerate(matrices) if m is not None)
    matrices = matrices[j:] + matrices[:j]
    ans = 0
    for start, (i, k) in matrices[0].items():
        for m in matrices[1:]:
            if m is None:
                k *= x[i]
            elif i in m:
                i, b = m[i]
                k *= b
            else:
                break
        else:
            if i == start:
                ans += k
    return ans


def wick(family, rank, words):
    w, mat, _, _ = roots(family, rank)
    x0 = tuple(2**i + 3 * i for i in range(rank))
    x = tuple(dot(v, x0) for v in w)
    scale = 4 if family in "BD" else 2
    denom = {a: abs(dot(a, x0)) * len(mat[a]) for a in mat}
    common = lcm(*denom.values())
    # b times the inverse root metric. Divide by the root value for each Wick edge.
    U = {a: common // (dot(a, x0) * len(mat[a])) for a in mat}
    total = nonzero = double = 0
    examples = {}
    for n in sorted({s.count("Y") + 1 for s in words}):
        inputs = [s for s in words if s.count("Y") + 1 == n]
        assert all(s.count("Z") + 1 == n for s in inputs)
        cuts = [
            [s[:j] + "-" + s[j + 1 :] for j, c in enumerate(s) if c == "X"]
            for s in inputs
        ]
        ldir = [[k**j for k in range(1, rank + 1)] for j in range(n)]
        mdir = [
            [(k + 1) ** (j + 1) + int(k == j + 1) for k in range(1, rank + 1)]
            for j in range(n)
        ]
        lv = {a: tuple(dot(a, v) for v in ldir) for a in mat}
        mv = {a: tuple(dot(a, v) for v in mdir) for a in mat}
        values = [[0, 0, 0] for _ in inputs]
        for rr in product(mat, repeat=n):
            weight = det([lv[a] for a in rr]) * det([mv[a] for a in rr])
            if not weight:
                continue
            weight *= prod(U[a] for a in rr)
            ys = [mat[a] for a in rr]
            zs = [mat[neg(a)] for a in rr]
            # No equivariance or three-root identity used in this expansion.
            for idx in permutations(range(n)):
                rhs = [zs[i] for i in idx]
                for s, ans in zip(inputs, values):
                    v = word_trace("YZ" + s, ys, rhs, x) - word_trace(
                        "ZY" + s, ys, rhs, x
                    )
                    ans[0 if idx[0] == 0 else 1] += weight * v
            for rhs in permutations(zs[1:]):
                for terms, ans in zip(cuts, values):
                    ans[2] += (
                        weight
                        * dot(rr[0], x0)
                        * sum(
                            word_trace("+" + s, ys[1:], rhs, x, ys[0], zs[0])
                            for s in terms
                        )
                    )
        factor = Fraction((-1) ** (n * (n - 1) // 2) * scale**n, common**n)
        for s, (single, two, pair) in zip(inputs, values):
            assert single + two == pair, (family, s, single, two, pair)
            total += 1
            nonzero += bool(pair)
            double += bool(two)
            if pair and (n not in examples or two and not examples[n][-1]):
                examples[n] = (
                    s,
                    (-1) ** n * factor * (single + two),
                    (-1) ** (n - 1) * factor * pair,
                    (-1) ** n * factor * two,
                )
    assert double and nonzero
    print(
        family,
        rank,
        "identities, nonzero pair, required double",
        total,
        nonzero,
        double,
    )
    for s, bare, hit, two in examples.values():
        print(" ", s, "split, pair, doubly contracted split", bare, hit, two)
    assert len(examples) >= 2


def diag(t):
    return fmpz_mat([[a * int(i == j) for j in range(len(t))] for i, a in enumerate(t)])


def matrix_test(family, r):
    w, mat, flip, signs = roots(family, r)
    n = len(w)
    basis = [
        fmpz_mat(
            [
                [
                    int(mat[a].get(i) == (j, 1)) - int(mat[a].get(i) == (j, -1))
                    for j in range(n)
                ]
                for i in range(n)
            ]
        )
        for a in mat
    ]
    basis += [diag([v[k] for v in w]) for k in range(r)]
    if family == "A":
        form = None
    else:
        form = fmpz_mat(
            [[int(j == flip[i]) * signs[i] for j in range(n)] for i in range(n)]
        )
    x, y, z = [
        diag([dot(v, [i**p + 1 for i in range(1, r + 1)]) for v in w])
        for p in (1, 2, 3)
    ]
    for m in basis:
        if form is not None:
            assert m.transpose() * form + form * m == 0 * form

    def br(u, v):
        return u * v - v * u

    def trace(a):
        return sum(a[i, i] for i in range(n))

    def pair(u, v):
        # Coefficient with a fixed L before a fixed M, after moving the odd markers.
        return -trace(br(u, y) * br(v, z) + br(u, z) * br(v, y))

    checks = 0
    for a, root in enumerate(mat):
        assert br(x, basis[a]) == dot(root, [i + 1 for i in range(1, r + 1)]) * basis[a]
        for b, other in enumerate(mat):
            assert pair(basis[a], basis[b]) == (
                2
                * dot(root, [i**2 + 1 for i in range(1, r + 1)])
                * dot(root, [i**3 + 1 for i in range(1, r + 1)])
                * len(mat[root])
                if other == neg(root)
                else 0
            )
            checks += 1
    if form is not None:
        for degree in (3, 5, 7, 9):

            def deriv(t):
                return sum(
                    (x**i * t * x ** (degree - 1 - i) for i in range(degree)), 0 * t
                )

            for u in basis:
                pu = deriv(u)
                assert pu.transpose() * form + form * pu == 0 * form
                assert br(u, x**degree) == deriv(br(u, x))
                for v in basis:
                    pv = deriv(v)
                    assert trace(pu * v) == trace(u * pv)
                    assert pair(pu, v) == pair(u, pv)
                    checks += 1
    print(family, r, "matrix tensor and odd-power tests", checks)


if __name__ == "__main__":
    for f, r in [("A", 3), ("B", 3), ("C", 3), ("D", 4)]:
        matrix_test(f, r)
        words = ["X", "XXX", "XXXXX", "XXXXXXX"]
        words += [
            "X" * a + "Y" + "X" * b + "Z" + "X" * c
            for a, b, c in product(range(4), repeat=3)
            if a + b + c <= 4
        ]
        if f != "D":
            words += ["XYZYZ", "XXYXZYZ", "YYXXZXZ", "YXZYXXZ"]
        wick(f, r, words)
