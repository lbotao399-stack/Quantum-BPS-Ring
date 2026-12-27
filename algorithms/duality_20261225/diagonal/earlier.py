"""Polynomial inputs of the second differential before level 68 in SU(3)."""

from collections import Counter
from functools import cache
from itertools import product
import json
from math import comb
from pathlib import Path
import sys
from flint import fmpq_mat as Mat

import components as C
import fifteen
import insertion
import products as P
import residue as R
from residue import m, g, s, A, ys, add, times, sc, letter
from origin import BASE

sys.path.insert(0, str(BASE / "collision_multiplets_20261224"))
from flavour import polar  # noqa: E402

# Order of the seven central letters in the block enumerator.
CENTER = (1, 2, 4, 6, 3, 5, 7)
INDICES = json.loads(Path(__file__).with_name("word_indices.json").read_text())


def inputs(B, d, excitation=0):
    """Central letters, gravitons and translation mask in products.py order."""
    b = B - 4 - 2 * excitation
    a = d - 4 - 2 * excitation
    for r in range(b + 1):
        for v in range(r + 1):
            for z in range(r - v + 1):
                grav = (1,) * (r - v - z) + (2,) * v + (4,) * z
                for mask in range(8):
                    h = (mask & 1) - v - z
                    if h < 0:
                        continue
                    for x23, x12, x13 in product(range(2), repeat=3):
                        y = b - r - v - int(bool(mask & 2)) - x23 - x12
                        u = b - r - z - int(bool(mask & 4)) - x23 - x13
                        if (y + u - h + x23) % 2:
                            continue
                        f = (y + u - h + x23) // 2
                        t = a - r - grav.count(1) - (mask & 1) - f - x12 - x13
                        mult = t, y - f, u - f, x23, x12, x13, f
                        if min(mult) < 0:
                            continue
                        central = tuple(
                            sorted(
                                i
                                for i, j in zip(CENTER, mult, strict=True)
                                for _ in range(j)
                            )
                        )
                        key = central, grav, mask
                        assert P.weight(key) == (a, b, b, a)
                        yield key


@cache
def translated(mask):
    """Eight insertions at s0=1, restoring the first degree, divided by -160."""
    z = C.threshold()
    for i in (4, 2, 1):
        if mask & i:
            z = C.derive(z, C.translate, i)
    poly = insertion.integ(insertion.ev(z))

    def term(w, v):
        degree = 4 + (mask & 1) - sum(2 if i % 2 else -1 for i in w)
        assert degree % 2 == 0
        return m(sc(-v / 160, degree), *((s if i % 2 else g)[i // 2] for i in w))

    return add(*(term(w, v) for w, v in poly.items()))


@cache
def graviton(i):
    if i == 1:
        return s[3]
    return add(times(m(ys[i // 2], A[3]), 2), times(m(A[i // 2], ys[3]), -2))


def integral(key):
    c, w, mask = key
    return m(
        sc((-1) ** sum(C.odd(i) for i in c)),
        *(letter(i) for i in c),
        *(graviton(i) for i in w),
        translated(mask),
    )


@cache
def powers(a):
    """Degrees of p,q multiplying the selected coefficient."""
    return [(i, (a - 2 * i) // 3) for i in range(a // 2 + 1) if (a - 2 * i) % 3 == 0]


@cache
def residue(a, b, i, j):
    return sum(
        comb(i, x)
        * comb(j, y)
        * 3 ** (i - x)
        * (-2) ** (j - y)
        * 2**y
        * R.res(a + 2 * x + 2 * y, b)
        for x in range(i + 1)
        for y in range(j + 1)
    )


def evaluate(f, d):
    out = Counter()
    for (a, b, w), v in f.items():
        if a >= 0:
            continue
        for i, j in powers(R.degree(w) - d - 5):
            out[w, i, j] += v * residue(a, b, i, j)
    return {k: v for k, v in out.items() if v}


def coordinates(B, d):
    """Linear cohomology slots including both centralizer duals, and Laurent powers."""

    def choose(w, i, b, c, h):
        if i == 16:
            if not (b or c or h):
                for j, k in powers(R.degree(w) - d - 5):
                    yield w, j, k
            return
        if i in (0, 4):
            yield from choose(w, i + 1, b, c, h)
            return
        x, y, z = i & 1, (i % 4) >> 1, int(i >= 8)
        cap = min(b if x else B, c if y else B, h if z else B, 1 if R.odd(i) else B)
        for n in range(cap + 1):
            yield from choose(w + (i,) * n, i + 1, b - x * n, c - y * n, h - z * n)

    return list(choose((), 0, B, B, 2))


def matrix(vectors, basis):
    return Mat([[str(f.get(w, 0)) for w in basis] for f in vectors])


def preceding(B, step, full=False):
    d = 3 * B - 6 - step
    old = (0, 5, 6, 8, 8)[step]
    indices = INDICES[str(step)]
    words = list(R.words(old, -step))
    power = (7,) * (B - old)
    source = coordinates(old, 3 * old - 6 - step)
    basis = [(tuple(sorted(w + power)), i, j) for w, i, j in source]
    assert set(basis) == set(coordinates(B, d))
    z = [
        evaluate(m(*(letter(i) for i in words[k])), 3 * old - 6 - step) for k in indices
    ]
    M = matrix(z, source)
    assert M.rank() == len(indices) == (0, 30, 59, 98, 149)[step]
    assert len(source) == (0, 34, 71, 126, 202)[step]
    N, _ = M.numer_denom()
    Q, gap = N.nullspace()
    kernel = Mat([row[:gap] for row in Q.tolist()])
    assert M * kernel == Mat(len(z), gap) and kernel.rank() == gap
    print("B, degree, slots, reflected rank, remaining", B, d, len(basis), len(z), gap)

    def project(vectors):
        return matrix((evaluate(v, d) for v in vectors), basis) * kernel

    if full:
        cnt = 0
        for w in R.words(B, -step):
            assert project([m(*(letter(i) for i in w))]) == Mat(1, gap)
            cnt += 1
        print("Additional full reflected check", cnt)
    return project


def small():
    # A vector in the ten-dimensional subspace at B=5, outside the nine products.
    basis = list(fifteen.small())
    assert set(basis) == set(inputs(5, 9))
    products = P.table(1)((5, 1, 1, 5))

    def test(z):
        return sum(v * R.value(integral(k), 5) for k, v in z.items())

    assert all(not test(z) for z in products)
    x = {
        ((1, 1, 1, 1, 7), (), 0): 3,
        ((1, 1, 1, 3, 5), (), 0): 12,
        ((1, 1, 1), (1,), 0): 2,
    }
    complement = fifteen.dressed({((1, 1), (), 0): 1})
    assert test(x) == 0 and test(complement) == 3
    assert fifteen.rank(products, basis) == 9
    assert fifteen.rank(products + [x, complement], basis) == 11
    print("Small threshold ranks", 9, 10, 11)
    return x


def eight(step, span, full=False):
    d = 18 - step
    keys = list(inputs(8, d))
    assert len(keys) == len(set(keys)) == 90
    assert set(keys) == {P.state(v) for v in P.odd_basis(d - 10) if not v[0]}
    project = preceding(8, step, full)
    threshold = project(integral(k) for k in keys)
    dressed = project([m(R.V(1), s[3], s[3])]) / 2
    combined = Mat(threshold.tolist() + dressed.tolist())
    assert threshold.rank() == (0, 4, 12, 27, 48)[step]
    assert combined.rank() == threshold.rank() + int(step >= 3)
    products = span((d - 4, 4, 4, d - 4))
    assert set().union(*products) <= set(keys)
    closed = matrix(products, keys)
    assert closed.rank() == len(products) == (0, 86, 78, 63, 40)[step]
    assert closed * threshold == Mat(len(products), threshold.ncols())
    print(
        "Degree, threshold rank, with excitation, independent closed products",
        d,
        threshold.rank(),
        combined.rank(),
        closed.rank(),
    )
    if step > 2:
        return
    selected = []
    for k in sorted(keys, key=lambda v: (-len(v[1]), v[2], v[0])):
        if len(k[1]) < 2:
            break
        test = selected + [k]
        M = Mat([threshold.tolist()[keys.index(u)] for u in test])
        if M.rank() == len(test):
            selected = test
        if len(selected) == threshold.ncols():
            break
    assert len(selected) == threshold.ncols() and M.rank() == len(selected)
    v = -M.transpose().solve(dressed.transpose())
    assert M.transpose() * v == -dressed.transpose()
    for key, row in zip(selected, v.tolist(), strict=True):
        if row[0]:
            print("Added threshold term", key, row[0])


def ten():
    project = preceding(10, 3)
    vals = [integral(k) for k in inputs(10, 21) if len(k[1]) >= 3]
    z = project(vals)
    x = project([m(R.V(1), *([s[3]] * 4))]) / 2
    assert len(vals) == 70 and z.rank() == 27
    assert Mat(z.tolist() + x.tolist()).rank() == 28
    print(
        "B=10, at least three gravitons, rank, with earlier excitation",
        len(vals),
        27,
        28,
    )


def lowering():
    # The undotted L1 and K1 anticommutator on individual letters.
    for i in range(1, 8):
        x = {(i,): 1}
        a = C.derive(C.derive(x, C.translate, 1), C.lower, 1)
        b = C.derive(C.derive(x, C.lower, 1), C.translate, 1)
        assert insertion.add(a, b) == insertion.scl(x, (i >> 1).bit_count())
    w = insertion.grav(1)
    v = insertion.mul(w, w, insertion.primary())
    a = C.derive(C.derive(v, C.translate, 1), C.lower, 1)
    z = C.three(v)
    assert z and C.three(a) == insertion.scl(z, 16)
    print("Simple terms, triple translate, lowering factor", len(v), len(z), 16)
    for start, rank in ((6, 270), (9, 468)):
        size, blocks = polar(start)
        assert size == rank
        print(
            "Central degree, rank, ((size, determinant), frequency)",
            start + 2,
            size,
            blocks,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    if sys.argv[1:] not in ([], ["--all"]):
        raise SystemExit("Use --all for the additional full reflected test")
    span = P.table(1, [small()])
    for step in range(1, 5):
        eight(step, span, bool(sys.argv[1:]))
    ten()
    lowering()
