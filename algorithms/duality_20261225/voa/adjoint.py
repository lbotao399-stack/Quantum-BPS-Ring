"""Covariants of the derived commuting pair with one free matrix index."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from random import Random
from flint import nmod_mat
from hall import group, plus, powers, columns, word, replace, sample

PLANES = 3


@cache
def dimensions(kind, x, y, b):
    # Multiply the entire character by one more adjoint and the Weyl numerator.
    roots, steps = group(kind)
    d = Counter()
    for k in roots:
        for j, i in steps.items():
            d[plus(k, j)] += i
    a, c, e = sorted(
        [powers(kind, x, False), powers(kind, y, False), powers(kind, b, True)], key=len
    )

    @cache
    def mult(w):
        return sum(s * e[plus(z, w)] for z, s in d.items() if s)

    return sum(i * j * mult(plus(u, v)) for u, i in a.items() for v, j in c.items())


@cache
def slots(kind, x, y, b, extra=False):
    oriented = kind == "A"
    if not extra:
        return columns(x, y, b, False, oriented)
    out = []
    for i, j, k in product(range(x + 1), range(y + 1), range(b + 1)):
        w = set()
        for pos in combinations(range(i + j + k), k):
            for xs in combinations(set(range(i + j + k)) - set(pos), i):
                a, v = word(
                    "Z"
                    + "".join(
                        "b" if u in pos else "X" if u in xs else "Y"
                        for u in range(i + j + k)
                    ),
                    False,
                    oriented,
                )
                if a:
                    w.add(v)
        for r in slots(kind, x - i, y - j, b - k):
            for v in sorted(w):
                out.append(tuple(sorted((*r, v))))
    return out


def allowed(kind, i, j, odd, positive):
    if kind == "A":
        return not positive or i + j > 0
    return (i + j) % 2 == odd and (not positive or i + j > odd)


@cache
def choices(kind, x, y, k, odd, positive=False, first=(-1, -1)):
    # Basis of a symmetric power of R or an exterior power of M.
    if min(x, y, k) < 0:
        return ()
    if not k:
        return ((),) if not x + y else ()
    out = []
    for i, j in product(range(x + 1), range(y + 1)):
        if not allowed(kind, i, j, odd, positive):
            continue
        if (i, j) < first or ((i, j) == first and odd):
            continue
        for rest in choices(kind, x - i, y - j, k - 1, odd, positive, (i, j)):
            out.append(((i, j),) + rest)
    return tuple(out)


def test_map(kind, x, y, b, p):
    # Direct substitutions on the symmetric and alternating slots.
    # For odd slots, the sign is the sign of moving the chosen entry to the front.
    cols = []
    targets = set()
    kernel = 0
    for i, j in product(range(x + 1), range(y + 1)):
        for h, k in product(range(x - i + 1), range(y - j + 1)):
            left = PLANES - b
            cx, cy = x - i - h, y - j - k
            if allowed(kind, i, j, 1, False):
                for ordinary in choices(kind, h, k, left, 0):
                    for exterior in choices(kind, cx, cy, b, 1):
                        terms = Counter()
                        for a, (u, v) in enumerate(ordinary):
                            terms[
                                0,
                                i + u,
                                j + v,
                                ordinary[:a] + ordinary[a + 1 :],
                                exterior,
                            ] += 1
                        for a, (u, v) in enumerate(exterior):
                            terms[
                                1,
                                i + u,
                                j + v,
                                ordinary,
                                exterior[:a] + exterior[a + 1 :],
                            ] += (-1) ** a
                        targets.update(terms)
                        cols.append(terms)
                kernel += len(choices(kind, h, k, left, 0, True)) * len(
                    choices(kind, cx, cy, b, 1, True)
                )
            if kind != "A" and allowed(kind, i, j, 0, False):
                kernel += len(choices(kind, h, k, left, 0, True)) * len(
                    choices(kind, cx - 1, cy - 1, b - 1, 1, True)
                )
    rank = (
        nmod_mat([[v[k] for k in sorted(targets)] for v in cols], p).rank()
        if cols
        else 0
    )
    assert len(cols) - kernel == rank
    return (len(cols), kernel, rank)


def check(kind, A, B, p):
    rng = Random(9412)
    n = {"A": 3, "B": 7, "C": 6}[kind]
    ranks = [0]
    raw = []
    dims = []
    tests = []
    last = None
    prev, old = [], None
    for b in range(B + 1):
        x = A - b
        y = B - b
        d = dimensions(kind, x, y, b)
        dims.append(d)
        terms = slots(kind, x, y, b, True)
        raw.append(len(terms))
        tests.append(test_map(kind, x, y, b, p))
        mat = None
        if d:
            mat = nmod_mat(
                [
                    [f(w, False) for w in terms]
                    for f in (sample(kind, n, p, rng, b, True) for _ in range(d + 4))
                ],
                p,
            )
            assert mat.rank() == d
        if b:
            if d and dims[-2]:
                col = [replace(w, False, kind == "A") for w in terms]
                m = nmod_mat([[im.get(w, 0) for im in col] for w in prev], p)
                if last is not None:
                    assert (last * m).rank() == 0
                ranks.append((old * m).rank())
                last = m
            else:
                ranks.append(0)
                last = None
        prev = terms
        old = mat
    ranks.append(0)
    h = [d - ranks[i] - ranks[i + 1] for i, d in enumerate(dims)]
    assert h == [k[2] for k in tests], (kind, A, B, h, tests)
    print(
        kind,
        A,
        B,
        p,
        "words",
        raw,
        "invariant",
        dims,
        "ranks",
        ranks[1:-1],
        "source/kernel/image",
        tests,
        flush=True,
    )


if __name__ == "__main__":
    for kind, a, b in [
        ("A", 3, 3),
        ("A", 4, 3),
        ("B", 4, 4),
        ("C", 4, 4),
        ("B", 5, 4),
        ("C", 5, 4),
        ("B", 5, 5),
        ("C", 5, 5),
    ]:
        for p in (1000003, 1000033):
            check(kind, a, b, p)
