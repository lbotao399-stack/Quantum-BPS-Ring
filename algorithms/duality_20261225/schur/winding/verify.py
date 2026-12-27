"""All-winding comparison, with no interpolation in either fugacity."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import prod, lcm
import sys

from curve import Rat, ring, one, elliptic
from periods import generate, reduce_terms
from series import compare, haar


def basis(d):
    """Eliminate only inside rows with identical scaling weight."""
    p = defaultdict(Counter)
    for key, v in sorted(d.items()):
        m = key[-1]
        deg = sum((1 if t == "L" else -2) + j for t, j, *_ in m)
        p[(*key[:4], deg)][m] = v
    b = {}
    for z in sorted(p, key=lambda h: len(p[h])):
        row = p[z]
        while row:
            m = min(row)
            if m in b:
                a = row[m]
                for n, x in b[m].items():
                    row[n] -= x * a
                row = reduce_terms(row)
            else:
                b[m] = {n: F(x) / row[m] for n, x in row.items()}
                break
    print(
        "coefficients",
        len(p),
        "basis",
        len(b),
        "size",
        sum(map(len, b.values())),
        "max",
        max(map(len, b.values())),
        flush=True,
    )
    return list(b.values())


def verify(b):
    """Factor and recombine before evaluating all cleared integer polynomials."""
    atom = elliptic(*(Rat(t) for t in ring.gens()))
    atoms = sorted(set(x for row in b for m in row for x in m))
    P = []
    split = {}
    for x in atoms:
        v = atom(x)
        assert v
        ex = Counter()
        coeff = F(1)
        for f, sign in ((v.b, -1), (v.a, 1)):
            if f.degrees()[2:] == (0, 0):
                n, parts = f.factor()
            else:
                n, parts = 1, [(f, 1)]
            assert prod((p**e for p, e in parts), start=one) * n == f
            coeff *= F(int(n)) ** sign
            for p, e in parts:
                if p not in P:
                    P.append(p)
                ex[P.index(p)] += sign * e
        split[x] = coeff, ex

    def reduce(row):
        tmp = Counter()
        for m, f in row.items():
            v = Counter()
            q = f
            for x in m:
                coef, w = split[x]
                v.update(w)
                q *= coef
            tmp[tuple(sorted((a, e) for a, e in v.items() if e))] += q
        tmp = {k: v for k, v in tmp.items() if v}
        if not tmp:
            return {}, 0
        den = lcm(*(v.denominator for v in tmp.values()))
        s = [(dict(k), int(v * den)) for k, v in tmp.items()]
        m = {i: min(d.get(i, 0) for d, v in s) for i in set(k for d, v in s for k in d)}
        t = [(tuple(i for i in m for j in range(d.get(i, 0) - m[i])), v) for d, v in s]
        assert len(dict(t)) == len(t)
        return dict(t), max(sum(P[i].total_degree() for i in z) for z, v in t)

    @lru_cache(maxsize=12)
    def horner(t):
        if not t:
            return ring.constant(0)
        total = Counter()
        for m, v in t:
            total.update(set(m))
        if not total:
            return ring.constant(sum(v for _, v in t))
        i = max(total, key=lambda x: (total[x], P[x].total_degree(), x))
        a, b = [], []
        for m, v in t:
            if i in m:
                k = m.index(i)
                a.append((m[:k] + m[k + 1 :], v))
            else:
                b.append((m, v))
        return P[i] * horner(tuple(a)) + horner(tuple(b))

    print("elliptic coefficients", len(atoms), flush=True)
    max_deg = 0
    for i, row in enumerate(b):
        t, d = reduce(row)
        max_deg = max(max_deg, d)
        assert not horner(tuple(t.items())), i
    print("zero integer polynomials", len(b), "maximum degree", max_deg)


def run(r):
    print("rank", r, flush=True)
    diff = Counter()
    checks = []
    for g, sign in (("B", 1), ("C", -1)):
        data = generate(r, g)
        digest = sha256()
        for key, v in sorted(data.items()):
            assert len([x for x in key[-1] if x[0] == "R"]) == r * r
            digest.update(f"{key} {v}\n".encode())
            diff[key] += sign * v
        print(g, len(data), digest.hexdigest(), flush=True)
        checks.append(compare(r, g, data))
    a, b = checks
    assert set(a) == set(b)
    controls = []
    for pair, row in a.items():
        if row != b[pair]:
            assert len(pair) == 2
            j = next(j for j, x in enumerate(row) if x != b[pair][j])
            controls.append((pair, j, int(row[j] - b[pair][j])))
    print("first product differences", controls, flush=True)
    assert ((4, 4), 12 * (r - 3), 2) in controls
    d = reduce_terms(diff)
    print("terms before elliptic identities", len(d))
    verify(basis(d))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    haar()
    for n in sys.argv[1:] or ("3", "4"):
        assert n in ("3", "4")
        run(int(n))
