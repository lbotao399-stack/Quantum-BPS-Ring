"""Cartan evaluation of classical products including all translations and both gauginos."""

from collections import defaultdict
from functools import cache
from random import Random
from flint import nmod_mat
from characters import euler, series


def generators(kind, i, j, t):
    # 0=bottom, 1=b, 2=p, 3=top.
    for degree in (2, 3) if kind == "S" else (2, 4, 6):
        for family in range(4):
            rem = degree - (family in (1, 2)) - 2 * (family == 3)
            for a in range(rem + 1):
                b = rem - a
                u = a + int(family in (1, 3))
                v = b + int(family in (1, 3))
                if u > i or v > j:
                    continue
                for m in range(t + 1 - int(family >= 2)):
                    yield (
                        (family, a, b, m),
                        (u, v, m + int(family >= 2)),
                        (0, -1, 1, 0)[family],
                    )


def words(kind, i, j, t):
    gs = list(generators(kind, i, j, t))
    out = defaultdict(list)

    def extend(row, i, j, t, h, first):
        if not (i or j or t):
            out[h].append(row)
            return
        for q in range(first, len(gs)):
            label, (u, v, d), a = gs[q]
            if u <= i and v <= j and d <= t:
                extend(row + (label,), i - u, j - v, t - d, h + a, q + int(a != 0))

    extend((), i, j, t, 0, 0)
    return out


@cache
def sign(a, b):
    if a & b:
        return 0
    inversions = 0
    while a:
        bit = a & -a
        inversions += ((bit - 1) & b).bit_count()
        a -= bit
    return 1 - 2 * (inversions % 2)


def multiply(a, b, p):
    if not a or not b:
        return {}
    out = defaultdict(int)
    for mask, v in a.items():
        for m, z in b.items():
            if not mask & m:
                out[mask | m] += sign(mask, m) * v * z
    return {k: v % p for k, v in out.items() if v % p}


def evaluate(kind, t, letters, p, rng):
    # Use independent formal Cartan fermions and sample only the even jets.
    r = 3

    def coefficients(odd, offset):
        out = []
        for m in range(t + 1):
            a = []
            for n in range(2 if kind == "S" else r):
                a.append(
                    {1 << ((2 * m + offset) * r + n): 1}
                    if odd
                    else {0: rng.randrange(p)}
                )
            if kind == "S":
                extra = defaultdict(int)
                for u in a:
                    for k, v in u.items():
                        extra[k] -= v
                a.append(extra)
            out.append(a)
        return out

    X = coefficients(False, 0)
    Y = coefficients(False, 1)
    B = coefficients(True, 0)
    P = coefficients(True, 1)

    @cache
    def scalar(n, a, b, m):
        if not a + b:
            return int(m == 0)
        row = X if a else Y
        c, d = (a - 1, b) if a else (a, b - 1)
        return sum(scalar(n, c, d, m - v) * row[v][n][0] for v in range(m + 1)) % p

    values = {}
    for label in letters:
        family, a, b, m = label
        terms = defaultdict(int)
        for n in range(r):
            if family == 0:
                terms[0] += scalar(n, a, b, m)
            if family in (1, 2):
                row = B if family == 1 else P
                for v in range(m + 1):
                    for mask, q in row[v][n].items():
                        terms[mask] += q * scalar(n, a, b, m - v)
            if family == 3:
                for k in range(m + 1):
                    factor = scalar(n, a, b, m - k)
                    for v in range(k + 1):
                        j = k - v
                        terms[0] += (
                            factor
                            * (j + 1)
                            * (
                                X[v][n][0] * Y[j + 1][n][0]
                                - Y[v][n][0] * X[j + 1][n][0]
                            )
                        )
                        for mask, q in multiply(B[v][n], P[j][n], p).items():
                            terms[mask] -= factor * (a + b + 2) * q
        values[label] = {k: v % p for k, v in terms.items() if v % p}
    return values


def rank_test(kind, i, j, t, p, target=None, repeat=None):
    rng = Random(26119)
    ops = words(kind, i, j, t)
    keys = {label for terms in ops.values() for term in terms for label in term}
    mats = defaultdict(list)
    ranks = defaultdict(int)
    if target is None:
        target = abs(euler(series("T" if kind == "S" else kind, i, j, t)))
    count = repeat or max(map(len, ops.values())) + 2
    for test in range(1, count + 1):
        letters = evaluate(kind, t, keys, p, rng)
        for gh, terms in ops.items():
            if ranks[gh] == len(terms):
                continue
            rows = defaultdict(lambda: [0] * len(terms))
            for k, term in enumerate(terms):
                out = {0: 1}
                for label in term:
                    out = multiply(out, letters[label], p)
                for mask, value in out.items():
                    rows[mask][k] = value
            if rows:
                m, rk = nmod_mat(mats[gh] + list(rows.values()), p).rref()
                if rk > ranks[gh]:
                    mats[gh] = [
                        [int(m[a, b]) for b in range(len(terms))] for a in range(rk)
                    ]
                    ranks[gh] = rk
        if sum(ranks.values()) == target:
            break
        if sum(ranks.values()) > target:
            raise ArithmeticError((kind, i, j, t, ranks, target))
    return dict(sorted(ranks.items())), test


if __name__ == "__main__":
    for i, j, t in [
        (2, 2, 2),
        (3, 2, 2),
        (3, 3, 2),
        (4, 2, 2),
        (4, 3, 2),
        (3, 3, 3),
        (3, 3, 4),
        (2, 2, 6),
    ]:
        for kind in ("S", "B"):
            h = euler(series(kind, i, j, t))
            tval = euler(series("T", i, j, t)) if kind == "S" else h
            for prime in (1000003, 1000033):
                dims, trials = rank_test(kind, i, j, t, prime, target=abs(tval))
                print(
                    kind,
                    i,
                    j,
                    t,
                    prime,
                    "ordinary",
                    h,
                    "twined",
                    tval,
                    "draws",
                    trials,
                    "Cartan",
                    dims,
                    "sum",
                    sum(dims.values()),
                    flush=True,
                )
                assert sum(dims.values()) == abs(tval)
                assert euler(dims) == h
