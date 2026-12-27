"""Exact six-point polynomials on four independent covariance ratios."""

import math
from hashlib import sha256
import flint
from math import factorial as f, prod, comb
from itertools import permutations, product
from collections import Counter, defaultdict
from functools import cache


def sign(p):
    return (-1) ** sum(u > v for i, v in enumerate(p) for u in p[:i])


def count(p):
    return tuple(
        p[i : i + 2].count(j) + p[i : i + 2].count(j + 1)
        for i in range(0, len(p), 2)
        for j in range(0, len(p), 2)
    )


def rep(n):
    t = {}
    for p in permutations(range(2 * n)):
        t.setdefault(count(p), p)
    return t


@cache
def ops(n, m, col):
    # One marked propagator per row. Its column is the unique odd multiplicity.
    if m == 1:
        return (((col,), 1),)
    return tuple(
        (
            p,
            prod(
                math.prod(range(c - (c % 2 == 0), 0, -2)) for c in Counter(p).values()
            ),
        )
        for p in product(range(n), repeat=m)
        if all((u == col) == (c % 2 == 1) for u, c in Counter(p).items())
    )


@cache
def pairs(n, m, col):
    d = {}
    for v, w in ops(n, m, col):
        e = tuple((v.count(k) + v.count(k + 1)) // 2 for k in range(0, n, 2))
        d[v] = (w, e)
    return d


@cache
def transition(n, m, mask, col):
    out = defaultdict(int)
    options = [tuple(k for k in range(n) if not (x >> k) & 1) for x in mask]
    table = pairs(n, m, col)
    for seq in product(*options):
        if seq not in table:
            continue
        w, e = table[seq]
        h = tuple(sorted(x | (1 << k) for x, k in zip(mask, seq)))
        q = (-1) ** sum((x >> (k + 1)).bit_count() for x, k in zip(mask, seq))
        out[h, e] += q * w
    return tuple((h, e, w) for (h, e), w in out.items() if w)


def expected(C, m):
    """Determinant moments with m simultaneous ordered determinants."""
    b = len(C)
    n = b * 2

    @cache
    def partial(half, z):
        if len(half) == 0:
            return {(0,) * m: 1}
        data = partial(half[:-1], z)
        new = defaultdict(int)
        col = half[-1]
        row = C[(z + len(half) - 1) // 2]
        for mask, u in data.items():
            for h, e, w in transition(n, m, mask, col):
                new[h] += w * u * prod(c**j for c, j in zip(row, e))
        return {h: v for h, v in new.items() if v}

    def eval(p):
        a = partial(p[:b], 0)
        y = partial(p[b:], b)
        val = 0
        for mask, u in a.items():
            k = tuple((1 << n) - 1 - x for x in mask[::-1])
            if k in y:
                mult = f(m) // prod(f(i) for i in Counter(mask).values())
                v = u * y[k]
                assert v % mult == 0
                parity = sum(
                    j for x in mask for j in range(n) if x & (1 << j)
                ) - m * comb(b, 2)
                val += (-1) ** parity * (v // mult)
        return sign(p) * val

    vals = {part: eval(p) for part, p in rep(b).items()}
    partial.cache_clear()
    transition.cache_clear()
    return vals


def symmetric(C, m):
    """Integrate the three quaternion columns, one at a time."""
    n = len(C)
    assert n == 3
    q, v, w = zip(*C)
    A = {}
    B = {}
    C1 = {}
    for i in range(3):
        j = (i + 1) % 3
        k = (i + 2) % 3
        A[i] = v[j] * w[k] + v[k] * w[j]
        B[i] = w[j] * w[k]
        C1[i] = v[j] * v[k]

    def E(row, lin):
        out = defaultdict(int)
        for expo, x in row.items():
            for i in range(3):
                idx = list(expo)
                idx[i] += 1
                out[tuple(idx)] += q[i] * lin[i] * x
        return out

    val = 0
    for h in range(m // 2 + 1):
        row = {(0, 0, 0): 1}
        for a in [A] * (m - 2 * h) + [B, C1] * h:
            row = E(row, a)
        val += (
            (-1) ** h
            * (m - h + 1)
            * comb(m - h, h)
            * sum(prod(f(j + 1) for j in expo) * x for expo, x in row.items())
        )
    return val * f(m + 1) * f(m)


def det(C):
    return sum(
        sign(p) * prod(C[i][j] for i, j in enumerate(p)) for p in permutations(range(3))
    )


def delta(C):
    return sum(
        sign(p) * prod(C[i][j] for i in range(3) for j in range(3) if j != p[i])
        for p in permutations(range(3))
    )


def match(v, n):
    ct = list(range(2 * n))
    for i in range(n):
        adj = [n + j for j in range(n) if v[i * n + j]]
        k = adj + [i]
        v0 = ct[i]
        for t in k:
            h = ct[t]
            ct = [v0 if x == h else x for x in ct]
    return len(set(ct))


def orth(C, m, vals):
    n = len(C)
    return sum(
        m ** match(u, n)
        * prod(C[i // n][i % n] ** k for i, k in enumerate(u))
        * v
        * (2 ** (2 * n) // prod(f(h) for h in u))
        for u, v in vals.items()
    )


ctx = flint.fmpz_mpoly_ctx.get(["a", "b", "c", "d"])
a, b, c, d = ctx.gens()
C = ((a, b, 1), (c, d, 1), (1, 1, 1))


def mix2(C, t):
    n = len(C)
    z = 0
    for p in permutations(range(n)):
        key = tuple(2 * (j == p[i]) for i in range(n) for j in range(n))
        z += prod(C[i][j] for i, j in enumerate(p)) * t[key]
    return z * 2**n


def cycles(p, q):
    labels = list(range(len(p)))
    ct = len(p)
    for i, j in zip(p, q):
        a = labels[i]
        b = labels[j]
        if a != b:
            ct -= 1
            labels = [b if obj == a else obj for obj in labels]
    return ct


def link(C, t, n):
    r = len(C)
    tmp = {
        u: v * prod(C[i // r][i % r] ** k for i, k in enumerate(u))
        for u, v in t.items()
    }
    out = {}
    for e, q in rep(r).items():
        cnt = Counter()
        for p in permutations(range(2 * r)):
            cnt[count(p)] += n ** cycles(p, q)
        out[e] = sum(v * tmp[k] for k, v in cnt.items())
    return out


def digest(poly):
    t = sorted(poly.to_dict().items())
    return sha256(str(t).encode()).hexdigest()


def compare(now, m, last):
    if last:
        changed = [x - last[k] for k, x in now.items() if x != last[k]]
        assert all(x % delta(C) == 0 for x in changed)
        print("vector", m, len(now), len(changed), "differ before the locus")
    for kind, x, n in [
        ("parent", mix2(C, now), m),
        ("orthogonal", orth(C, m + 2, now), m + 1),
    ]:
        y = symmetric(C, n)
        rem = x - y
        v, u = divmod(rem, delta(C))
        assert not u
        if m == 1:
            assert not rem
        else:
            assert rem
        if kind == "parent" and m == 3:
            assert v == 2304 * det(C)
        print(kind, n, len(x), len(y), len(rem), len(v), digest(v))
    return link(C, now, m + 2)


if __name__ == "__main__":
    print("endpoint degree Wick_A Wick_S difference residual digest_after_division")
    last = None
    for m in 1, 3, 5:
        now = expected(C, m)
        last = compare(now, m, last)
    for m in 7, 9:
        last = compare(last, m, None)
