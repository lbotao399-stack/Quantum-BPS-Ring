"""Formal period shifts of a flavoured Schur measure.

An affine argument (a,b,h,*v) means a*log(u)/2 + b*log(p)/2 + h*pi*i
plus the integer combination v of the remaining logarithmic holonomies.
An atom is (kind, divided Taylor order, affine argument). At a constant
point we store the Laurent coefficient, including the regular term at
a pole. The L value is centred by adding b/2. See README.md.
"""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb, factorial


def reduce_terms(f):
    return Counter({k: v for k, v in f.items() if v})


def times(a, b):
    v = Counter()
    for m, s in a.items():
        for n, t in b.items():
            v[tuple(sorted(m + n))] += s * t
    return reduce_terms(v)


def merge(x, y):
    a, b, h, *w = x
    c, d, k, *v = y
    return (a + c, b + d, (h + k) % 2, *(m + n for m, n in zip(w, v, strict=True)))


def mul(n, x):
    a, b, h, *v = x
    return n * a, n * b, n * h % 2, *(n * k for k in v)


def unit(n, i, c=1):
    return tuple((c if i == j else 0) for j in range(n))


def without(v, i):
    return v[:i] + v[i + 1 :]


def unitx(n, i, c=1):
    return (0, 0, 0) + unit(n, i, c)


def substitute(x, i, y):
    return merge(without(x, i + 3), mul(x[3 + i], y))


def poles(kind, x, i, order):
    """Representatives in the open annulus. Heights use |u|=|p|^(1/100)."""
    outer = order[i]
    k = x[3 + i]
    if not k:
        return
    assert abs(k) in [1, 2]
    for a in [2, -2] if kind == "R" else [0]:
        v = without(x, i + 3)
        raw = (a - v[0],) + tuple(-t for t in v[1:])
        assert all(u % k == 0 for u in raw), (x, k, raw)
        a0, b0, h0, *w = (t // k for t in raw)
        height = F(a0, 200) + sum(m * r for m, r in zip(w, without(order, i)))
        for h in range(abs(k)):
            for b in range(abs(k)):
                lev = b0 + 2 * b // abs(k)
                t = height + F(lev, 2) - outer
                assert t.denominator > 1, (kind, x, v, i, order)
                yield (
                    a0,
                    lev - 2 * (t.numerator // t.denominator),
                    (h0 + h * 2 // abs(k)) % 2,
                    *w,
                )


def period_polynomial(factors, i):
    # B-B(px)=P on a product of quasi-periodic factors.
    # P carries divided derivatives. All R are periodic.
    L = ("L", 0, unitx(len(factors[0][2]) - 3, i))
    c = Counter({tuple(sorted(factors)): 1})
    out = Counter()
    r = 0
    poly = Counter({(): 1})
    while c:
        fac = Counter({(L,): F(1, r + 1)})
        if r:
            fac[()] = -F(r, r + 1)
        poly = times(poly, fac)
        out.update(times(poly, c))
        delta = Counter()
        for mon, s in c.items():
            d = Counter({(): s})
            for kind, j, x in mon:
                f = Counter({((kind, j, x),): 1})
                if kind == "L" and not j and x[3 + i]:
                    f[()] = -x[3 + i]
                d = times(d, f)
            delta.update(d)
            delta[mon] -= s
        c = reduce_terms(delta)
        r += 1
    return reduce_terms(out)


@cache
def coeff(kind, j, x):
    """At -U shift by a whole period before or after reflection."""
    a, b, h, *v = x
    assert not any(v)
    b0 = b % 2
    if kind == "L" and j == 0:
        if a == 0:
            return Counter({(): -F(b, 2)}) if b else {}
        f = 1 if a > 0 else -1
        ans = Counter({((kind, j, abs(a), b0, h),): f})
        if b:
            ans[()] = -F(b, 2)
        return ans
    if kind == "L":
        if a == 0:
            if not b0 and not h and j == -1:
                return Counter({(): 1})
            if j % 2 == 0 or j < 0:
                return {}
        elif j < 0:
            return {}
    else:
        if a == 0:
            if j % 2 or j < 0 or (not b0 and not h and j == 0):
                return {}
        elif j < -int(abs(a) == 2 and b0 == 0 and h == 0):
            return {}
    return Counter(
        {((kind, j, abs(a), b0, h),): (-1 if a < 0 and (j + (kind == "L")) % 2 else 1)}
    )


def pure_order(kind, j, x):
    a, b, h, *w = x
    if kind == "L":
        if a == 0 and b % 2 == 0 and not h:
            return -1 - j
        return 0
    if abs(a) == 2 and b % 2 == 0 and not h:
        return -1 - j
    if not a and b % 2 == 0 and not h:
        return max(2 - j, 0)
    return 0


def residue(factors, i, y, n):
    """Return (degree in winding, constant factors, moving factors, scalar)."""
    A = []
    B = []
    for kind, j, x in factors:
        z = substitute(x, i, y)
        k = x[3 + i]
        if any(z[3:]):
            B.append((kind, j, z, k))
        else:
            assert k
            A.append((kind, j, z, k, pure_order(kind, j, z)))
    need = -1 - sum(h for _, _, _, _, h in A)
    if need < 0:
        return
    ans = Counter({(0, ()): 1})
    for kind, j, z, k, h in A:
        out = Counter()
        for (extra, c), w in ans.items():
            for r in range(need - extra + 1):
                deg = h + r + j
                f = comb(deg, j) if deg >= 0 else (-1) ** j
                if not f:
                    continue
                for v, a in coeff(kind, deg, z).items():
                    scale = k ** (r + h) if r + h >= 0 else F(1, k ** (-r - h))
                    out[extra + r, c + v] += w * a * f * scale
        ans = reduce_terms(out)
    for (extra, c), w in ans.items():
        c = tuple(sorted(c))

        def recur(pos, rem, v, fac):
            if pos == len(B):
                if rem and not n:
                    return
                s = fac * n**rem
                if rem > 1:
                    s *= F(1, factorial(rem))
                if s:
                    yield rem, c, tuple(sorted(v)), s
                return
            kind, j, z, k = B[pos]
            for shift in range(rem + 1 if k else 1):
                yield from recur(
                    pos + 1,
                    rem - shift,
                    v + ((kind, j + shift, z),),
                    fac * comb(j + shift, shift) * k**shift,
                )

        yield from recur(0, need - extra, (), w)


stats = Counter()


@cache
def rec(order, w, factors):
    """Multiply by (1-p^(2n)) at every step, also at zero winding."""
    if not order:
        assert not factors
        return Counter({(0, 0, 0, 0, ()): 1})
    i = next((j for j, k in enumerate(w) if k), 0)
    m = w[i]
    if m:
        assert all(k == "R" for k, _, _ in factors)
        # (1-p^(2n))/(1-p^(mn)) with powers in p^(n/2).
        weights = {0: 1, 2: 1} if abs(m) == 1 else {0: 1}
        assert abs(m) in [1, 2]
        if m < 0:
            weights = {b + 2 * abs(m): -s for b, s in weights.items()}
        c = {factors: 1}
    else:
        weights = {0: 1, 4: -1}
        c = period_polynomial(factors, i) if factors else {(): 1}
        if not factors:
            c = {(("L", 0, unitx(len(w), i)),): 1}
    total = Counter()
    for p, f in c.items():
        pts = set()
        for kind, j, x in p:
            pts.update(poles(kind, x, i, order))
        for y in sorted(pts):
            a, b, h, *v = y
            w1 = tuple(c + m * r for c, r in zip(without(w, i), v, strict=True))
            stats["points"] += 1
            for d, z, p1, s in residue(p, i, y, m):
                stats["terms"] += 1
                for (a1, b1, h1, d1, z1), k in rec(without(order, i), w1, p1).items():
                    u = a * m + a1
                    parity = (h * m + h1) % 2
                    zn = tuple(sorted(z + z1))
                    val = k * s * f
                    for b2, t in weights.items():
                        total[u, b * m + b1 + b2, parity, d + d1, zn] += val * t
    return reduce_terms(total)


def generate(r, g, rev=0):
    """One representative of each positive-root orbit. Divide by 2r."""
    stats.clear()
    rec.cache_clear()
    coeff.cache_clear()
    d = 1 if g == "B" else 2
    roots = [unitx(r, i, d) for i in range(r)]
    for i, j in combinations(range(r), 2):
        for s in [-1, 1]:
            roots.append(merge(unitx(r, i), unitx(r, j, s)))
    f = tuple(sorted(("R", 0, x) for x in roots))
    order = tuple(F(3**i, 10000 * 3**r) for i in range(r))
    if rev:
        order = tuple(reversed(order))
    M = Counter()
    for w, c in [(unit(r, 0, d), 1), (merge(unit(r, 0), unit(r, 1)), r - 1)]:
        v = rec(order, w, f)
        print(
            g,
            w,
            "monomials",
            len(v),
            "points",
            stats["points"],
            "terms",
            stats["terms"],
            flush=True,
        )
        for k, s in v.items():
            M[k] += s * c
    rec.cache_clear()
    return reduce_terms(M)
