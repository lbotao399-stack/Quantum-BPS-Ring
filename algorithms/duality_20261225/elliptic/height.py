"""Moving-column test. Rational functions of t**height over Q(q,t)."""

from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import product
from math import comb, prod
import sys
from flint import fmpz_mpoly_ctx
from columns import leading, q as Q, t as T, one, zero, exact, shapes, make, eigen
from wrapping import build, top

ctx = fmpz_mpoly_ctx.get(["q", "t", "v"])
q, t, v = ctx.gens()
unit = ctx.constant(1)
empty = ctx.constant(0)
base = empty, unit


def reduce(n, d):
    assert d
    if not n:
        return base
    g = n.gcd(d)
    if d.leading_coefficient() < 0:
        g = -g
    return exact(n, g), exact(d, g)


def plus(u, w, sgn=1):
    a, b = u
    c, d = w
    if not c:
        return u
    if not a:
        return sgn * c, d
    g = b.gcd(d)
    left = exact(b, g)
    r = exact(d, g)
    num = a * r + sgn * c * left
    h = num.gcd(g)
    return exact(num, h), left * exact(d, h)


def mul(u, w):
    a, b = u
    c, d = w
    if not a or not c:
        return base
    x = a.gcd(d)
    y = c.gcd(b)
    return exact(a, x) * exact(c, y), exact(b, y) * exact(d, x)


def shift(r, j):
    return tuple(a.compose(q, t, v * t**j) for a in r)


@cache
def phi(i):
    return prod((1 - T ** (2 * j) for j in range(1, i + 1)), start=one)


@cache
def factor(n, i):
    return exact(phi(n), phi(n - i) * phi(i)) * prod(
        (T - Q * T ** (2 * j) for j in range(i)), start=one
    )


@cache
def augment(sh):
    data = Counter(sh)
    out = []
    for counts in product(*(range(u + 1) for u in data.values())):
        added = dict(zip(data, counts))
        rem = tuple(
            r + j
            for r, k in data.items()
            for j in [1] * added[r] + [0] * (k - added[r])
        )
        total = Counter(rem)
        weight = prod(comb(total[i + 1], u) for i, u in added.items())
        out.append((rem, sum(counts), total[1], weight))
    return out


def column_moments(sh, h, mats):
    a = b = zero
    for rem, m, x, w in augment(sh):
        k = h - m
        if k < 0:
            continue
        y, z = mats[rem + (1,) * k]
        c = w * comb(x + k, k)
        a += y * c
        b += z * c
    return a, b


def kernel(sh, mats):
    # (1-z^2/t) E(e(z) m_sh)/A(z) for the rank derivative only.
    d = sum(sh)
    out = []
    last = zero
    for h in range(d % 2, d + 3, 2):
        n = (d + h) // 2
        a, b = column_moments(sh, h, mats)
        b, last = b - last * (1 - T ** (2 * n)), b
        for i, (aa, bb) in enumerate(reversed(out), 1):
            c = factor(n, i)
            a -= aa * c
            b -= bb * c * T**i
        out.append((a, b))
    assert not out[-1][0]
    return out


@cache
def weights(d, h):
    n = (d + h) // 2
    x = phi(n).project_to_context(ctx)
    a = unit
    b = x
    for j in range(d % 2 + 2, h + 1, 2):
        a *= t * t * (t ** (j - 2) - v)
        b *= t ** (j + 1) - q * v
    return (a, b), (a * (t ** (h + 1) - q * v), b * v * (t - q) * t ** (n + 1))


def extend(d, rows, diag, sh, table):
    # Project monomial inputs to the integral form, then divide the hook.
    series = [[zero, zero] for h in range(d % 2, d + 3, 2)]
    residual = {}
    for w in reversed(rows):
        if w == sh:
            c = leading(sh)
        elif residual.get(w):
            c = exact(residual[w], diag[sh] - diag[w])
        else:
            continue
        for r, a in rows[w].items():
            residual[r] = residual.get(r, zero) + c * a
        for p, (a, b) in zip(series, table[w]):
            p[0] += a * c
            p[1] += b * c
    out = []
    for i in range(2):
        val = base
        for j, coeff in enumerate(series):
            if not coeff[i]:
                continue
            h = d % 2 + 2 * j
            a, b = weights(d, h)[i]
            val = plus(val, reduce(coeff[i].project_to_context(ctx) * a, b))
        out.append(reduce(val[0], val[1] * leading(sh).project_to_context(ctx)))
    return out


@cache
def pieri(sh):
    groups = Counter(sh)
    length = len(sh)
    out = []
    for z in product(*(range(u + 1) for u in groups.values())):
        d = sum(z)
        if not d:
            continue
        rem = tuple(
            r - j
            for (r, k), i in zip(groups.items(), z)
            for j in [0] * (k - i) + [1] * i
        )
        a = b = unit
        for i, r in enumerate(sh, 1):
            if rem[i - 1] == r:
                continue
            for j in range(i + 1, length + 1):
                if rem[j - 1] != sh[j - 1]:
                    continue
                g = r - sh[j - 1]
                assert g > 0
                a *= (1 - q**g * t ** (j - i - 1)) * (
                    1 - q ** (g - 1) * t ** (j - i + 1)
                )
                b *= (1 - q**g * t ** (j - i)) * (1 - q ** (g - 1) * t ** (j - i))
            a *= (1 - q**r * t ** (length - i)) * (
                t**i - q ** (r - 1) * v * t ** (d + 1)
            )
            b *= (1 - q ** (r - 1) * t ** (length - i + 1)) * (t**i - q**r * v * t**d)
        e = sum(sh) % 2
        for i in range(1, (e + d) // 2 + 1):
            a *= t ** (1 + e) - q * v * t ** (2 * i - 2)
            b *= t**e - v * t ** (2 * i)
        out.append((tuple(x for x in rem if x), d, reduce(a, b)))
    return out


def response(sh, r):
    a, b = r
    assert a[0]
    val = reduce(b[0] * a[1] * t, b[1] * a[0] * (q - t))
    d = sum(sh)
    pairs = reduce(t * t * (v - t ** (d % 2)), v * (t * t - 1))
    odds = []
    if d % 2:
        odds.append((t, v))
    for j in range(1, 1 + max(sh, default=0)):
        m = sum(h >= j for h in sh)
        p = m - m % 2
        pairs = plus(pairs, reduce(q**j * t * t * (t**p - 1), t**p * (t * t - 1)))
        if m % 2:
            odds.append((q**j, t ** (m - 1)))
    extra = plus(val, pairs, -1)
    if not odds:
        assert not extra[0], sh
    if len(odds) == 2:
        (a0, a1), (b0, b1) = odds
        x = a0 * b1
        y = b0 * a1
        den = t * (1 - q) * (x + y)
        pred = reduce(y * den - (t * y - q * x) * (y - t * x), den * a1 * b1)
        assert not plus(pred, extra, -1)[0], sh
        if d % 2:
            assert not a[0] % (x + y), (sh, a)
    if not d % 2:
        assert all(not p or p.degrees()[-1] == 0 for p in extra), sh
    return tuple(map(str, odds)), extra


def run(n):
    mats = {(): (one, zero)}
    vals = {}
    conv = {}
    observations = {}
    for d in range(2, 2 * n + 3, 2):
        build(d, n, mats, conv)
    for d in range(n + 1):
        rows = {}
        diag = {}
        table = {}
        for sh in shapes(d):
            mm = top(sh)
            diag[sh] = mm.pop(sh, zero)
            rows[sh] = mm
            table[sh] = kernel(sh, mats)
        h = sha256()
        counts = Counter()
        repeated = 0
        for sh in rows:
            z = extend(d, rows, diag, sh, table)
            for rem, j, w in pieri(sh):
                for i, c in enumerate(vals[rem]):
                    z[i] = plus(z[i], mul(shift(c, j), w), -1)
            z = [reduce(*c) for c in z]
            vals[sh] = z
            key, r = response(sh, z)
            if key in observations:
                assert not plus(observations[key], r, -1)[0], sh
                repeated += 1
            observations[key] = r
            counts[len(key), int(r[1].degrees()[-1])] += 1
            examples = {(3,): 2, (3, 1, 1): 4, (3, 2, 2, 1, 1): 6}
            if sh in examples:
                assert len(key) == 4 and r[1].degrees()[-1] == examples[sh]
            h.update(f"{sh} {z} {r}\n".encode())
        print(d, sorted(counts.items()), repeated, h.hexdigest(), flush=True)
    return vals


def check_fixed(vals, limit):
    """Compare both rational moments against the virtual Ward system."""
    mats = {(): (one, zero)}
    digest = sha256()
    count = 0
    for d in range(1, limit + 1):
        rows, diag = make(mats, d, d)
        if d % 2:
            continue
        for shape in rows:
            tail = tuple(r - 1 for r in shape if r > 1)
            if tail not in vals:
                continue
            measured = eigen(mats, rows, diag, shape)
            m = len(shape)
            column = prod((T - Q * T ** (2 * j) for j in range(m // 2)), start=one)
            common = T**d * phi(d // 2) * leading(shape)
            for (a, b), value in zip(vals[tail], measured):
                a = a.compose(Q, T, T**m)
                b = b.compose(Q, T, T**m)
                assert b and a * column * common == b * phi(m // 2) * value, (
                    shape,
                    a,
                    b,
                )
            count += 1
            digest.update(f"{shape} {measured}\n".encode())
    print("Ward", limit, count, digest.hexdigest())


if __name__ == "__main__":
    data = run(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
    check_fixed(data, int(sys.argv[2]) if len(sys.argv) > 2 else 8)
