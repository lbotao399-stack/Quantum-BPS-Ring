"""Verify the first normal coefficient by Macdonald eigenvectors and rank jets."""

from operator_moments import operator, shapes
from functools import cache
from math import prod
from flint import fmpz_mpoly_ctx
import sys
from hashlib import sha256

ctx = fmpz_mpoly_ctx.get(["q", "t"])
q, t = ctx.gens()
one = ctx.constant(1)
zero = ctx.constant(0)


def exact(v, u):
    assert u
    r, z = divmod(v, u)
    assert not z
    return r


def project(v):
    terms = [{}, {}, {}]
    for (i, j, a), x in v.to_dict().items():
        terms[a][i, j] = x
    return tuple(ctx.from_dict(a) if a else zero for a in terms)


@cache
def factors(d, h):
    return t ** (d - h) * prod(
        (1 - t ** (2 * i) for i in range(1 + h // 2, 1 + d // 2)), start=one
    )


@cache
def leading(shape, dual=False):
    return prod(
        (
            1
            - q ** (r - j - 1 + int(dual))
            * t ** (1 - int(dual) + sum(i > j for i in shape[k + 1 :]))
            for k, r in enumerate(shape)
            for j in range(r)
        ),
        start=one,
    )


def make(mats, d, top):
    """Ward recursion modulo T**3. Odd rows store only the T coefficient."""
    rows = {}
    vals = {}
    for shape in shapes(d, top):
        allv = operator(shape, True)
        mat = {b: project(v) for b, v in allv.items()}
        u, w, v = mat.pop(shape)
        assert u and not w
        val0 = zero
        val2 = zero
        row = {}
        sub = {}
        for b, (a, c, e) in mat.items():
            h = sum(b)
            assert (h, b) < (d, shape)
            if h == d and a:
                row[b] = a
            if h % 2 == d % 2:
                assert not c
                lower, r = mats[b]
                r0 = a * lower
                r2 = e * lower + a * r if d % 2 == 0 else zero
            else:
                assert not a and not e
                if d % 2:
                    r0 = c * mats[b][0]
                    r2 = zero
                else:
                    r0 = zero
                    r2 = c * mats[b][0]
            p0, p2 = sub.get(h, (zero, zero))
            sub[h] = p0 + r0, p2 + r2
        for h, (p0, p2) in sub.items():
            f = factors(d, h)
            val0 += p0 * f
            val2 += p2 * f
        val0 = exact(-val0, u)
        if not d % 2:
            val2 = exact(-val2 - v * val0, u)
        mats[shape] = val0, val2
        rows[shape] = row
        vals[shape] = u
    return rows, vals


def eigen(mats, rows, vals, shape):
    """Accumulate moments of the integral form during triangular elimination."""
    leading_coeff = leading(shape)
    residual = {}
    av0 = zero
    av2 = zero
    for b in reversed(rows):
        if b == shape:
            v = leading_coeff
        elif residual.get(b):
            v = exact(residual[b], vals[shape] - vals[b])
        else:
            continue
        for c, a in rows[b].items():
            residual[c] = residual.get(c, zero) + a * v
        av0 += v * mats[b][0]
        av2 += v * mats[b][1]
    return av0, av2


def content(i, j, d):
    return q**j * t ** (d - 2 * i)


def test(shape, v, w):
    """First derivative in T**2, with all content denominators cleared."""
    up, lo = shape[::2], shape[1::2]
    d = sum(shape)
    term = sum(content(i, j, d) for i, r in enumerate(lo) for j in range(r))
    extra = [
        content(i, j, d) for i, r in enumerate(up) for j in range((lo + (0,))[i], r)
    ]
    assert v
    if not extra:
        assert t ** (d + 1) * w == (q - t) * term * v, shape
        return True
    a, b = extra
    den = t * (1 - q) * (a + b)
    rho = (t * b - q * a) * (b - t * a)
    expect = (term + b) * den - rho
    assert t ** (d + 1) * w * den == (q - t) * v * expect, shape
    return False


def mul(A, B):
    a, b = A
    c, d = B
    return a * c, b * d


def plus(A, B):
    a, b = A
    c, d = B
    if not a:
        return B
    if not c:
        return A
    z = b.gcd(d)
    x = exact(b, z)
    y = exact(d, z)
    return a * y + c * x, x * d


def simple(A):
    a, b = A
    assert b
    z = a.gcd(b)
    return exact(a, z), exact(b, z)


def add(s, d):
    for i, v in enumerate(s + (0,)):
        if i and s[i - 1] == v:
            continue
        w = s[:i] + (v + 1,) + s[i + 1 :]
        z = q**v * t ** (d - i)
        c = one
        f = one
        for j, r in enumerate(s[:i]):
            b = q ** (r - 1) * t ** (d - j)
            c = c * (t * z - q * b) * (z - t * b)
            f = f * t * (z - q * b) * (z - b)
        yield w, z, (c, f)


def rm(s, d):
    for i, v in enumerate(s):
        if i + 1 < len(s) and s[i + 1] == v:
            continue
        w = s[:i] + ((v - 1,) if v > 1 else ()) + s[i + 1 :]
        yield w, next((x, r) for a, x, r in add(w, d) if a == s)


def one_odd(s, stable):
    """Compare weighted Pieri coefficients of p_1 and its adjoint."""
    d = sum(s)
    (a,) = [
        content(i, v - 1, d) for i, v in enumerate(s[::2]) if v != (s[1::2] + (0,))[i]
    ]
    left = right = (zero, one)
    for b, y, u in add(s, d):
        k = y - q * a, y + a
        z = mul(u, (leading(s), leading(b)))
        val = mul(mul(z, k), (stable[b], one))
        left = plus(left, simple(val))
    for b, (y, u) in rm(s, d):
        k = t * y - q * a, t * y + a
        z = mul(u, (leading(s, True), leading(b, True)))
        val = mul(mul(z, k), (stable[b] * factors(d + 1, d - 1), one))
        right = plus(right, simple(val))
    assert left[0] * right[1] == left[1] * right[0], s


def verify(mats, rows, vals, stable, d):
    counts = [0, 0, 0]
    digest = sha256()
    assert len({str(x) for x in vals.values()}) == len(vals)
    for shape in rows:
        if sum(shape[::2]) - sum(shape[1::2]) > 2:
            continue
        v, w = eigen(mats, rows, vals, shape)
        stable[shape] = v
        digest.update(f"{shape} {v} {w}\n".encode())
        paired = test(shape, v, w)
        counts[0 if paired else 1] += 1
    for s in shapes(d - 1):
        if sum(s[::2]) - sum(s[1::2]) == 1:
            one_odd(s, stable)
            counts[2] += 1
    print("passed", d, counts, digest.hexdigest(), flush=True)


def run(n):
    mats = {(): (one, zero)}
    stable = {(): one}
    for d in range(1, 2 * n + 1):
        rows, vals = make(mats, d, n + 1)
        if d % 2 == 0:
            verify(mats, rows, vals, stable, d)


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
