"""Lower terms, down to the last two residues. All variables are independent."""

from itertools import product, combinations
from functools import cache
from math import prod

from algebra import (
    C,
    F,
    a,
    b,
    c,
    e,
    h,
    u,
    t,
    q,
    r,
    D,
    H,
    R,
    num,
    exact,
    mx,
    zero,
    one,
    t0,
    a0,
    b0,
    c0,
)
from alternating import combiner


@cache
def fused(parts, sg):
    # sg=+1 upwards
    blocks = [tuple(x * t ** (sg * i) for i in range(n)) for x, n in parts]
    loc = [i for i, h in enumerate(blocks) for _ in h]
    X = sum(blocks, ())

    @cache
    def cross(i, j):
        return H(X[i], X[j]) if sg == 1 else H(X[j], X[i])

    @cache
    def g(*mu):
        out = F(0)
        for row in product(*(combinations(range(len(mu)), len(y)) for y in blocks)):
            m = sum(row, ())
            if tuple(m.count(i) for i in range(len(mu))) != mu:
                continue
            out += prod(
                cross(i, j)
                for i in range(4)
                for j in range(4)
                if loc[i] != loc[j] and m[i] > m[j]
            )
        return out

    return combiner(g, -sg)


def es(x, y, sg):
    if sg == 1:
        return e / (x - t * y)
    return -e / t / (x - y / t)


def odd(a, b, finite=False):
    v = es(a, b, 1) + es(a, b, -1)
    if not finite:
        return v
    y = a / b
    f = (y - r) * (y - t) / ((1 - q) * (y * y - 1))
    # content 1/a,1/b selection 1/a weight rho(a/b)
    return v * (R(a) * f + R(b) * (1 - f))


def topF():
    G = fused(((c, 2), (a, 1), (b, 1)), 1) * odd(a, b, True)
    print("fused", mx(G))
    v = num(((2, 1), (2, 0), (0, 0), (1, 0)))
    print("num", mx(v))
    den = (
        (t * c - c / t)
        * e
        * D(t * c, a)
        * D(t * c, b)
        * (c - 1)
        * (a - r)
        * (b - r)
        * (D(c, a) * D(c, b) * D(a, b)) ** 2
    )
    f = (v / den - G) / (u * H(a, c) * H(b, c))
    print("transport", mx(f), flush=True)
    assert f.n.degrees()[5] <= f.d.degrees()[5] == 6
    d = f.d
    for v in (a0, b0):
        for factor in (t0**2 * c0 - v, t0 * c0 - v, c0 - t0 * v):
            d = exact(d, factor)
    assert d.degrees()[5] == 0
    return f


def polys(p, j):
    k = [{} for _ in range(p.degrees()[j] + 1)]
    for m, v in p.terms():
        k[m[j]][m[:j] + (0,) + m[j + 1 :]] = v
    return [C.from_dict(w) for w in k]


def sp(y, x, j=5):
    # substitute monomial x in variable j
    def sub(p):
        if x.d == one:
            return F(p.compose(*(x.n if i == j else v for i, v in enumerate(C.gens()))))
        degree = p.degrees()[j]
        g = zero
        for k, v in enumerate(polys(p, j)):
            g += v * x.n**k * x.d ** (degree - k)
        return F(g, x.d**degree)

    return sub(y.n) / sub(y.d)


def limit(f):
    i = f.d.degrees()[5]
    assert f.n.degrees()[5] == i
    return F(polys(f.n, 5)[i], polys(f.d, 5)[i])


def res(f, x):
    # c=x, extract dc/c
    dn = f.d.derivative(5)
    return sp(F(f.n, dn, False), x) / x


def trip(x, y, sg):
    F0 = fused(((x, 3), (y, 1)), sg)
    if sg == 1:
        return F0 * R(x) * odd(t**2 * x, y, True) / H(t**2 * x, y)
    return F0 * R(x) * R(y) * odd(x / t**2, y) / H(y, x / t**2)


def kfun(y, z, kp, km):
    return kp * es(z, y, 1) + km * es(z, y, -1)


def linearpart(f, kp, km):
    # Here c is the lower end of the pair. The residue variable in the text is t^2 c.
    v0 = res(f, a / t**2) / h
    v1 = res(f, a / t) / h
    v3 = res(f, a * t) / h
    assert not v1 + kfun(b, a, kp, km)
    print("v", mx(v0), mx(v1), mx(v3))
    d0 = (kfun(b, a / t**2, kp, km) - trip(a, b, -1)) / t - v0
    d3 = t * trip(a, b, 1) - v3
    g = d3 + t * u * R(a) * H(b, a) / H(a * t**2, b) * sp(d0, a * t**2, 3)
    g /= H(b, a) * (H(b, a * t**2) - u * R(b) * H(a, b))
    print("three in one column", mx(g))
    assert g.n.degrees()[4] < 2
    assert g.d.degrees()[4] == 2
    assert exact(g.d, (t0 * a0 - b0) * (t0 * b0 - a0)).degrees()[4] == 0
    j = F(g.n, g.d.derivative(4))
    pplus = sp(j, t * a, 4) / e
    pminus = -t * sp(j, a / t, 4) / e
    assert all(v.n.degrees()[4] == v.d.degrees()[4] == 0 for v in (pplus, pminus))
    assert g == pplus * es(b, a, 1) + pminus * es(b, a, -1)
    val = (limit(f) / r - sp(f, F(0))) / h
    print("endpoint difference", mx(val))
    return pplus, pminus, val


def pairs(kp, km):
    def norm(x, y):
        return H(x, y) * H(y, x)

    va = fused(((a, 2), (b, 2)), 1) / u**2 / norm(a, b) ** 2
    vb = fused(((a, 2), (b, 2)), -1)
    vm = sp(
        sp(((km + km.flip()) - vb * R(a) * R(b) / norm(a, b)) / norm(a, b), a / t, 3),
        b / t,
        4,
    )
    vp = sp(sp(kp, a / t, 3), b / t**2, 4) / (
        u * R(b / t**2) * H(b, a / t) * H(a / t, b / t**2)
    )
    print("pp mp mm", mx(va), mx(vp), mx(vm))
    assert not (vm + va - vp - vp.flip())

    assert sp(vp, a, 4) == 0
    return va, vp


def residue_y(F0, x):
    return sp(F(F0.n, F0.d.derivative(4), False), x, 4)


def splitpair(va, vp):
    # Determine both partial fractions by residues and check the entire functions.
    h1, h2, h3 = q, 1 / r, 1 / t**2
    w = [residue_y(va, a * m) / (a * m - a) for m in [h1, h2, h3]]
    assert all(not any(v.d.degrees()[3:] + v.n.degrees()[3:]) for v in w)
    A = sum(v * (b - a) / (b - a * m) for m, v in zip([h1, h2, h3], w))
    assert va == A + A.flip()
    B = vp - A.flip()
    y = [residue_y(B, a * m) / (a * m - a) for m in [1 / q, r, t * t]]
    assert B == sum(v * (b - a) / (b - a * m) for m, v in zip([1 / q, r, t * t], y))
    assert all(v.n.degrees()[4] == v.d.degrees()[4] == 0 for v in y)
    for z in y:
        den = exact(z.d, z.d.gcd(q.n - a0))
        assert not any(den.degrees()[3:])
    print("A B", mx(A), mx(B))
    return w, y


def checkfinal(va, vp, pp, pm, v):
    W, Y = splitpair(va, vp)
    m = sum(w * (1 / i - 1 / r) for w, i in zip(W, [q, 1 / r, 1 / t**2])) / h
    z = sp(sum(y * (1 / i - 1 / r) for y, i in zip(Y, [1 / q, r, t**2])) / h, t * a, 3)
    print("h terms", mx(m), mx(z))

    def c1(a, b, z):
        return (H(a, b) - u * R(a) * H(b, a)) * (
            m * u * R(b) * es(a, b, 1) + z * es(a, b, -1)
        )

    v1 = c1(b, a, z)
    assert v == v1 + v1.flip()
    assert pp == u * R(a) * sp(sp(vp, t**3 * a, 3), t**2 * a, 4)
    h4 = fused(((a, 4),), 1) / u**2 + H(1, t**2) * W[2] * (1 - t**2) / h
    assert not h4
    c4 = fused(((a, 4),), -1) * R(a) * R(t**2 * a)
    assert pm == c4 + H(t**3, 1) * sp(Y[2], t * a, 3) * (1 - 1 / t**2) / h
    print("all terminal identities proved", flush=True)


def regularity(kp, km, pp, pm, f):
    """Exclude poles on tied heights before the terminal partial fractions."""

    def check(z, factors):
        quotient = exact(z.d, z.d.gcd(prod(factors)))
        assert not any(quotient.degrees()[3:]), quotient

    rank = [q.n - t0 * a0, q.n - t0 * b0]
    pair = [a0 - b0, t0 * b0 - a0, t0 * a0 - b0, t0**2 * b0 - a0, t0**2 * a0 - b0]
    for y in (kp, km):
        check(y, rank + pair)
    for y in (pp, pm):
        check(y, [q.n - t0 * a0, q.n - t0**3 * a0])
    poles = [m for v in [a0, b0] for m in [t0**2 * c0 - v, t0 * c0 - v, c0 - t0 * v]]
    check(f, rank + pair * 2 + poles)
    for sg in (1, -1):
        z = fused(((a, 2), (b, 2)), sg) / (H(a, b) * H(b, a))
        check(z, pair)
        v = fused(((a, 3), (b, 1)), sg) / (
            H(t**2 * a, b) if sg == 1 else H(t**2 * b, a)
        )
        check(v, pair + [t0**3 * a0 - b0, t0**3 * b0 - a0])
    print("regularity at the column lattice proved")
