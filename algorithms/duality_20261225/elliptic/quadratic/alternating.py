"""Compare the coefficients after clearing denominators and alternating."""

from collections import defaultdict
from itertools import permutations, combinations, product
from functools import cache
from math import prod

from algebra import F, a0, b0, c0, w0, q0, t0, zero, one, exact, q, t, u, r, mx
from candidate import C0, scale, numdata

variables = (a0, b0, c0, w0)
pairs = list(combinations(range(4), 2))


def sign(x):
    # Sort in decreasing order for the alternating basis.
    return (-1) ** sum(a < b for a, b in combinations(x, 2))


def dec(a):
    return all(x > y for x, y in zip(a, a[1:]))


def split4(x):
    t = defaultdict(dict)
    for mon, c in x.terms():
        t[mon[3:]][mon[:3]] = c
    return {k: C0.from_dict(w) for k, w in t.items()}


def freq(y):
    return sum(len(x) for x in y.values())


def sig(x):
    return 0 if len(set(x)) < len(x) else sign(x)


def split3n():
    out = defaultdict(lambda: C0.constant(0))
    for (_, i, *p), v in numdata().items():
        for perm in set(permutations(p)):
            ks = tuple(a + b for a, b in zip(perm, (2, 1, 0)))
            if d := sig(ks):
                out[(i,) + tuple(sorted(ks, reverse=True))] += d * v
    return {k: v for k, v in out.items() if v}


def lhs():
    # multiply the antisymmetric triplet by the three cubics, then alternate the fourth
    left = split3n()
    print("triplet", len(left), freq(left))
    q, t, u = C0.gens()
    ans = defaultdict(lambda: C0.constant(0))
    for m in [1, -1]:
        if m == 1:
            G = (a0 - q0 * b0) * (q0 * a0 - t0 * b0) * (t0 * a0 - b0)
            M = [-q, t]
        else:
            G = (q0 * a0 - b0) * (t0 * a0 - q0 * b0) * (a0 - t0 * b0)
            M = [t * u, -t * u]
        c = {k[1]: v for k, v in split4(G).items()}
        # apply G simultaneously to the three columns of each determinant
        work = defaultdict(lambda: C0.constant(0))
        for (i, j, k, last), v in left.items():
            for a, b, z in product(range(4), repeat=3):
                vals = (j + a, k + b, last + z)
                s = sig(vals)
                if s:
                    new = (i + 9 - a - b - z,) + tuple(sorted(vals, reverse=True))
                    work[new] += s * c[a] * c[b] * c[z] * v
        for (i, j, k, last), v in work.items():
            for b in [0, 1]:
                vals = (i + b, j, k, last)
                s = sig(vals)
                if s:
                    ans[tuple(sorted(vals, reverse=True))] += s * M[b] * v
    print("lhs", len(ans), freq(ans))
    return {k: v for k, v in ans.items() if v}, q**3 * t**4 * scale(q, t, u)


def factors(x, y):
    g = (x - q0 * y) * (q0 * x - t0 * y) * (t0 * x - y)
    z = q0 * (x - y) * (x - t0 * y) * (t0 * x - y)
    return g, z


@cache
def gshape(mu):
    # q^6 t^6 D*Delta*g_mu
    f = [j for j, h in enumerate(mu) for i in range(h)]
    S = zero
    for pos in set(permutations(f)):
        c = one
        for i, j in pairs:
            x, y = variables[i], variables[j]
            if pos[i] == pos[j]:
                c *= factors(x, y)[1]
            elif pos[i] > pos[j]:
                c *= factors(x, y)[0]
            else:
                c *= -factors(y, x)[0]
        S += c
    return S


def combiner(g, sg):
    v = (1 - t) / (1 - q)
    j = (1 - t * t) / (1 - q * q)
    c4 = (1 - t**4) / (1 - q**4)
    p14 = g(1, 1, 1, 1) / v**4
    pp2 = (2 * g(2, 1, 1) - g(1, 1, 1, 1)) / (v * v * j)
    p22 = (4 * g(2, 2) - 4 * g(2, 1, 1) + g(1, 1, 1, 1)) / (j * j)
    p4 = (4 * g(4) - 4 * g(3, 1) - 2 * g(2, 2) + 4 * g(2, 1, 1) - g(1, 1, 1, 1)) / c4
    return v**2 * (p14 + 2 * sg * pp2 + p22) / 4 * (1 - u) * (1 - u / r) + j * (
        p22 + sg * p4
    ) / 2 * (1 + u) * (1 + u / r)


def multiplier(sg):
    delta = prod(x - y for x, y in combinations(variables, 2))

    @cache
    def g(*mu):
        return F(exact(gshape(mu if sg == -1 else mu[::-1]), delta))

    z = combiner(g, sg)
    print("shuffle", sg, mx(z))
    assert not any(z.d.degrees()[3:])
    q, t, _ = C0.gens()
    return split4(z.n), z.d.project_to_context(C0) * (q * t) ** 6


def phi(sg):
    # Delta * D * Phi * rank denominator, with product R at +
    def G(x, y):
        return (x - t0 * y) * (x - q0 * y)

    S = zero
    for A in combinations(variables, 2):
        B = tuple(x for x in variables if x not in A)
        x, y = A
        z, v = B
        c = G(x, v) * G(y, z) - G(x, z) * G(y, v)
        c *= (x - t0 * y) * (y - t0 * x) * (z - t0 * v) * (v - t0 * z)
        c *= prod((t0 * b - q0 * a) * (b - t0 * a) for a in A for b in B)
        c *= prod(t0 * a - q0 if sg == -1 else t0 * (a - 1) for a in A)
        c *= prod(b - 1 for b in B)
        S += sign(tuple(variables.index(z) for z in A + B)) * c
    q, t, u = C0.gens()
    return split4(S), -q * q * t**11


def rhs(sg):
    g, gd = multiplier(sg)
    a, ad = phi(sg)
    w = defaultdict(lambda: C0.constant(0))
    for x, f in g.items():
        for y, v in a.items():
            z = (x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3])
            if dec(z):
                w[z] += f * v
    print("rhs", sg, len(w), freq(w))
    return {x: y for x, y in w.items() if y}, gd * ad


def top():
    x, dx = lhs()
    y, dy = rhs(-1)
    z, dz = rhs(1)
    assert dx and dy and dy == dz
    for k in x.keys() | y.keys() | z.keys():
        v = x.get(k, 0) * dy - dx * (y.get(k, 0) - C0.gens()[2] ** 2 * z.get(k, 0))
        assert not v, (k, len(v))
    print(
        "four-variable identity proved", len(x.keys() | y.keys() | z.keys()), flush=True
    )
