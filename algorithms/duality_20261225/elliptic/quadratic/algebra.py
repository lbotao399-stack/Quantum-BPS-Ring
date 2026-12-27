"""Rational functions used to check the four-column identity and its residues."""

from candidate import C0, numdata, scale
from flint import fmpz_mpoly_ctx
from itertools import permutations
from math import prod


C = fmpz_mpoly_ctx.get(("q", "t", "u", "a", "b", "c", "w"))
q0, t0, u0, a0, b0, c0, w0 = C.gens()
zero, one = C.constant(0), C.constant(1)


def exact(x, y):
    if y == 1:
        return x
    z, r = divmod(x, y)
    assert not r
    return z


class F:
    def __init__(self, n, d=1, gcd=True):
        if isinstance(n, int):
            n = C.constant(n)
        if isinstance(d, int):
            d = C.constant(d)
        assert d
        if not n:
            d = one
        if d != 1 and gcd and n:
            g = n.gcd(d)
            if d.leading_coefficient() < 0:
                g = -g
            n, d = exact(n, g), exact(d, g)
        self.n, self.d = n, d

    def __repr__(self):
        return f"({self.n})/({self.d})"

    def __bool__(self):
        return bool(self.n)

    def __hash__(self):
        return hash((str(self.n), str(self.d)))

    def __eq__(self, b):
        if not isinstance(b, F):
            b = F(b)
        return self.n * b.d == self.d * b.n

    def __neg__(self):
        return F(-self.n, self.d, False)

    def __mul__(self, g):
        if not isinstance(g, F):
            g = F(g)
        return F(self.n * g.n, self.d * g.d)

    __rmul__ = __mul__

    def __truediv__(self, g):
        if not isinstance(g, F):
            g = F(g)
        return F(self.n * g.d, self.d * g.n)

    def __rtruediv__(self, g):
        return F(g) * F(self.d, self.n)

    def __add__(self, g):
        if not isinstance(g, F):
            g = F(g)
        if not self:
            return g
        if not g:
            return self
        if self.d == g.d:
            return F(self.n + g.n, self.d)
        a = self.d.gcd(g.d)
        b = exact(self.d, a)
        c = exact(g.d, a)
        return F(self.n * c + g.n * b, self.d * c)

    __radd__ = __add__

    def __sub__(self, g):
        return self + (-g)

    def __rsub__(self, g):
        return g + (-self)

    def __pow__(self, n):
        if n < 0:
            return F(self.d ** (-n), self.n ** (-n), False)
        return F(self.n**n, self.d**n, False)

    def compose(self, *args):
        return F(self.n.compose(*args), self.d.compose(*args))

    def flip(self):
        return self.compose(q0, t0, u0, b0, a0, c0, w0)


def mx(f):
    return str(len(f.n)) + "/" + str(len(f.d))


q, t, u, a, b, c, w = map(F, C.gens())
r = q / t
h = (1 - t / q) * (1 - q) / (t - 1)
e = (1 - q) / (t - 1)


def H(x, y):
    return (y - x / q) * (y - r * x) / ((y - x) * (y - x / t))


def R(x):
    return (x - 1) / (x - r)


def D(x, y):
    return (x - t * y) * (x - y / t)


def num(args):
    # args list of (monomial index, t power). Set Z=1.
    dat = {}
    for (_, j, *row), val in numdata().items():
        for tail in set(permutations(row)):
            p = [0] * 4
            power = 0
            for i, (k, n) in zip((j,) + tail, args):
                p[k] += i
                power += n * i
            dat[tuple(p), power] = dat.get((tuple(p), power), 0) + val
    d = -min(0, min(power for _, power in dat))
    dim = C0.gens()[1]
    pol = {}
    for (p, power), val in dat.items():
        pol[p] = pol.get(p, 0) + val * dim ** (power + d)
    out = sum(
        v.project_to_context(C) * prod(x**i for x, i in zip((a0, b0, c0, w0), k))
        for k, v in pol.items()
    )
    return F(out, scale(q0, t0, u0) * t0**d)


def double_pole():
    """K(a,b;c) with the original pair a/t,a in the three arguments."""
    i = a / t
    n = num(((2, 0), (0, -1), (0, 0), (1, 0)))
    y = n / (
        D(c, i)
        * D(c, a)
        * D(c, b)
        * (i - r)
        * (a - r)
        * (b - r)
        * (D(i, b) * D(a, b) * (a - i / t)) ** 2
    )
    k = y / (a * h * e * H(b, i) * H(c, i) * u * R(i))
    assert k.n.degrees()[5] <= 1 and k.d.degrees()[5] == 2
    j = F(k.n, k.d.derivative(5))
    kp = j.compose(q0, t0, u0, a0, b0, t0 * b0, w0) / e
    v = j.n.degrees()[5]
    power = j.d.degrees()[5]
    assert max(v, power) <= 1

    def sub(f):
        z = f.compose(q0, t0, u0, a0, b0, zero, w0)
        return F(z) + b / t * F(f.derivative(5))

    km = -t * sub(j.n) / sub(j.d) / e
    assert k == kp * e / (c - t * b) - km * e / t / (c - b / t)
    print("double pole", mx(k), mx(kp), mx(km), flush=True)
    return kp, km
