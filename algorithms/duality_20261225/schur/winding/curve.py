"""Polynomial identities for the two-division points of the Schur curve."""

from flint import fmpz_mpoly_ctx
from functools import cache


ring = fmpz_mpoly_ctx.get(["a", "b", "z", "e"])
one = ring.constant(1)


class Rat:
    """Exact fractions over Z[a,b,z,e]."""

    __slots__ = "a", "b"

    def __init__(self, x, y=one, *, raw=False):
        if isinstance(x, int):
            x = ring.constant(x)
        if isinstance(y, int):
            y = ring.constant(y)
        assert y
        if not raw and not y.is_one():
            g = x.gcd(y)
            if y.leading_coefficient() < 0:
                g = -g
            if not g.is_one():
                x = x / g
                y = y / g
        self.a, self.b = x, y

    def __bool__(self):
        return bool(self.a)

    def __eq__(self, other):
        if isinstance(other, int):
            return self.a == other * self.b
        return self.a * other.b == self.b * other.a

    def __add__(self, other):
        if isinstance(other, int):
            return Rat(self.a + self.b * other, self.b, raw=True)
        x, y = self.a, self.b
        v, w = other.a, other.b
        d = y.gcd(w)
        yy = y / d
        ww = w / d
        num = x * ww + v * yy
        g = num.gcd(d)
        return Rat(num / g, (y / g) * ww, raw=True)

    __radd__ = __add__

    def __neg__(self):
        return Rat(-self.a, self.b, raw=True)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if isinstance(other, int):
            return Rat(self.a * other, self.b)
        x, y = self.a, self.b
        v, w = other.a, other.b
        d = x.gcd(w)
        e = y.gcd(v)
        return Rat((x / d) * (v / e), (y / e) * (w / d), raw=True)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, int):
            return Rat(self.a, self.b * other)
        return self * Rat(other.b, other.a, raw=True)

    def __rtruediv__(self, other):
        return Rat(other * self.b, self.a)

    def __pow__(self, n):
        return (
            Rat(self.a**n, self.b**n, raw=True)
            if n >= 0
            else Rat(self.b ** (-n), self.a ** (-n), raw=True)
        )

    def __str__(self):
        return f"{self.a} / ({self.b})"


def elliptic(a, b, z, e):
    """At (X,Y)=(0,1), a*b*Y^2=(X+a)(X+b)(X+1)."""
    h, k = a, b
    D = a * b
    m = h + k + 1
    linear = h * k + h + k
    p = (0, a**0, z)
    roots = [None, (-h, 0, 0), (-k, 0, 0), (-(a**0), 0, 0)]

    def add(v, w):
        if v is None:
            return w
        if w is None:
            return v
        x, y, c = v
        u, r, f = w
        if x == u:
            assert y == r
            if not y:
                return None
            d = (3 * x * x + 2 * m * x + linear) / (2 * D * y)
        else:
            d = (r - y) / (u - x)
        t = D * d * d - m - x - u
        return t, d * (x - t) - y, c + f + d

    @cache
    def point(i, b0=0, j0=0):
        if b0 or j0:
            return add(point(i), roots[2 * b0 + j0])
        if i:
            return add(point(i - 1), p)

    A = point(2)[0]

    @cache
    def coef(i, b0, h, j):
        """Divided derivative of X from its differential equation."""
        if j == 0:
            return point(i, b0, h)[0]
        if j == 1:
            return 2 * point(i, b0, h)[1]
        n = j - 2

        def X(k):
            return coef(i, b0, h, k)

        return (
            6 * sum(X(k) * X(n - k) for k in range(n + 1))
            + 4 * m * X(n)
            + (2 * linear if n == 0 else 0)
        ) / (D * j * (j - 1))

    @cache
    def atom(key):
        """Centred L or 1/(X-X(2U)), in the scaled local coordinate."""
        kind, j, i, b0, h = key
        s = point(i, b0, h)
        if kind == "L":
            if s is None:
                assert j == 1
                return (m / 3 + e) / D
            if j == 0:
                return s[2]
            if j == 1:
                return (e - s[0]) / D
            return -coef(i, b0, h, j - 1) / (D * j)
        if s is None:
            assert j in [2, 4]
            return 1 / D if j == 2 else (A + m / 3) / (D * D)
        extra = int((i, b0, h) == (2, 0, 0))

        def X(k):
            return coef(i, b0, h, k + extra) - (A if k + extra == 0 else 0)

        if j == -extra:
            return 1 / X(0)
        assert j > -extra
        return -sum(
            X(k) * atom((kind, j - k, i, b0, h)) for k in range(1, j + extra + 1)
        ) / X(0)

    return atom
