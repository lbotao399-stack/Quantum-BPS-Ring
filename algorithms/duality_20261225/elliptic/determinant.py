"""Orthogonal Macdonald moments. Stable, first derivative, and full rank."""

from functools import cache
from itertools import combinations
from math import prod

from flint import fmpq as Q, fmpq_mat


def heights(shape, d):
    assert d >= max(shape, default=0)
    return tuple(sum(i > j for i in shape) for j in range(d))


def vandermonde(entries):
    return prod((a - b for a, b in combinations(entries, 2)), start=Q(1))


class Determinant:
    def __init__(self, q, t):
        self.q, self.t = Q(q), Q(t)
        self.r = self.q / self.t

    def izergin(self, left, right):
        """Laplace expansion at forced entries, ordinary determinant elsewhere."""
        if not left:
            return Q(1)

        def g(x, y):
            return (x - self.t * y) * (x - self.q * y)

        for x in left:
            for y in right:
                if not g(x, y):
                    a = tuple(z for z in left if z != x)
                    b = tuple(z for z in right if z != y)
                    c = prod(g(x, z) / (y - z) for z in b) * prod(
                        g(z, y) / (x - z) for z in a
                    )
                    return c * self.izergin(a, b) if c else Q(0)
        mat = fmpq_mat([[1 / g(x, y) for y in right] for x in left])
        return (
            mat.det()
            * prod(g(x, y) for x in left for y in right)
            / (vandermonde(left) * vandermonde(right))
        )

    def weights(self, entries):
        assert len(entries) % 2 == 0 and len(set(entries)) == len(entries)
        t = self.t
        for left in combinations(entries, len(entries) // 2):
            right = tuple(y for y in entries if y not in left)
            c = prod(
                (
                    (x - t * y) * (y - t * x)
                    for part in (left, right)
                    for x, y in combinations(part, 2)
                ),
                start=Q(1),
            )
            c *= prod(
                (y - self.r * x) * (y - t * x) / (y - x) for x in left for y in right
            )
            if c:
                yield left, right, c * self.izergin(left, right)

    @cache
    def phi(self, entries, z):
        if len(entries) % 2:
            return Q(0)
        t, q = self.t, self.q
        m = len(entries) // 2
        num = Q(0)
        for left, right, c in self.weights(entries):
            num += (
                c
                * prod(1 - z * x for x in left)
                * prod(1 - self.r * z * y for y in right)
            )
        return (
            num
            / (-q * q * t**3) ** (m * (m - 1) // 2)
            / prod((x - t * y) * (x - y / t) for x, y in combinations(entries, 2))
        )

    def stable(self, shape, d):
        """Equation (5) with exactly d columns including padding."""
        assert d % 2 == 0 and d >= sum(shape)
        if sum(shape) % 2:
            return Q(0)
        t, q = self.t, self.q
        col = heights(shape, d)
        start = tuple(q ** (d - i - 1) for i in range(d))
        even, odd = [], []
        v = t ** (sum(shape) // 2)
        for u, h in zip(start, col):
            for j in range(h // 2):
                v *= (1 - self.r * u * t ** (2 * j)) / (1 - u * t ** (2 * j + 2))
            if h % 2:
                v *= 1 - self.r * u * t ** (h - 1)
            (odd if h % 2 else even).append(u * t**h)
        for i, j in combinations(range(d), 2):
            for k in range((col[i] - col[j]) // 2):
                a = q ** (j - i) * t ** (2 * k + 2)
                v *= (1 - a) * (1 - a / t) / ((1 - a / q) * (1 - self.r * a))
        return (
            v * self.phi(tuple(even), 1) * self.phi(tuple(odd), 0) / self.phi(start, 1)
        )

    @cache
    def split(self, shape):
        q, t = self.q, self.t
        paired = []
        extra = []
        for j, h in enumerate(heights(shape, max(shape, default=0))):
            paired.extend(q**j * t ** (-2 * i) for i in range(h // 2))
            if h % 2:
                extra.append(q**j * t ** (1 - h))
        return tuple(paired), tuple(extra)

    @cache
    def normalized(self, entries):
        weights = [(left, c) for left, _, c in self.weights(entries) if c]
        total = sum(c for _, c in weights)
        assert total, entries
        return [(left, c / total) for left, c in weights]

    def derivative(self, shape):
        """Coefficient of T**2 divided by the stable moment."""
        paired, extra = self.split(shape)
        return (self.r - 1) * (
            sum(paired) + sum(c * sum(left) for left, c in self.normalized(extra))
        )

    def rank(self, shape, T):
        """Equation (16) at generic arguments, divided by the stable value."""
        paired, extra = self.split(shape)

        def ratio(values):
            return prod(
                ((1 - T * T * x) / (1 - self.r * T * T * x) for x in values), start=Q(1)
            )

        return ratio(paired) * sum(
            c * ratio(left) for left, c in self.normalized(extra)
        )
