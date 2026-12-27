"""Independent check in the rank variable using row Pieri products and stable recursion."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "parent"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pencil import Projection, plus, trim
from determinant import Determinant
from flint import fmpq as Q

from flint import fmpq_poly as P
from hashlib import sha256
from math import prod
from functools import cache
from collections import defaultdict


@cache
def part(n, k=None):
    if k is None:
        k = n
    if not n:
        return ((),)
    return tuple((h,) + a for h in range(1, min(n, k) + 1) for a in part(n - h, h))


def pair(a):
    return tuple(h for h in a for _ in range(2))


class Quad(Projection):
    def __init__(self, q=Q(2, 3), t=Q(2, 7)):
        super().__init__(q, t)
        self.det = Determinant(q, t)

    @cache
    def ordered(self, a):
        return tuple(sorted(a))

    def adj(self, row, k, sign):
        dst = defaultdict(int)
        plus(dst, self.power(self.power(row, k), k), Q(1, 2))
        plus(dst, self.power(row, 2 * k), Q(sign, 2))
        return trim(dst)

    def test(self, n):
        """Terms at degree n before multiplication by the scalar factors."""
        q, t = self.q, self.t
        X, Y = defaultdict(Q), defaultdict(Q)
        width = 2 * n + 4
        for sgn in [-1, 1]:
            w = {}
            for a in part(2 * n) if sgn == 1 else map(pair, part(n)):
                f = (
                    self.norm_factor(a) * self.stable(a)
                    if sgn == 1
                    else self.norm_factor(a, True)
                )
                w[(a + (0,) * (width - len(a)), 0)] = f
            m = self.adj(self.adj(w, 1, sgn), 1, sgn)
            b = self.adj(w, 2, sgn)
            for f, i in m.keys() | b.keys():
                a = tuple(h for h in f if h)
                paired, extra = self.det.split(a)
                if sgn == 1 and extra:
                    continue
                c = (
                    self.stable(a)
                    if sgn == -1
                    else -self.norm_factor(a, True) / self.norm_factor(a)
                )
                for selected, d in self.det.normalized(extra):
                    shape = self.ordered(paired + selected)
                    X[shape] += m.get((f, i), 0) * c * d * ((1 - t) / (1 - q)) ** 2
                    Y[shape] += b.get((f, i), 0) * c * d * (1 - t * t) / (1 - q * q)
        A = trim({k: X[k] + Y[k] for k in X.keys() | Y.keys()})
        C = trim({k: X[k] - Y[k] for k in X.keys() | Y.keys()})
        return A, C

    def clear(self, terms):
        """Numerator as a polynomial in T squared, without interpolation."""
        r = self.q / self.t
        entries = sorted({x for key in terms for x in key})
        den = prod((P([1, -r * x]) for x in entries), start=P(1))
        result = P()
        for key, c in terms.items():
            assert len(set(key)) == len(key)
            rem = den
            for x in key:
                rem, z = divmod(rem, P([1, -r * x]))
                assert not z
                rem *= P([1, -x])
            result += c * rem
        assert result.degree() <= len(entries)
        return result, len(entries)

    def use(self, nmax):
        q, t = self.q, self.t
        C1, A1, A2 = {}, {}, {}
        digest = sha256()
        for n in range(nmax + 1):
            A, C = self.test(n)

            def row(multiplier):
                v = multiplier * t / q
                terms = defaultdict(Q)
                for series, factor in [(A, 1), (C1, -(1 + v)), (A2, v)]:
                    for k, c in series.items():
                        terms[k] += factor * c
                return trim(terms)

            terms = row(1)
            assert all(len(k) in (n, n + 1, n + 2) for k in terms)
            ok, d = self.clear(terms)
            assert not ok
            bad, _ = self.clear(row(2))
            assert bool(bad) == (n >= 2)
            digest.update(str((sorted(terms.items()), bad)).encode())
            print(n, len(A), len(C), len(terms), d, bad.degree())
            C1, A1, A2 = C, A, A1
        print(q, t, digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("power A C terms degree_bound control_degree")
    Quad(Q(1, 2), Q(1, 3)).use(11)
    Quad(Q(2, 3), Q(3, 7)).use(10)
