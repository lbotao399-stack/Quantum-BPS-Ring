"""Test the five path factors against vertical strips at separated and coincident heights."""

from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import prod
from pathlib import Path
import sys

from flint import fmpq as Q

from algebra import F, H as formal_H, a as x, b as y, t as dim
from residues import fused

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "parent"))
from pencil import Projection


def partition(heights):
    return tuple(sum(h > j for h in heights) for j in range(max(heights)))


def vertical(p, lower, higher, sg, u):
    """Matrix element using only the elementary strip rule in row coordinates."""
    lo = partition(lower)
    hi = partition(higher)
    n = len(hi)
    lo = lo + (0,) * (n - len(lo))

    @cache
    def strip(v, degrees):
        if not degrees:
            return int(v == hi)
        active = [i for i in range(n) if v[i] < hi[i]]
        s = Q(0)
        for positions in combinations(active, degrees[0]):
            top = tuple(r + int(i in positions) for i, r in enumerate(v))
            if all(x >= y for x, y in zip(top, top[1:])):
                s += p.pieri(top, v) * strip(top, degrees[1:])
        return s

    def m(*degrees):
        return strip(lo, degrees)

    # sg=1 moves upward with e2. The reverse uses h2.
    square = m(2, 2) if sg == 1 else m(1, 1, 1, 1) - 2 * m(2, 1, 1) + m(2, 2)
    second = m(2, 2) - 2 * m(3, 1) + 2 * m(4)
    if sg == -1:
        second = m(1, 1, 1, 1) - 4 * m(2, 1, 1) + 4 * m(2, 2) - second
    t, q = p.t, p.q
    v = ((1 - t) / (1 - q)) ** 2 * (1 - u) * (1 - t * u / q) * square
    v += (1 - t * t) / (1 - q * q) * (1 + u) * (1 + t * u / q) * second
    return v if sg == 1 else v * p.norm_factor(lo) / p.norm_factor(hi)


@cache
def normalized(profile, sg):
    z = fused(tuple(zip((x, y), profile)), sg)
    if profile == (2, 2):
        return z / (formal_H(x, y) * formal_H(y, x))
    assert profile == (3, 1)
    return z / (formal_H(dim**2 * x, y) if sg == 1 else formal_H(dim**2 * y, x))


def run(q, root, u, initial):
    t = root**2
    r = q / t
    p = Projection(q, t)

    def H(x, y):
        return (y - x / q) * (y - r * x) / ((y - x) * (y - x / t))

    def U(x):
        return root * (1 - t * x) * (1 - r * x) / (1 - q * x)

    def up(x):
        return root / (1 - q * t * x)

    def down(x):
        return 1 / root / (1 - r * x)

    def C(x):
        return (1 - x) / (1 - r * x)

    @cache
    def gauge(h):
        n = len(h)
        v = root ** sum(h)
        for i, m in enumerate(h):
            z = q ** (n - 1 - i)
            for j in range(m // 2):
                v *= (1 - r * z * t ** (2 * j)) / (1 - z * t ** (2 * j + 2))
            if m % 2:
                v *= 1 - r * z * t ** (m - 1)
            for k in range(i + 1, n):
                for j in range((m - h[k]) // 2):
                    v /= H(q ** (k - i) * t ** (2 * j + 2), 1)
        return v

    base = initial + (0,) * 6
    illegal = 0
    zero = 0
    X = tuple(q ** (len(base) - 1 - i) * t**m for i, m in enumerate(base))
    counts = Counter()
    digest = sha256()
    for selected in combinations_with_replacement(range(4), 4):
        order = sorted(set(selected), key=lambda j: -selected.count(j))
        Y = tuple(X[j] for j in order)
        profile = tuple(selected.count(j) for j in order)
        E = tuple(x for x in X if x not in Y)
        a = Y[0]
        mu = prod(U(x) * prod(H(e, x) for e in E) for x in Y)
        for sg in (1, -1):
            # Input and output heights of the same ordered transitions.
            first = tuple(
                m
                + (
                    (4 if selected.count(j) == 4 else 2 * int(j in selected))
                    if sg < 0
                    else 0
                )
                for j, m in enumerate(base)
            )
            last = tuple(m + sg * selected.count(j) for j, m in enumerate(first))

            def legal(h):
                return min(h) >= 0 and all(v >= w for v, w in zip(h, h[1:]))

            if legal(first) and legal(last):
                actual = vertical(
                    p, *((first, last) if sg == 1 else (last, first)), sg, u
                )
                actual *= (
                    gauge(last)
                    / gauge(base)
                    * p.norm_factor(partition(first), True)
                    / p.norm_factor(partition(base), True)
                )
                zero += int(not actual)
            else:
                illegal += 1
                actual = Q(0)
            factor = up if sg == 1 else down
            predicted = mu
            if profile == (2, 1, 1):
                predicted *= factor(a)
            elif profile == (2, 2):
                b = Y[1]
                predicted *= factor(a) * factor(b)
            elif profile == (3, 1):
                b = Y[1]
                if sg == 1:
                    predicted *= t * C(t**3 * a) * prod(H(t**3 * a, e) for e in E)
                else:
                    predicted *= C(a) / t * prod(H(a, e) for e in E)
            elif profile == (4,):
                if sg == 1:
                    predicted *= (
                        up(a)
                        * U(t * t * a)
                        * up(t * t * a)
                        * prod(H(e, t * t * a) for e in E)
                    )
                else:
                    predicted *= down(a) * C(t**3 * a) * prod(H(t**3 * a, e) for e in E)
            else:
                assert profile == (1, 1, 1, 1)
            if profile in ((2, 2), (3, 1)):
                # Cancel removable singularities before specializing tied heights.
                z = normalized(profile, sg)
            else:
                z = fused(
                    tuple((F(int(v.p)) / int(v.q), n) for v, n in zip(Y, profile)), sg
                )

            def evaluate(pol):
                return sum(
                    int(k) * q**i * t**j * u**m * Y[0] ** v * (Y[1] ** w if w else 1)
                    for (i, j, m, v, w, *rest), k in pol.terms()
                    if not any(rest)
                )

            assert not any(z.n.degrees()[5:] + z.d.degrees()[5:])
            predicted *= evaluate(z.n) / evaluate(z.d)
            assert predicted == actual, (initial, sg, selected)
            counts[profile] += 1
            digest.update(str(actual).encode())
    assert sum(counts.values()) == 70
    print(q, t, u, initial, illegal, zero, digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("q t u base illegal legal_zeros digest")
    for base in [
        (32, 24, 16, 8),
        (8, 8, 8, 8),
        (4, 2, 2, 0),
        (2, 2, 0, 0),
        (0, 0, 0, 0),
    ]:
        run(Q(2, 3), Q(2, 5), Q(7, 11), base)
        run(Q(3, 7), Q(3, 5), Q(11, 13), base)
