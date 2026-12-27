"""Two-plane matrix identities, resolved Pfaffian grids and complete root sums."""

from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path
from random import Random
import sys

from flint import fmpq as Q, fmpz_mat as Mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import rectangles as rect  # noqa:E402
from grid import graph, columns, chamber, clear  # noqa:E402
from character import form, trace, bracket  # noqa:E402

if not __debug__:
    raise RuntimeError("enable assertions")


def pairing():
    rng = Random(570)
    count = 0
    for k, r in product((1, 2, 3, 5), (3, 4, 6)):
        n = 2 * k
        V = form(n, True)
        W = Mat([[int(j == i ^ 1) for j in range(2 * r)] for i in range(2 * r)])

        def random(i, j):
            return Mat([[rng.randrange(-11, 12) for _ in range(j)] for _ in range(i)])

        def field(sign):
            a = random(n, n)
            return a - sign * V * a.transpose() * V

        def star(frame):
            return W * frame.transpose() * V

        for _ in range(12):
            x, y, z, t = [field(s) for s in (1, 1, -1, -1)]
            f = random(n, 2 * r)
            p = random(n, 1)
            pair = (star(f) * p).entries()
            vals = [
                trace(
                    (bracket(z, t) + p * p.transpose() * V)
                    * (bracket(x, y) + f * star(f))
                ),
                trace(bracket(x, t) * bracket(y, z)),
                -trace(bracket(y, t) * bracket(x, z)),
                -2 * trace(star(t * f) * z * f),
                -2 * trace((x * p).transpose() * V * y * p),
                2 * sum(a * b for a, b in zip(pair[::2], pair[1::2], strict=True)),
            ]
            assert not sum(vals), vals
            count += 1
    print("enlarged trace identity", count)


def local(p, q, a, b, moving):
    # Coordinates are the unshifted displacements. Use the original
    # denominator cones but change BOTH diagonal numerators.
    P, N, sg, k = graph(p, q, "A" if moving else "B", a, b, not moving)
    if not k:
        return F(1)
    new = []
    for row, c in N:
        if sum(abs(x) for x in row) == 1 and not moving:
            assert 2 * c == b - a
            new.append((row, F(0)))
        else:
            assert c in (0, b)
            new.append((row, c - a - b))
    return sg * chamber(P, tuple(sorted(new)), k)


def chambers():
    count = 0
    for area in range(1, 15):
        for p, q in rect.divisors(area):
            for moving in (True, False):
                if (moving and area > 7) or (not moving and area % 2):
                    continue
                for a, b in ((1, 2), (2, 5), (7, 3)):
                    data = local(p, q, a, b, moving)
                    if moving:
                        expected = columns(p, q, "A", a, b)
                    else:
                        expected = -columns(p, q, "C" if (p + q) % 2 else "B", a, b)
                    assert data == expected, (p, q, a, b, data, expected)
                    count += 1
                clear()
    print("independently displaced grids", count)


def root(k, e, u):
    def D(v):
        return prod(a * a - b * b for a, b in combinations(v, 2))

    s0 = prod(u)
    P = D(u)
    total = 0
    for i, j in combinations(range(len(u)), 2):
        for x, y in product((1, -1), repeat=2):
            v = x * u[i] + y * u[j]
            for p, q in rect.divisors(k):
                s = p * (1 + e)
                t = q * (1 - e)
                shifted = list(u)
                shifted[i] += x * s
                shifted[j] += y * s
                w = v * D(shifted) / ((v + 2 * s) * P)
                total += (s - t) * w * prod(shifted) / ((s + t) * (v + s + t) * s0)
    return total


def combined(k, e, u):
    value = 0
    count = 0
    for area, labels in [(k, rect.signed(u)), (2 * k, [None])]:
        for p, q in rect.divisors(area):
            for v in labels:
                h = 1 if v is not None or (p + q) % 2 else -1
                value += h * rect.raw("B", p, q, e, u, v)
                count += 1
    # The same Coulomb-independent denominator as in the non-inserted D theory.
    c = rect.constant("D", k, e, len(u)) / e
    extra = sum(Q(1, p) for p, q in rect.divisors(k)) / (1 - e * e)
    assert value - c == root(k, e, u) / e + extra, (
        k,
        e,
        u,
        value - c - root(k, e, u) / e,
        extra,
    )
    return count


def first(e, u):
    # Direct one-variable derivative of the Pfaffian ratio times the even measure.
    # phi(x) is the unpaired-colour polynomial, poles are x=1+-u_j, -E/2,-F/2.
    E, F0 = 1 + e, 1 - e
    roots = rect.signed(u)

    def phi(x):
        return prod(x - y for y in roots)

    value = 0
    for x in [1 + y for y in roots] + [-E / 2, -F0 / 2]:
        # The two zeros of the even single factor cancel the Pfaffian denominator.
        numerator = x * x * (x * x - e * e) * phi(x + e) * phi(x - e)
        denominator = prod(
            x - y
            for y in [E / 2, -E / 2, F0 / 2, -F0 / 2]
            + [s + y for y in roots for s in (-1, 1)]
            if x != y
        )
        value += numerator / denominator
    raw = -2 * value / (E * F0) ** 2
    assert raw == root(1, e, u) / e + rect.constant("D", 1, e, len(u)) / e + 1 / (
        E * F0
    )


if __name__ == "__main__":
    pairing()
    chambers()
    for r in (3, 4, 5):
        count = 0
        for e in (Q(7, 61), Q(3, 43)):
            u = [Q(11 + 7 * j + 3 * j * j, 3137) for j in range(r)]
            first(e, u)
            for k in range(1, 19):
                count += combined(k, e, u)
        print(
            "D",
            r,
            "direct first residues",
            2,
            "charges",
            18,
            "unsimplified grids",
            count,
        )
