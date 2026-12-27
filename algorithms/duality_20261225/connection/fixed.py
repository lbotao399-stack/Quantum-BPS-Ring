"""Fixed-colour tests by direct forward differentiation and integration."""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
from functools import cache
from last import kinematics, sign
from math import factorial, prod, comb

from flint import fmpq, fmpq_mpoly_ctx

if not __debug__:
    raise RuntimeError("enable assertions")


def star_moments(m):
    """Integrate the new triangular current before expanding the old injection."""
    n = m - 1
    ctx = fmpq_mpoly_ctx.get([f"x{j}" for j in range(2 * (m + n))])
    var = ctx.gens()
    y = var[0:2]
    q = var[3 : 2 * m : 2]
    lam = list(zip(var[2 * m :: 2], var[2 * m + 1 :: 2]))
    old = ctx.constant(1)
    sizes = []
    for j, (u, v) in enumerate(lam):
        # y is the old moving scalar momentum, p includes all spectators.
        a = y[0] + sum(t for t, _ in lam[:j])
        b = y[1] + sum(q[:j]) + sum(t for _, t in lam[:j])
        det = v * a - u * b

        @cache
        def tri(i, k):
            # Current at the old spoke is (1-s)*a_leaf*lambda - s*p.
            value = ctx.constant(0)
            for r in range(min(i, 1) + 1):
                for h in range(k + 1):
                    t = r + h
                    z = i + k - t
                    c = fmpq(
                        (-1) ** z
                        * comb(i, r)
                        * comb(k, h)
                        * factorial(t)
                        * factorial(z),
                        factorial(i + k + 2),
                    )
                    value += c * u**r * v**h * a ** (i - r) * b ** (k - h)
            return value

        @cache
        def grow(i, k):
            # Insert derivative at B on the entire translated quadratic.
            # Its momentum is q+lambda-current(A).
            value = ctx.constant(0)
            for r in range(i + 1):
                for h in range(k + 1):
                    for w in range(j + 1):
                        value += (
                            comb(i, r)
                            * comb(k, h)
                            * comb(j, w)
                            * (-1) ** w
                            * y[0] ** (i - r)
                            * y[1] ** (k - h)
                            * (q[j] + v) ** (j - w)
                            * tri(r, h + w)
                        )
            z = value * det
            out = {}
            for powers, c in z.terms():
                if (
                    sum(powers[2::2]) > 1
                    or sum(e != 0 for e in powers[3 : 2 * m : 2]) > 1
                ):
                    continue
                out[powers] = c
            return ctx.from_dict(out)

        data = defaultdict(dict)
        for key, c in old.terms():
            data[key[:2]][(0, 0) + key[2:]] = c
        val = ctx.constant(0)
        for key, cf in data.items():
            val += ctx.from_dict(cf) * grow(*map(int, key))
        out = {}
        for p, c in val.terms():
            if (
                sum(p[2::2]) > 1
                or sum(e != 0 for e in p[3 : 2 * m : 2]) > 1
                or max(p[3::2]) > n
                or (j + 1 == n and p[1] > n)
            ):
                continue
            out[p] = c
        old = ctx.from_dict(out)
        sizes.append(len(old))
        grow.cache_clear()
        tri.cache_clear()
    coeff = {}
    for powers, c in old.terms():
        p = tuple(map(int, powers))
        coeff[tuple(zip(p[::2], p[1::2]))] = Fraction(int(c.p), int(c.q))
    return n, m, coeff, sizes


def direct(m, planar):
    n, g, co, sizes = (
        star_moments(m) if planar else kinematics(m, planar, translated=True)
    )
    if planar and m <= 4:
        alt = kinematics(m, planar, translated=True)[2]
        assert {k: v for k, v in co.items() if k[0][1] <= n} == {
            k: v
            for k, v in alt.items()
            if all(i == 0 for i, _ in k[1:g]) and max(j for i, j in k) <= n
        }
    root = list(permutations(range(1, (n if planar else m - 2) + 1)))
    pairs = product(root, repeat=1 if planar else 2)
    vals = [Fraction() for _ in range(4)]
    for seq in pairs:
        parity = 1
        for v in seq:
            parity *= sign(v)
        t = list(seq[0]) if planar else [1] + [v for pair in zip(*seq) for v in pair]
        w = [1] * n if planar else [0] + [1, -1] * (m - 2)
        a = [(n, 0)] + [(0, 0)] * (g - 1) + [(0, k) for k in t]
        top = parity * co.get(tuple(a), Fraction())
        vals[0] += top
        if planar:
            vals[1] -= n * n * top
        for i in range(n):
            if not w[i]:
                continue
            b = a.copy()
            b[0] = (n - 1, 0)
            b[g + i] = (1, t[i])
            vals[2] += parity * w[i] * co.get(tuple(b), Fraction())
            b[g + i] = (1, 0)
            ix = i + 1 if planar else (i - 1) % 2
            b[ix] = (b[ix][0], t[i])
            vals[3] -= parity * w[i] * co.get(tuple(b), Fraction())
    return vals, sizes


def measure(k, extra):
    # Square of two determinants. Each step assigns a column of each
    # determinant to the next row, integrating that independent b variable.
    d = k * (k - 1) + extra
    full = (1 << k) - 1

    @cache
    def advance(x, y):
        if x == full:
            return Fraction(1)
        a = x.bit_count()
        assert a == y.bit_count()
        power = d + 2 * a - sum(i for i in range(k) for mask in (x, y) if mask >> i & 1)
        assert power >= 0
        val = Fraction()
        for i in range(k):
            if x >> i & 1:
                continue
            for j in range(k):
                if y >> j & 1:
                    continue
                odd = (x >> i).bit_count() + (y >> j).bit_count()
                val += (-1) ** odd * advance(x | (1 << i), y | (1 << j))
        return val / ((power + 2) * (power + 3))

    v = advance(0, 0)
    assert v > 0
    return v


def both(m):
    k = m - 2
    common = Fraction(
        factorial(k * (k - 1)), prod(factorial(i) ** 2 for i in range(1, k + 1))
    )
    v, w = measure(k, 0), measure(k, 1)
    return common * (v + w) / 4, common * v * sum(
        Fraction(1, i + 1) for i in range(1, k + 1)
    ) / 2


def plane(m):
    n = m - 1
    top = Fraction(1, 2**n * factorial(n) ** 2)
    ratio = sum(
        Fraction(2 * j * j, j + 1)
        * prod(Fraction(2 * k, 2 * k - 1) for k in range(j + 1, n + 1))
        for j in range(1, n + 1)
    )
    return top, -ratio * top


if __name__ == "__main__":
    for planar in (True, False):
        for m in range(2 if planar else 3, 6 if planar else 5):
            (top, scalar, ghost, survive), sizes = direct(m, planar)
            split = scalar + ghost + survive
            assert (top, split) == (plane if planar else both)(m), (m, top, split)
            print(
                "plane" if planar else "three",
                m,
                sizes,
                top,
                scalar,
                ghost,
                survive,
                split,
            )
    for m in range(3, 10):
        print("formula", m, *both(m), *plane(m))
