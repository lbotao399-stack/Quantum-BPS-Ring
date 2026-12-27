"""Direct constant terms using the positive-root expansion only."""

from collections import Counter
from functools import cache
from itertools import product

from flint import fmpz_poly as Poly


def torus(kind, n):
    """Normalized by the scalar vacuum separately on each component."""
    # The reflection component of O(2n) has n-1 variable pairs and +1,-1.
    negative = kind == "-"
    r = n - negative
    fixed = (1, -1) if negative else (1,) if kind == "B" else ()
    step = 2 if negative else 1

    @cache
    def root(x):
        if not any(x):
            return Poly([1])
        # Outside the positive cone, or last parity in the wrong coset.
        h = 0
        for a in x[:-1]:
            h += a
            if h < 0:
                return Poly()
        if h + x[-1] < 0 or (kind != "B" and (h + x[-1]) % 2):
            return Poly()
        if kind == "+" and h < x[-1]:
            return Poly()
        # For k=<x,alpha^vee>>0, reflect K(z^-alpha) and clear one denominator.
        for i in range(r - 1):
            k = x[i] - x[i + 1]
            if k > 0:

                def lower(j):
                    return x[:i] + (x[i] - j, x[i + 1] + j) + x[i + 2 :]

                order = 1
                break
        else:
            order = step
            if kind == "+":
                k = x[-2] + x[-1]

                def lower(j):
                    return x[:-2] + (x[-2] - j, x[-1] - j)
            else:
                f = 1 if kind == "B" else 2
                k = 2 * x[-1] // f

                def lower(j):
                    return x[:-1] + (x[-1] - j * f,)

        assert k > 0
        if k == 1:
            return root(lower(1)).left_shift(order)
        return (root(lower(k)) + root(lower(1))).left_shift(order) - root(lower(k - 1))

    @cache
    def expand(powers):
        if not powers:
            return {(0,) * r: 1}
        k = powers[-1]
        c = sum(z**k for z in fixed)
        out = Counter()
        for x, mult in expand(powers[:-1]).items():
            if c:
                out[x] += mult * c
            for i, j in product(range(r), (k, -k)):
                out[x[:i] + (x[i] + j,) + x[i + 1 :]] += mult
        return out

    def average(powers):
        out = Poly()
        for x, a in expand(powers).items():
            out += root(x) * a
        return out

    return average


def groups(n):
    b, c, pos, neg = [torus(k, n) for k in "BC+-"]

    def evaluate(powers):
        f, g = (
            pos(powers) * (1 + Poly([0, 1]) ** n),
            neg(powers) * (1 - Poly([0, 1]) ** n),
        )
        return {"B": b(powers), "C": c(powers), "O": (f + g) // 2, "D": (f - g) // 2}

    return evaluate


if __name__ == "__main__":
    from moments import all_powers, at, moments, one, power

    @cache
    def column(a):
        if not a:
            return {(): one}
        return power(column(a[:-1]), a[-1])

    for n in range(2, 6):
        direct = groups(n)
        tests = 0
        for a in all_powers(6 if n <= 4 else 4):
            result = moments(column(a), "BCOD")
            for g, v in direct(a).items():
                want = at(result, g, n)
                assert v == want, (g, n, a, v, want)
                tests += 1
        print("rank", n, "trace insertions checked", tests)
