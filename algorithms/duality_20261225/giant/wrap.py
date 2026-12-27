"""Compare the parent series to independent Weyl integrals on the branes.

All calculations retain the polynomial variable s=1/t.
Positive indices encode independent g_n, negative indices independent hat g_n.
"""

from collections import Counter, defaultdict
from functools import cache
from math import factorial

from moments import one, t, Poly, partitions, zpart, power, moments, phi
from weyl import groups


def degree(mu):
    return sum(map(abs, mu))


def words(cap):
    for j in range(cap + 1):
        for i in range(j + 1):
            for a in partitions(i):
                for b in partitions(j - i):
                    yield tuple(sorted(a + tuple(-k for k in b)))


def multiply(a, b, cap):
    out = defaultdict(Poly)
    for mu, x in a.items():
        for nu, y in b.items():
            if degree(mu) + degree(nu) <= cap:
                out[tuple(sorted(mu + nu))] += x * y
    return out


def check(cap, ranks):
    den = 2**cap * factorial(cap)
    shift = 4 * cap * (cap + 2)
    prefactor = phi(cap)

    def indices(mu):
        return tuple(
            sorted(
                (n for j in mu for n in ((j, j) if j > 0 else (-2 * j,))), reverse=True
            )
        )

    @cache
    def vec(a):
        if not a:
            return {(): one}
        return power(vec(a[:-1]), a[-1])

    @cache
    def factor(mu, group):
        m = one * den
        d = 1
        for j, k in Counter(mu).items():
            d *= (2 * abs(j)) ** k * factorial(k)
            m *= (1 - t ** abs(j)) ** k
            if group != "C" and j < 0:
                m *= (-1) ** k
        assert den % d == 0
        assert d == 2 ** len(mu) * zpart(tuple(abs(i) for i in mu if i < 0)) * zpart(
            tuple(i for i in mu if i > 0)
        )
        return m // d

    @cache
    def parent(mu):
        mat = moments(vec(indices(mu)), "BCOD")
        out = {}
        for group, row in mat.items():
            out[group] = {}
            for h, f in row.items():
                v = f * (prefactor // phi(h)) * factor(mu, group)
                assert v.degree() <= shift
                out[group][h] = Poly(v.coeffs()[::-1]).left_shift(shift - v.degree())
        return out

    def series(group, k):
        out = defaultdict(Poly)
        for mu in words(cap):
            for h, f in parent(mu)[group].items():
                out[mu] += f.left_shift(2 * k * h + (h if group == "D" else 0))
        return out

    @cache
    def change(mu):
        if not mu:
            return {(): one}
        i = mu[-1]
        series_terms = {}
        if i > 0:
            for m in range(1, cap // i + 1):
                series_terms[(i,) * m] = -one
        else:
            for m in range(cap // (-2 * i) + 1):
                series_terms[(i,) + (-2 * i,) * m] = one
                series_terms[(-2 * i,) * (m + 1)] = -one
        return multiply(change(mu[:-1]), series_terms, cap)

    # At the stable value xi=0 all rank factors [N,h] tend to 1/phi_h.
    inf = series("C", 0)
    assert inf == series("O", 0) == series("B", 0)
    for k in ranks:
        direct = groups(k)

        @cache
        def brane(a):
            return direct(a)

        seen = 0
        for group, dual in zip("BCOD", "DCOB"):
            lhs = series(group, k)
            rhs = defaultdict(Poly)
            for mu in words(cap):
                f = brane(indices(mu))[dual] * factor(mu, dual)
                for nu, c in change(mu).items():
                    rhs[nu] += c * f
            rhs = multiply(inf, rhs, cap)
            for mu in words(cap):
                test = (lhs[mu] * den).left_shift(k if group == "B" else 0)
                assert test == rhs[mu], (group, k, mu, test - rhs[mu])
                seen += 1
        print(
            "wrapping", k, "all four formulas", seen, "independent coefficient checks"
        )


if __name__ == "__main__":
    check(6, [2, 3, 4])
