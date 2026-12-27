"""Exact finite torus and power-sum checks for the Macdonald identity.

For t=q**k the root density is a finite Laurent polynomial. Multiplying
each root factor by constants lets us use integers at q=1/base. No
Koornwinder integrals or virtual rank interpolation enter this file.
"""

from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
from itertools import product
from math import factorial, prod
from flint import fmpq as Q


@cache
def shapes(size, top=0):
    if not size:
        return ((),)
    return tuple(
        (r,) + tail
        for r in range(1, min(size, top or size) + 1)
        for tail in shapes(size - r, r)
    )


def distinct(a):
    if not a:
        yield ()
        return
    for i, x in enumerate(a):
        if i == 0 or a[i - 1] != x:
            for b in distinct(a[:i] + a[i + 1 :]):
                yield (x,) + b


@cache
def monomial(a):
    """Multiply by the last power sum and subtract repeated indices."""
    if not a:
        return {(): Q(1)}
    k = a[-1]
    c = defaultdict(Q, {b + (k,): s for b, s in monomial(a[:-1]).items()})
    # Merged power sums in b may have changed the order.
    c = defaultdict(Q, {tuple(sorted(b, reverse=True)): s for b, s in c.items()})
    for v in set(a[:-1]):
        p = list(a[:-1])
        p.remove(v)
        p.append(v + k)
        for b, s in monomial(tuple(sorted(p, reverse=True))).items():
            c[b] -= p.count(v + k) * s
    return {b: w / a.count(k) for b, w in c.items() if w}


def power_sums(q, t, n):
    """Gram-Schmidt in lexicographic order, refining dominance."""
    basis = shapes(n)
    norm = {
        a: prod(Q(j) * (1 - q**j) / (1 - t**j) for j in a)
        * prod(factorial(m) for m in Counter(a).values())
        for a in basis
    }
    ans = {}
    norms = {}
    for a in basis:
        w = defaultdict(Q, monomial(a))
        for row, dual in ans.values():
            k = sum(v * w[b] for b, v in dual.items())
            if k:
                for b, v in row.items():
                    w[b] -= k * v
        w = {b: v for b, v in w.items() if v}
        d = sum(v * v * norm[b] for b, v in w.items())
        norms[a] = 1 / d
        ans[a] = w, {b: v * norm[b] / d for b, v in w.items()}
    return {a: (w, norms[a]) for a, (w, _) in ans.items()}


def letter(q, t, n, sign):
    """Plethystic insertion using no stable moments."""
    result = defaultdict(Q)
    for a in shapes(n):
        coefficient = prod((1 - t**j) / (2 * j * (1 - q**j)) for j in a) / prod(
            factorial(m) for m in Counter(a).values()
        )
        for choices in product((0, 1), repeat=len(a)):
            powers = []
            for j, choice in zip(a, choices):
                powers.extend([2 * j] if choice else [j, j])
            result[tuple(sorted(powers, reverse=True))] += coefficient * sign ** sum(
                choices
            )
    return {a: v for a, v in result.items() if v}


def expand(w):
    residual = defaultdict(Q, w)
    r = {}
    for a in sorted(shapes(sum(next(iter(w)))), key=len, reverse=True):
        if residual[a]:
            m = monomial(a)
            k = residual[a] / m[a]
            r[a] = k
            for b, x in m.items():
                residual[b] -= k * x
    assert not any(residual.values())
    return r


def torus(rank, sign, base, k):
    """Integrate monomial functions directly against the root product."""
    roots = []
    for i in range(rank):
        v = [0] * rank
        v[i] = 1 if sign < 0 else 2
        roots.append(tuple(v))
        v[i] = 1
        for j in range(i):
            for s in (-1, 1):
                v[j] = s
                roots.append(tuple(v))
            v[j] = 0
    density = {(0,) * rank: 1}
    factor = {0: 1}
    for j in range(k):
        b = base**j
        out = Counter()
        for r, a in factor.items():
            out[r - 1] -= a * b
            out[r] += a * (b * b + 1)
            out[r + 1] -= a * b
        factor = out
    for root in roots:
        out = Counter()
        jumps = [(tuple(i * j for i in root), v) for j, v in factor.items()]
        for a, c in density.items():
            for jump, v in jumps:
                out[tuple(i + j for i, j in zip(a, jump))] += v * c
        density = out
    unit = density[(0,) * rank]
    dim = 2 * rank + int(sign < 0)

    @cache
    def integrate(a):
        if len(a) > dim:
            return Q(0)
        z = a + (0,) * (dim - len(a))
        return Q(
            sum(
                density.get(tuple(w[i] - w[i + 1] for i in range(0, 2 * rank, 2)), 0)
                for w in distinct(z)
            ),
            unit,
        )

    return integrate, unit


def check(base, k, ranks, degree):
    q = Q(1, base)
    t = q**k

    @cache
    def gaussian(sign, n, m):
        if m == 0:
            return Q(1)
        mean = -sign * (1 + q ** (n // 2)) / (1 + t ** (n // 2)) if n % 2 == 0 else 0
        value = mean * gaussian(sign, n, m - 1)
        if m > 1:
            value += (m - 1) * n * (1 - q**n) / (1 - t**n) * gaussian(sign, n, m - 2)
        return value

    @cache
    def stable(sign, a):
        return prod(gaussian(sign, n, m) for n, m in Counter(a).items())

    for rank in ranks:
        data = {s: torus(rank, s, base, k) for s in (-1, 1)}
        assert data[-1][1] == data[1][1]
        digest = sha256()
        tests = Counter()
        for n in range(1, degree + 1):
            sums = {-1: Q(0), 1: Q(0)}
            insertion = {s: defaultdict(Q) for s in (-1, 1)}
            basis = power_sums(q, t, 2 * n)
            for a, (w, b_lambda) in basis.items():
                paired = a[::2] == a[1::2]
                if paired:
                    factor = (
                        prod(
                            (1 - t ** (2 * rank - 2 * i) * q**j)
                            / (1 - t ** (2 * rank - 2 * i - 1) * q ** (j + 1))
                            for i, r in enumerate(a[::2])
                            for j in range(r)
                        )
                        if len(a) <= 2 * rank
                        else Q(0)
                    )
                else:
                    factor = 0
                coeffs = expand(w)
                for sign in (-1, 1):
                    actual = sum(c * data[sign][0](b) for b, c in coeffs.items())
                    leading = sum(c * stable(sign, b) for b, c in w.items())
                    # b_lambda times the opposite-sign Gaussian moment
                    insert = b_lambda * sum(c * stable(-sign, b) for b, c in w.items())
                    if sign == 1 or paired:
                        assert actual == leading * factor, (
                            rank,
                            sign,
                            a,
                            actual,
                            leading * factor,
                        )
                        tests["paired" if paired else "vanish"] += 1
                    else:
                        assert insert == 0
                    for b, c in w.items():
                        insertion[sign][b] += insert * c
                    sums[sign] += insert * actual
                    digest.update(f"{n} {a} {sign} {actual} {insert}\n".encode())
            for sign in (-1, 1):
                raw = letter(q, t, n, sign)
                assert raw == {a: v for a, v in insertion[sign].items() if v}
                total = sum(c * data[sign][0](a) for a, c in expand(raw).items())
                assert total == sums[sign]
            assert sums[-1] == sums[1]
        print(
            "q",
            q,
            "t",
            t,
            "rank",
            rank,
            "through u power",
            degree,
            "paired",
            tests["paired"],
            "unpaired symplectic zeros",
            tests["vanish"],
            "digest",
            digest.hexdigest(),
        )


if __name__ == "__main__":
    check(2, 3, [3], 7)
    check(3, 4, [2, 3], 5)
