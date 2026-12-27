"""All rank coefficients of the physical index difference in Z[t].

An ordered pair of fugacities occurs through its sum and product. A monomial
key records transverse degree, powers of u+v, uv, p+q, pq. In the balanced
ring eliminate pq using pq=tuv. There are no numerical specializations.
"""

from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
from math import factorial
import sys

from moments import Poly, index_moments, one, phi, t, zpart


def letter(k, cap, balanced):
    """Expand 1 - (1-u^k)(1-v^k)/((1-p^k)(1-q^k))."""

    def newton(first):
        a = {}
        for j in range(k // 2 + 1):
            v = (
                (-1) ** j
                * factorial(k - j - 1)
                * k
                // (factorial(j) * factorial(k - 2 * j))
            )
            key = (k - 2 * j, j, 0, 0) if first else (0, 0, k - 2 * j, j)
            a[key] = v
        return a

    numerator = newton(True)
    den = newton(False)
    den[0, 0, 0, k] = -1
    numerator[0, k, 0, 0] = -1
    for key, w in den.items():
        numerator[key] = -w
    ans = Counter(numerator)
    for _ in range(cap // k - 1):
        z = Counter()
        for (a, b, c, e), w in numerator.items():
            if a + 2 * b + c + 2 * e + k > cap:
                continue
            for (_, _, r, j), val in den.items():
                z[a, b, c + r, e + j] += w * val
        ans.update(z)
        numerator = z
    out = defaultdict(Poly)
    for (a, b, c, e), w in ans.items():
        if w and (n := a + 2 * b + c + 2 * e) <= cap:
            key = (n, a, b + e, c, 0) if balanced else (n, a, b, c, e)
            out[key] += one.left_shift(e if balanced else 0) * w
    return sorted((x, f) for x, f in out.items() if f)


def product(m, terms, cap):
    out = defaultdict(Poly)
    for (j, x, y, z, r), f in m.items():
        for (k, a, b, c, e), v in terms:
            if j + k > cap:
                break
            out[j + k, x + a, y + b, z + c, r + e] += f * v
    return {key: c for key, c in out.items() if c}


def obtain(cap, dual=True):
    data = {}
    for mu, b in index_moments(cap, dual):
        data.setdefault(mu, {}).update(b)
    return data


def solve(data, cap, balanced):
    letters = {i: letter(i, cap, balanced) for i in range(1, cap + 1)}

    @cache
    def word(a):
        if not a:
            return {(0, 0, 0, 0, 0): one}
        return product(word(a[:-1]), letters[a[-1]], cap)

    count = Counter()
    results = defaultdict(Poly)
    digest = sha256()
    for mu, r in sorted(data.items(), key=lambda x: (sum(x[0]), x[0])):
        if sum(mu) > cap:
            continue
        assert factorial(cap) % zpart(mu) == 0
        fac = one * (factorial(cap) // zpart(mu))
        for k in mu:
            fac = fac * (one - t**k)
        for h in sorted(r["B"].keys() | r["C"].keys()):
            f = r["B"].get(h, 0) - r["C"].get(h, 0)
            if not f:
                continue
            digest.update((str((mu, h, list(map(int, f.coeffs())))) + "\n").encode())
            count[sum(mu)] += 1
            f = f * fac
            for key, p in word(mu).items():
                results[key, h] += f * p
    print(
        "balanced",
        balanced,
        "degree",
        cap,
        "nonzero cycle differences",
        sorted(count.items()),
    )
    print("moment sha256", digest.hexdigest())
    ans = {(key, h): f for (key, h), f in results.items() if f}
    print("polynomial sums", len(results), "nonzero", len(ans))
    return ans


def obstruction():
    # (p-u)(p-v)(q-u)(q-v) = (b-e)^2+(x-z)(xe-zb)
    resultant = {
        (4, 0, 2, 0, 0): one,
        (4, 0, 1, 0, 1): -2 * one,
        (4, 0, 0, 0, 2): one,
        (4, 2, 0, 0, 1): one,
        (4, 0, 1, 2, 0): one,
        (4, 1, 1, 1, 0): -one,
        (4, 1, 0, 1, 1): -one,
    }
    constraint = [((2, 0, 0, 0, 1), one), ((2, 0, 1, 0, 0), -t)]
    prefactor = factorial(6) * t**2 * phi(3) * (1 - t) * (1 - t**3)
    lead = product(resultant, constraint, 6)
    return {
        (key, h): prefactor * r * f
        for key, f in lead.items()
        for h, r in [(3, one), (4, t**8 - 1)]
    }


def main(cap):
    assert cap >= 6
    data = obtain(cap)
    assert solve(data, 6, False) == obstruction()
    early = obtain(min(cap, 10), False)
    for mu, r in early.items():
        assert all(data[mu][g] == r[g] for g in "BC")
    print("unrestricted Pieri recheck", len(early), "cycle types at both signs")
    assert not solve(data, cap, True)
    print("PASS all ranks through transverse degree", cap, "and level", 3 * cap + 2)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10)
