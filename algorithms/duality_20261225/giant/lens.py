"""Audit both terms of the lens comparison against the unrestricted parent moments."""

from collections import defaultdict
from functools import cache
from hashlib import sha256

from flint import fmpq as Q, fmpq_poly as P
from moments import index_moments, phi, zpart


def mul(a, b, n):
    return (a * b).truncate(n + 1)


def inv(a, n):
    assert a[0]
    out = P([1 / a[0]])
    for j in range(1, n + 1):
        out[j] = -(a * out)[j] / a[0]
    return out


def exp(f, n, scale=1):
    assert not f[0]
    ans = P([scale])
    for j in range(1, n + 1):
        ans[j] = sum(k * f[k] * ans[j - k] for k in range(1, j + 1)) / j
    return ans


def lifted(rows, scale, s_pole, n):
    """Constant term of the two-sided exponential, with its scalar factor."""
    # Coefficient of transverse degree j has modes in [-j,j].
    log = [defaultdict(Q) for _ in range(n + 1)]
    for h, f in enumerate(rows, 1):
        assert not any(f[j] for j in range(h))
        for j in range(h, n + 1):
            log[j][h] = log[j][-h] = f[j] / h
    v = [{0: Q(1)}]
    out = P()
    for j in range(n + 1):
        if j:
            nxt = defaultdict(Q)
            for k in range(1, j + 1):
                for a, x in log[k].items():
                    if x:
                        for b, y in v[j - k].items():
                            nxt[a + b] += k * x * y / j
            v.append(nxt)
        if s_pole is None:
            out[j] = v[j].get(0, 0)
        else:
            s = s_pole
            out[j] = sum(
                c * (2 if i == 0 else -(1 - s) * s ** (abs(i) - 1))
                for i, c in v[j].items()
            ) / (1 + s)
    return mul(out, scale, n)


def parents(data, s, letters, n):
    """Taylor coefficients from the Hall-Littlewood length formula."""
    t = 1 / s

    @cache
    def expterm(mu):
        if not mu:
            return P([1])
        h = mu[-1]
        return mul(expterm(mu[:-1]), letters[h - 1], n)

    a = {g: [P(), P()] for g in "BC"}
    for mu, gr in data:
        factor = expterm(mu) / zpart(mu)
        for g in a.keys() & gr.keys():
            for h, f in gr[g].items():
                v = factor * (P(f)(t) / P(phi(h))(t))
                a[g][0] += v
                a[g][1] += v * s ** (2 * h)
    assert a["B"][0] == a["C"][0]
    return [mul(row[1], inv(row[0], n), n) / (1 - s * s) for row in a.values()]


def test(data, n, params, control=False):
    s, p, q, u, v = map(lambda x: Q(*x), params)
    assert s * p * q == u * v
    if control:
        q *= 2
    letters = []
    upper = []
    lower = []
    f, g, c = P(), P(), P()
    for j in range(1, n + 1):
        x = P([0] * j + [1])
        S = s**j
        a, b, d, e = (h**j * x for h in (p, q, u, v))

        def norm(y, z):
            return inv((1 - y) * (1 - z), n)

        R = mul((1 - a) * (1 - b), norm(d, e), n)
        H = mul((1 + a) * (1 + b), norm(-d, -e), n)
        letters.append((1 - 1 / S) * (1 - mul((1 - d) * (1 - e), norm(a, b), n)))
        alpha = 1 - (1 - S) * (R + H) / 2
        beta = -(1 - S) * (R - H) / 2
        upper.append(alpha - S)
        lower.append(beta)
        f += (alpha + beta - S) / j
        g += (((-1) ** j - 1) * (alpha - S) + ((-1) ** j + 1) * beta) / j
        if not control:
            # Direct gamma products with nomes u^2,v^2.
            D = norm(d * d, e * e)
            odd = mul(d + e, D, n)
            even = mul(1 + d * e, D, n)
            hs = S - a * b
            hyp = a + b - S * (a + b)
            assert mul(hs - 1 + d * e, even, n) + mul(hyp, odd, n) == alpha - 1
            assert mul(hs - 1 + d * e, odd, n) + mul(hyp, even, n) == beta
            # Endpoint product over the 15 flavour pairs after reflection.
            ordinary = mul(hyp + hs, norm(d, e), n)
            delta = mul(hyp - hs, even - odd, n)
            toral = mul(d * d, inv(1 - d * d, n), n) + mul(e * e, inv(1 - e * e, n), n)
            c += (((-1) ** j) * (ordinary - S) + (delta + S) + toral) / j
    common = exp(f, n, 1 / (1 - s))
    disconnected = exp(g, n, (1 - s) / (1 + s))
    if not control:
        assert disconnected == exp(c, n, (1 - s) / (1 + s))
    A = lifted(upper, P([1]), s, n)
    B = lifted(lower, P([1]), None, n)
    lhs, rhs = parents(data, s, letters, n)
    assert mul(common, A, n) / 2 == rhs
    assert mul(common, B - disconnected, n) / (2 * s) == lhs
    diff = B - s * A - disconnected
    if control:
        start = next(i for i in range(n + 1) if diff[i])
        assert start == 6 and lhs != rhs
        print("off balance first discrepancy", start, diff[start])
    else:
        assert not diff and lhs == rhs
        assert all(lhs[i] for i in range(n + 1))
        print(
            "balanced",
            s,
            p,
            q,
            u,
            v,
            "order",
            n,
            "common",
            lhs[0],
            lhs[1],
            sha256(str([A, B, disconnected, common, lhs]).encode()).hexdigest(),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    n = 11
    data = [
        (mu, {g: table[g] for g in "BC" if g in table})
        for mu, table in index_moments(n)
    ]
    print("unrestricted parent cycle types per group", len(data) // 2)
    for params in [
        [(1, 2), (1, 3), (1, 5), (1, 4), (2, 15)],
        [(2, 7), (1, 3), (3, 8), (1, 5), (5, 28)],
        [(3, 7), (2, 11), (1, 4), (2, 9), (27, 308)],
        [(3, 1), (1, 7), (1, 6), (1, 5), (5, 14)],
    ]:
        test(data, n, params)
        test(data, n, params, True)
