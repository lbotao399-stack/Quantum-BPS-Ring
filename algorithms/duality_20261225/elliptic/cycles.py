"""Expand both groups in adjoint cycles before imposing p q = t u v."""

from collections import Counter
from functools import cache
from math import factorial, prod
import sys
from operator_moments import ctx, denom, merge, one, q, shapes, t, table, T
from hashlib import sha256


@cache
def mult(b, k):
    if not b:
        return (((k,), 1),)
    v = Counter()
    v[merge(b, (k,))] = b.count(k) + 1
    for x in set(b):
        r = list(b)
        r.remove(x)
        v[merge(tuple(r), (x + k,))] = 1 + b.count(x + k)
    return tuple(v.items())


def pp(m, k):
    z = Counter()
    for b, r in m.items():
        for a, s in mult(b, k):
            z[a] += r * s
    return z


@cache
def adj(mu, B):
    if not mu:
        return {(): 1}
    k = mu[-1]
    a = adj(mu[:-1], B)
    z = pp(pp(a, k), k)
    for b, r in pp(a, 2 * k).items():
        z[b] += (-1 if B else 1) * r
    assert not any(x % 2 for x in z.values())
    return {b: r // 2 for b, r in z.items() if r}


def bins(mu, n):
    m = {(0, 0, 0): 1}
    for k in mu:
        a = Counter()
        for (r, s, h), z in m.items():
            for i, j, shift, u in [
                (k, 0, 0, 1),
                (0, k, 0, 1),
                (k, k, 0, -1),
                (0, 0, k, -1),
            ]:
                for d in range(h + shift, (n - r - i - s - j) // 2 + 1, k):
                    a[r + i, s + j, d] += z * u
        m = a
    return {(i, j, h): v for (i, j, h), v in m.items() if i >= j and v}


def zpart(mu):
    return prod(k**v * factorial(v) for k, v in Counter(mu).items())


def solve(n):
    diffs = {}
    for B in [True, False]:
        a = table(B, n)
        for d in range(1, n + 1):
            allfac = denom(True, (d, d))
            moments = {}
            for mu in shapes(d):
                val = ctx.constant(0)
                for b, u in adj(mu, B).items():
                    if b not in moments:
                        x = a[b]
                        assert not denom(B, b) - allfac
                        for i, j in sorted(allfac - denom(B, b)):
                            x = x * (t**i - T * T * q**j)
                        moments[b] = x
                    val += moments[b] * u
                if B:
                    diffs[mu] = val
                else:
                    diffs[mu] -= val
            print("collected", "B" if B else "C", d, len(moments), flush=True)
            del moments
        del a
    res = {}
    digest = sha256()
    cubic(diffs)
    count = Counter()
    for d in range(1, n + 1):
        for mu in shapes(d):
            x = diffs[mu]
            if not x:
                continue
            count[d] += 1
            digest.update((str(mu) + " " + str(x) + "\n").encode())
            u = prod((1 - q**i for i in range(1, n + 1)), start=one)
            v, r = divmod(u, prod(1 - q**i for i in mu))
            assert not r
            assert factorial(n) % zpart(mu) == 0
            x *= v * prod(1 - t**i for i in mu) * (factorial(n) // zpart(mu))
            for i, j in sorted(denom(True, (n, n)) - denom(True, (d, d))):
                x = x * (t**i - T * T * q**j)
            for i in range(d + 1, n + 1):
                x = x * (1 - t ** (2 * i))
            for m, r in bins(mu, n).items():
                res[m] = res.get(m, ctx.constant(0)) + r * x
    print("nonzero cycle differences", sorted(count.items()))
    print("cycle sha256", digest.hexdigest())
    ans = {}
    bad = {}
    for (i, j, h), x in sorted(res.items()):
        if x:
            bad[i, j, h] = x
        m = i + h, j + h
        ans[m] = ans.get(m, ctx.constant(0)) + x * t**h * q ** (n // 2 - h)
    obstruction(n, bad)
    print("off balance nonzero", len(bad), "ordered representatives")
    for i in range(1, n + 1):
        for j in range(i + 1):
            if i + j <= n:
                assert (i, j) in ans or i + j <= 2
    for k, x in ans.items():
        assert not x, k
    assert not any(ans.values())
    print("ALL PASS", n, len(ans))
    return bad


def coefficient():
    X = T * T
    num = (
        q**2
        * t**3
        * X
        * (1 - X)
        * (t**2 - X)
        * (t**4 - X)
        * (1 - t)
        * (1 - t**3)
        * (t - q)
        * (1 - q * X)
    )
    den = (1 - q) * prod(
        t ** (2 * i - 1) - q**j * X
        for i in range(1, 4)
        for j in range(1, (3, 2, 1)[i - 1] + 1)
    )
    return num, den


def scalar_den(n):
    return prod(1 - t ** (2 * i) for i in range(1, n + 1)) * prod(
        t**i - q**j * T * T for i, j in sorted(denom(True, (n, n)))
    )


def cubic(diffs):
    num, den = coefficient()
    for mu, f in diffs.items():
        if sum(mu) < 3:
            assert not f
        if sum(mu) == 3:
            assert den * f * prod(1 - t**i for i in mu) == (-1) ** len(
                mu
            ) * q * num * scalar_den(3) * prod(1 - q**i for i in mu), mu
    print("PASS first nonzero cycle difference at third order")


def obstruction(n, bad):
    num, den = coefficient()
    rem = {m: r for m, r in bad.items() if m[0] + m[1] + 2 * m[2] <= 4}
    factor = scalar_den(n) * factorial(n) * prod(1 - q**i for i in range(1, n + 1))
    c, r = divmod(factor, den)
    assert not r
    assert rem == {(1, 1, 1): q * num * c, (2, 2, 0): -t * num * c}
    print("PASS off balance leading term at fourth order")


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    assert n >= 4
    solve(n)
