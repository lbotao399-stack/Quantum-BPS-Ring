"""Finite Schur series via theta products and independent Weyl characters."""

from collections import Counter, defaultdict
from functools import cache
from math import prod, factorial
from flint import fmpq, fmpq_series as Series, ctx
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import lines

# u=w^6, p=w^22, v=w^16. Keep through w^72.
power, period, cap = 6, 22, 72
K = 6
ctx.cap = cap + 16 * power + 1
unit = Series([1])
zero = Series([])
w = Series([0, 1])


def mul(f, g):
    return tuple(sum((f[i] * g[j - i] for i in range(j + 1)), zero) for j in range(K))


def inv(f):
    g = [f[0].inv()]
    for j in range(1, K):
        g.append(-g[0] * sum((f[i] * g[j - i] for i in range(1, j + 1)), zero))
    return tuple(g)


def exp_series(k):
    return tuple(unit * fmpq(k**j, factorial(j)) for j in range(K))


@cache
def theta(t, s, k):
    # theta(s*w^t*exp(k*z)), factoring w^v z^d with v,d explicit
    if t < 0:
        d, v, f = theta(-t, s, -k)
        return d, v + t, mul(tuple(x * (-s) for x in exp_series(k)), f)
    assert t < period
    f = exp_series(0)
    d = int(t == 0 and s == 1)
    for u, a in ((t, k), (period - t, -k)):
        for m in range(u, ctx.cap, period):
            if m == 0 and s == 1:
                b = tuple(
                    -unit * fmpq(a ** (j + 1), factorial(j + 1)) for j in range(K)
                )
            else:
                b = tuple(
                    (unit if not j else zero) - s * (w**m) * c
                    for j, c in enumerate(exp_series(a))
                )
            f = mul(f, b)
    return d, 0, f


@cache
def atom(data):
    kind, j, a, b, h = data
    s = (-1) ** h
    m, t = divmod(a * power // 2 + b * period // 2, period)
    k = 1
    if t > period // 2:
        t = period - t
        k = -1
    if kind == "L":
        if j == 0 and k < 0:
            return -atom_L(t, s, j) - 1 - m + b * fmpq(1, 2)
        z = atom_L(t, s, j) * (-1 if k < 0 and j % 2 == 0 else 1)
        return z - m + b * fmpq(1, 2) if j == 0 else z

    v = power
    d = 0
    f = exp_series(0)
    for i in (1, -1):
        e, q, g = theta(i * t, s, k * i)
        r, offset, a0 = theta(power + i * t, s, k * i)
        v += q - offset
        d += e - r
        f = mul(mul(f, g), inv(a0))
    assert v >= 0 and d <= j < d + K, (data, d, v)
    return f[j - d] * w**v


def atom_L(t, s, j):
    # positive order coefficients or L shifted to the centre of the period
    _, _, f = theta(t, s, 1)
    inverse = inv(f)
    return sum((i * f[i] * inverse[j + 1 - i] for i in range(1, j + 2)), zero) - (
        fmpq(1, 2) if not j else 0
    )


def residue_series(rank, d, ns):
    E = prod(1 - w**i for i in range(period, ctx.cap, period))
    C = E**2 / theta(power, 1, 1)[2][0]
    mult = (C**rank) * (2 * rank) / ((2**rank) * factorial(rank))

    @cache
    def evaluate(m):
        if not m:
            return unit
        return evaluate(m[:-1]) * atom(m[-1])

    z = defaultdict(lambda: zero)
    for (a, b, h, f, m), x in d.items():
        assert len([1 for k in m if k[0] == "R"]) == rank * rank
        assert a * power + b * period >= 0
        key = (a * power + b * period) // 2, h, f
        z[key] = z[key] + evaluate(m) * fmpq(x.numerator, x.denominator)
    ans = {}
    for n in ns:
        num = sum(
            (
                w ** (n * i) * ((-1) ** (h * n)) * n**f * value
                for (i, h, f), value in z.items()
            ),
            zero,
        )
        t = mult * num / (1 - w ** (2 * period * n)) ** rank
        shift = power * rank**2
        assert t.prec > cap + shift and all(t[j] == 0 for j in range(shift)), (
            t.prec,
            shift,
            t.valuation(),
            t.coeffs()[:shift],
        )
        ans[n] = tuple(t[j + shift] for j in range(cap + 1))
    return ans


def direct(g, r, parts):
    _, measure, clear = lines.integral(g, r, None, False)
    total = {p: Counter() for p in parts}

    @cache
    def letters(k):
        a = Counter()
        for i, c in ((power, 1), (period - power, 1), (period, -2)):
            for j in range(i * k, cap + 1, period * k):
                a[j] += c
        return a

    def visit(part, left, poly, factor):
        for p, row in total.items():
            c = measure(tuple((j, 0) for j in sorted(part + p)))
            if c:
                for i, m in poly.items():
                    row[i] += fmpq(m * c, factor)
        for k in range(part[-1] if part else 1, left // power + 1):
            f = Counter()
            for j, n in letters(k).items():
                for i, m in poly.items():
                    if i + j <= cap:
                        f[i + j] += m * n
            visit(part + (k,), left - power * k, f, factor * k * (part.count(k) + 1))

    visit((), cap, {0: 1}, 1)
    clear()
    return {p: tuple(a[j] for j in range(cap + 1)) for p, a in total.items()}


def compare(r, g, d):
    """Check each side including the Cartan term and the vacuum."""
    ns = range(1, 13)
    f = residue_series(r, d, ns)
    parts = (
        [()] + [(n,) for n in ns] + [(i, j) for i in range(1, 5) for j in range(i, 5)]
    )
    z = direct(g, r, parts)
    for n in ns:
        for j in range(cap + 1):
            p = z[(n,)][j] - r * z[()][j]
            assert f[n][j] == p, (g, r, n, j, f[n][j], p)
    assert all(fmpq(x).q == 1 for vv in z.values() for x in vv)
    print(g, "at w^72", *(int(z[(n,)][cap]) for n in ns))
    return z


def haar():
    """Check the root-pair count by projection in Dynkin coordinates."""
    for r in range(3, 13):
        values = []
        for g in "BC":
            _, measure, clear = lines.integral(g, r, None, False)
            row = []
            for n in range(1, 2 * r + 3):
                # # positive roots of coroot height n from degrees 2,4,...,2r.
                assert measure(((n, 0),)) == min(r, n // 2)
                if n <= r:
                    k = n // 2
                    got = measure(((n, 0), (n, 0)))
                    assert got == 3 * k * (k + 1) + n % 2, (g, r, n, got)
                else:
                    k = max(0, 2 * r - n)
                    m = (k + 1) // 2
                    a = k // 2
                    expected = 3 * r * r - (6 * r - 4) * m + 3 * m * (m - 1)
                    if g == "B":
                        expected += 2 * a
                    got = measure(((n, 0), (n, 0)))
                    assert got == expected, (r, g, n, got, expected)
                    row.append(got)
            clear()
            values.append(row)
        print("Haar", r, "difference", *(x - y for x, y in zip(*values, strict=True)))
