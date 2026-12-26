"""Exact scalar moments of products of traces.

Partitions are stored in transpose form.  The four outputs at a given h
multiply the Gaussian binomial [N,h]_(t^2).  In the determinant row there is
an additional t^(N-h).  No rank is fixed in this calculation.
"""

from collections import Counter
from functools import cache
from itertools import chain
from math import factorial

from flint import fmpz_poly as Poly

one = Poly([1])
t = Poly([0, 1])


def partitions(n, top=None):
    if not n:
        yield ()
        return
    for i in range(min(n, top or n), 0, -1):
        for row in partitions(n - i, i):
            yield (i,) + row


@cache
def phi(n):
    return phi(n - 1) * (one - t ** (2 * n)) if n else one


@cache
def choose(n, k):
    if k < 0 or n < k:
        return Poly()
    if k == n or k == 0:
        return one
    return choose(n - 1, k - 1) + choose(n - 1, k).left_shift(k)


def at_rank(h, n):
    """[n,h] with base t^2."""
    return choose(n, h).inflate(2)


@cache
def pieri(col, k):
    """Vertical k-strips using the ordinary Hall-Littlewood Pieri rule."""
    if not col:
        return (((k,), one),) if k else (((), one),)
    out = []
    for j in range(k + 1):
        for tail, f in pieri(col[1:], k - j):
            gap = col[0] + j - (tail[0] if tail else 0)
            if j <= gap:
                out.append(((col[0] + j,) + tail, f * choose(gap, j)))
    return tuple(out)


def add(out, a, c=1):
    for col, f in a.items():
        v = f if c == 1 else f * c
        out[col] = out[col] + v if col in out else v


@cache
def needed(col, group):
    if group == "C":
        return sum(i % 2 for i in col)
    return sum((a - b) % 2 for a, b in zip(col[::2], col[1::2] + (0,)))


def elementary(out, vec, j, c, group, left):
    for col, f in vec.items():
        g = c * f if c != 1 else f
        for dest, coeff in pieri(col, j):
            if group and needed(dest, group) > left:
                continue
            v = g * coeff if not coeff.is_one() else g
            out[dest] = out[dest] + v if dest in out else v


def power(vec, k, group="", left=0):
    """Multiply by the power sum p_k, via Newton identities."""
    a = [vec]
    for n in range(1, k + 1):
        out = {}
        for j in range(1, n + 1):
            elementary(
                out,
                a[n - j],
                j,
                (n if j == n else 1) * (-1) ** (j - 1),
                group,
                left + k - n,
            )
        a.append({col: f for col, f in out.items() if f})
    return a[k]


@cache
def project(col):
    """(row, h, polynomial) for one Hall-Littlewood polynomial."""
    mult = [i - j for i, j in zip(col, col[1:] + (0,))]
    o = sum(mult[::2])
    h = col[0] // 2 if col else 0
    den = one
    for j in mult:
        den = den * phi(j // 2)
    even_odd = all(j % 2 == 0 for j in mult[::2])
    even_even = all(j % 2 == 0 for j in mult[1::2])
    if not (even_odd or even_even):
        return ()
    base, r = divmod(phi(h), den)
    assert not r
    a = []
    if even_odd:
        a.append(("B", h, base.left_shift(o // 2)))
        e = h + int(bool(col) and col[0] % 2)
        a.append(("O", e, (phi(e) // den).left_shift(o // 2)))
        if even_even:
            a.append(("C", h, base))
    if even_even:
        assert o % 2 == 0 and h >= o // 2
        a.append(("D", h, base.left_shift(h - o // 2)))
    return tuple(a)


def moments(vec, rows):
    out = {group: {} for group in rows}
    for col, f in vec.items():
        for group, h, g in project(col):
            if group in rows:
                r = out[group]
                r[h] = r.get(h, 0) + f * g
    return {group: {h: f for h, f in a.items() if f} for group, a in out.items()}


def at(mom, group, n):
    return (
        sum(
            (f * at_rank(h, n)).left_shift(n - h if group == "D" else 0)
            for h, f in mom[group].items()
            if h <= n
        )
        + Poly()
    )


def zpart(a):
    c = 1
    for k, m in Counter(a).items():
        c *= (k**m) * factorial(m)
    return c


def index_moments(cap, dual=False):
    """Cycle moments before multiplication by the letter coefficients."""

    def rec(mu, vec, left, mx, sign, rows):
        yield mu, moments(vec, rows)
        for k in range(min(left, mx), 0, -1):
            # A projection can be omitted once even the remaining boxes
            # cannot repair the odd multiplicities in its moment.
            group = rows if dual else ""
            room = 2 * (left - k)
            if k == 1 and sign == -1:
                x = {}
                elementary(x, vec, 2, 1, group, room)
            else:
                x = power(power(vec, k, group, room + k), k, group, room)
                if k == 1:
                    elementary(x, vec, 2, -1, group, room)
                    x = {c: f for c, f in x.items() if f}
                else:
                    add(x, power(vec, 2 * k, group, room), sign)
                    # The characters are the symmetric and exterior squares.
                    # The coefficients of each are integral in the monic basis.
                    x = {c: f // 2 for c, f in x.items() if f}
            yield from rec(mu + (k,), x, left - k, k, sign, rows)

    for sign, rows in ((1, "C"), (-1, "B" if dual else "BOD")):
        yield from rec((), {(): one}, cap, cap, sign, rows)


def all_powers(n):
    return chain.from_iterable(partitions(k) for k in range(0, 2 * n + 1, 2))
