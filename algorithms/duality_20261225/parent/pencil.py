"""Odd SU tensor matter. Project the power series directly in a Macdonald basis."""

from collections import Counter, defaultdict
from functools import cache, lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import prod

from flint import fmpq as Q


class Projection:
    def __init__(self, q, t):
        self.q, self.t = map(Q, (q, t))

    @cache
    def hook(self, arm, leg):
        q, t = self.q, self.t
        return (1 - q**arm * t ** (leg + 1)) / (1 - q ** (arm + 1) * t**leg)

    @cache
    def norm_factor(self, shape, paired=False):
        return prod(
            (
                self.hook(row - j - 1, sum(h > j for h in shape[i + 1 :]))
                for i, row in enumerate(shape)
                if not paired or i % 2
                for j in range(row)
            ),
            start=Q(1),
        )

    @cache
    def local(self, arm, leg):
        q, t = self.q, self.t
        return (
            (1 - q**arm * t ** (leg - 1))
            * (1 - q ** (arm - 1) * t ** (leg + 1))
            / ((1 - q**arm * t**leg) * (1 - q ** (arm - 1) * t**leg))
        )

    def pieri(self, top, bot):
        # Rains-Warnaar (2.5.9). Works with integral signatures.
        bot = bot + (0,) * (len(top) - len(bot))
        return prod(
            (
                self.local(bot[i] - bot[j], j - i)
                for j, h in enumerate(top)
                if h != bot[j]
                for i in range(j)
                if top[i] == bot[i]
            ),
            start=Q(1),
        )

    @cache
    def column(self, n):
        if n % 2:
            return Q(0)
        if not n:
            return Q(1)
        return (
            self.column(n - 2) * (self.t - self.q * self.t ** (n - 2)) / (1 - self.t**n)
        )

    @cache
    def stable(self, shape):
        if sum(shape) % 2:
            return Q(0)
        if not shape:
            return Q(1)
        m = len(shape)
        base = tuple(h - 1 for h in shape if h > 1)
        blocks = tuple(Counter(base).items())
        val = Q(0)
        for sizes in product(*(range(n + 1) for _, n in blocks)):
            smaller = tuple(
                v
                for (b, n), k in zip(blocks, sizes)
                for v in ([b] * (n - k) + [b - 1] * k)
                if v
            )
            r = sum(sizes)
            if (m - r) % 2 == 0:
                val += (
                    self.pieri(base, smaller)
                    * self.norm_factor(smaller)
                    / self.norm_factor(base)
                    * self.stable(smaller)
                    * self.column(m - r)
                )
            if r:
                other = tuple(h + 1 for h in smaller) + (1,) * (m + r - len(smaller))
                val -= self.pieri(other, base) * self.stable(other)
        return val

    @cache
    def finish(self, shape):
        if shape[-1] < 0:
            return Q(0)
        m = len(shape)
        q, t = self.q, self.t
        return self.stable(tuple(h for h in shape if h)) * prod(
            (
                (1 - t ** (m - i) * q**j) / (1 - t ** (m - i - 1) * q ** (j + 1))
                for i, h in enumerate(shape)
                for j in range(h)
            ),
            start=Q(1),
        )

    @lru_cache(maxsize=40000)
    def elementary(self, shape, n):
        m = len(shape)
        if n < 0:
            return (
                tuple(
                    (tuple(h - 1 for h in alt), c)
                    for alt, c in self.elementary(shape, m + n)
                )
                if n >= -m
                else ()
            )
        if n > m:
            return ()
        blocks = tuple(Counter(shape).items())
        terms = []

        def insert(prefix, pos, left):
            if pos == len(blocks):
                if not left:
                    terms.append((prefix, self.pieri(prefix, shape)))
                return
            h, size = blocks[pos]
            for i in range(max(0, left - m + len(prefix) + size), min(left, size) + 1):
                insert(prefix + (h + 1,) * i + (h,) * (size - i), pos + 1, left - i)

        insert((), 0, n)
        return tuple(terms)

    def e(self, v, n):
        dst = defaultdict(int)
        for (s, j), u in v.items():
            for r, c in self.elementary(s, n):
                dst[r, j] += u * c
        return dst

    def power(self, v, n):
        sign = 1 if n > 0 else -1
        rows = [v]
        for h in range(1, abs(n) + 1):
            dst = defaultdict(int)
            for j in range(1, min(h, len(next(iter(v))[0])) + 1):
                plus(
                    dst,
                    self.e(rows[h - j], sign * j),
                    (-1) ** (j - 1) * (j if h == j else 1),
                )
            rows.append(trim(dst))
        return rows[-1]

    def adams(self, v, n, control):
        # Signs of a,b are external. The vector is traceless.
        q, t = self.q**n, self.t**n
        out = defaultdict(int)
        rat = (1 - t) / (1 - q)
        for sign, coef in [(1, rat), (-1, rat * (q / t) * control**n)]:
            once = self.power(v, sign * n)
            twice = self.power(once, sign * n)
            cycle = self.power(v, sign * 2 * n)
            plus(out, twice, coef / 2, sign * n)
            plus(out, cycle, -coef / 2, sign * n)
            plus(out, twice, coef / 2)
            plus(out, cycle, coef / 2)
            if sign == 1:
                plus(out, self.power(once, -n), -rat * (1 + q / t))
                plus(out, v, rat * (1 + q / t))
        return trim(out)

    def sectors(self, m, k, cut, control=1):
        assert m % 2 and k >= 0 and cut >= 0
        d = 2 * k
        vacuum = {}
        pairs = {}
        for nu in combinations_with_replacement(range(d + cut + 1), m // 2):
            s = tuple(h for h in reversed(nu) for _ in range(2)) + (0,)
            c = self.norm_factor(s, True)
            vacuum[s, sum(nu)] = c
            if nu[-1] <= d:
                pairs[nu] = c * self.finish(tuple(d - h for h in reversed(s)))
        for nu, c in pairs.items():
            assert c == pairs[tuple(d - h for h in reversed(nu))]
        rows = [defaultdict(int) for _ in range(cut + 1)]
        rows[0].update(vacuum)
        values = []
        for order, row in enumerate(rows):
            v = {
                k0: c / max(1, order)
                for k0, c in row.items()
                if c and sum(max(0, h - d) for h in k0[0]) <= 2 * (cut - order)
            }
            val = defaultdict(int)
            for (s, j), c in v.items():
                if s[0] <= d:
                    val[j] += c * self.finish(tuple(d - h for h in reversed(s)))
            values.append(trim(val))
            for n in range(1, cut - order + 1):
                term = self.adams(v, n, control)
                for mult in range(1, (cut - order) // n + 1):
                    plus(rows[order + mult * n], term, mult)
            row.clear()
        return pairs, values


def plus(out, v, weight, shift=0):
    for (s, j), u in v.items():
        out[s, j + shift] += u * weight


def trim(v):
    return {s: u for s, u in v.items() if u}


def differences(m, k, values):
    return [
        (i, j, c - row.get((m - 1) * k - j, 0))
        for i, row in enumerate(values)
        for j, c in sorted(row.items())
        if c != row.get((m - 1) * k - j, 0)
    ]


def receipt(m, k, d, p, control=1):
    pairs, values = p.sectors(m, k, d, control)
    bad = differences(m, k, values)
    if control == 1:
        assert not bad, bad[:1]
    else:
        assert bad
    dig = sha256()
    for row in [pairs] + values:
        dig.update(str(sorted(row.items())).encode())
    print(
        m,
        k,
        d,
        p.q,
        p.t,
        control,
        len(pairs),
        [len(v) for v in values],
        len(bad),
        dig.hexdigest(),
        flush=True,
    )
    return values


if __name__ == "__main__":
    print("m k order q t dual_multiplier pairs nonzero_per_order unequal digest")
    proj = Projection(Q(1, 2), Q(1, 3))
    for case in [
        (3, 1, 8),
        (3, 2, 6),
        (5, 1, 5),
        (5, 2, 4),
        (7, 1, 4),
        (7, 2, 3),
        (9, 1, 3),
        (9, 2, 2),
        (11, 1, 2),
        (13, 1, 1),
    ]:
        receipt(*case, proj)
    broken = receipt(5, 1, 1, proj, 2)
    print("control", differences(5, 1, broken)[0])
    proj = Projection(Q(2, 3), Q(3, 5))
    for case in [(3, 5, 2), (5, 3, 2), (7, 3, 1), (9, 1, 2), (15, 1, 1)]:
        receipt(*case, proj)
