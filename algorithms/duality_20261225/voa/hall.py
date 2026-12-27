"""Direct commuting-pair differential with one exterior species, no diagonal reduction."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import prod
from random import Random
from flint import nmod_mat


def plus(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sign(p):
    return (-1) ** sum(a > b for a, b in combinations(p, 2))


@cache
def group(kind):
    r = 4 if kind == "D" else 3
    if kind == "A":
        # Endomorphisms of three colours including the scalar summand.
        roots = [
            tuple(int(t == i) - int(t == j) for t in range(r))
            for i, j in product(range(r), repeat=2)
        ]
        return roots, {
            tuple(i - p[i] for i in range(r)): sign(p) for p in permutations(range(r))
        }
    roots = []
    for i, j in combinations(range(r), 2):
        for a, b in product((1, -1), repeat=2):
            roots.append(tuple(a * (u == i) + b * (u == j) for u in range(r)))
    s = {"B": 1, "C": 2, "D": 0}[kind]
    if s:
        for i in range(r):
            for a in (s, -s):
                roots.append(tuple(a * (u == i) for u in range(r)))
    roots.extend([(0,) * r] * r)
    # Twice rho and the signed Weyl alternant.
    rho = tuple(2 * (r - i - 1) + s for i in range(r))
    steps = Counter()
    for p in permutations(range(r)):
        for eps in product((1, -1), repeat=r):
            if kind == "D" and prod(eps) < 0:
                continue
            steps[tuple((rho[i] - eps[i] * rho[p[i]]) // 2 for i in range(r))] += sign(
                p
            ) * prod(eps)
    return roots, steps


@cache
def powers(kind, n, odd):
    roots, _ = group(kind)
    layers = [Counter() for _ in range(n + 1)]
    layers[0][(0,) * len(roots[0])] = 1
    for root in roots:
        for d in range(n, 0, -1) if odd else range(1, n + 1):
            for w, m in layers[d - 1].items():
                layers[d][plus(w, root)] += m
    return layers[n]


def dims(kind, x, y, b):
    _, steps = group(kind)
    a, c, d = sorted(
        [powers(kind, x, False), powers(kind, y, False), powers(kind, b, True)], key=len
    )

    @cache
    def mult(w):
        return sum(s * d[plus(z, w)] for z, s in steps.items())

    return sum(i * j * mult(plus(u, v)) for u, i in a.items() for v, j in c.items())


def diagonal(kind, x, y, b):
    # Monomials on individual planes, with b odd.
    r = 4 if kind == "D" else 3

    @cache
    def count(k, X, Y, B, first, t):
        if not k:
            return int(X == Y == B == 0)
        s = 0
        for i, j, f in product(range(X + 1), range(Y + 1), range(min(B, 1) + 1)):
            v = i, j, f
            if (i + j + f) % 2 != t or v < first or (v == first and f):
                continue
            s += count(k - 1, X - i, Y - j, B - f, v, t)
        return s

    return tuple(
        count(r, x, y, b, (-1, -1, -1), t) for t in range(2 if kind == "D" else 1)
    )


# Formal words modulo rotation and reversal, or alternating paths in a volume.
@cache
def word(w, path=False, oriented=False):
    n = len(w)
    if not n:
        return 0, ""
    b = w.count("b")
    p = (-1) ** (n + b * (b - 1) // 2 + int(path))
    values = {}
    for v, c in [(w, 1)] if oriented else [(w, 1), (w[::-1], p)]:
        for i in range(1 if path else n):
            f = v[:i].count("b")
            t = v[i:] + v[:i]
            z = c * (-1) ** (f * (b - f))
            if values.get(t, z) != z:
                return 0, ""
            values[t] = z
    u = min(values)
    return values[u], u


def columns(x, y, b, path, oriented=False):
    allowed = set()
    for i, j, k in product(range(x + 1), range(y + 1), range(b + 1)):
        if not (i + j + k):
            continue
        for pos in combinations(range(i + j + k), k):
            resting = set(range(i + j + k)) - set(pos)
            for xs in combinations(resting, i):
                a, v = word(
                    "".join(
                        "b" if u in pos else "X" if u in xs else "Y"
                        for u in range(i + j + k)
                    ),
                    path,
                    oriented,
                )
                if a:
                    allowed.add((v, i, j, k))
    words = sorted(allowed)

    @cache
    def make(i, j, k, s, size):
        if i + j + k == 0:
            return [()] if size in (0, -1) else []
        if size == 0:
            return []
        out = []
        for u in range(s, len(words)):
            w, ell, m, n = words[u]
            if i < ell or j < m or k < n:
                continue
            for end in make(i - ell, j - m, k - n, u + n % 2, max(-1, size - 1)):
                out.append((w,) + end)
        return out

    return make(x, y, b, 0, 4 if path else -1)


def replace(words, path, oriented=False):
    result = Counter()
    s = 1
    for i, w in enumerate(words):
        for j, ch in enumerate(w):
            if ch != "b":
                continue
            for t, r in (("XY", 1), ("YX", -1)):
                a, v = word(w[:j] + t + w[j + 1 :], path, oriented)
                if not a:
                    continue
                slots = words[:i] + (v,) + words[i + 1 :]
                odd = [v0 for v0 in slots if v0.count("b") % 2]
                if len(set(odd)) != len(odd):
                    continue
                result[tuple(sorted(slots))] += s * r * a * sign(odd)
            s = -s
    return {v: u for v, u in result.items() if u}


def sample(kind, n, p, rng, b, marked=False):
    def letter():
        a = nmod_mat([[rng.randrange(p) for j in range(n)] for i in range(n)], p)
        if kind == "A":
            return a
        if kind == "C":
            j = nmod_mat(
                [
                    [int(i + n // 2 == s) - int(i == s + n // 2) for s in range(n)]
                    for i in range(n)
                ],
                p,
            )
            return (a + a.transpose()) * j
        return a - a.transpose()

    mats = {"X": letter(), "Y": letter(), **{str(j): letter() for j in range(b)}}

    if marked:
        mats["Z"] = letter()

    @cache
    def value(w):
        return mats[w] if len(w) == 1 else value(w[:-1]) * mats[w[-1]]

    @cache
    def trace(w):
        a = value(w)
        return sum(int(a[j, j]) for j in range(n)) % p

    @cache
    def vol(words, slots):
        if not words:
            return 1
        a = value(words[0])
        z = 0
        for i, j in combinations(range(len(slots)), 2):
            h, k = slots[i], slots[j]
            term = (int(a[h, k]) - int(a[k, h])) * (-1) ** (i + j - 1)
            z += term * vol(words[1:], tuple(x for x in slots if x != h and x != k))
        return z % p

    def calculate(words, path):
        z = 0
        for perm in permutations(range(b)):
            it = iter(map(str, perm))
            w = tuple(
                "".join(next(it) if x == "b" else x for x in word) for word in words
            )
            z += sign(perm) * (vol(w, tuple(range(n))) if path else prod(map(trace, w)))
        return z % p

    return calculate


def check(kind, A, B, p):
    n = {"B": 7, "C": 6, "D": 8}[kind]
    rng = Random(412)
    ranks = [0]
    counts = []
    cochains = []
    raw = []
    prev, prior, out = [], None, None
    for b in range(B + 1):
        x, y = A - b, B - b
        d = dims(kind, x, y, b)
        counts.append(sum(diagonal(kind, x, y, b)))
        cochains.append(d)
        slots = [
            (w, t) for t in range(1 + int(kind == "D")) for w in columns(x, y, b, t)
        ]
        raw.append(len(slots))
        if d:
            rows = []
            for _ in range(d + 4):
                f = sample(kind, n, p, rng, b)
                rows.append([f(w, t) for w, t in slots])
            matrix = nmod_mat(rows, p)
            assert matrix.rank() == d
        if b:
            img = [replace(w, t) for w, t in slots]
            if slots:
                m = nmod_mat(
                    [
                        [
                            image.get(w, 0) if t == v else 0
                            for image, (_, v) in zip(img, slots)
                        ]
                        for w, t in prev
                    ],
                    p,
                )
                if b > 1:
                    assert (prior * m).rank() == 0
                ranks.append((out * m).rank())
                prior = m
            else:
                ranks.append(0)
        prev = slots
        out = matrix if d else None
    ranks.append(0)
    h = [d - ranks[b] - ranks[b + 1] for b, d in enumerate(cochains)]
    assert h == counts, (h, counts)
    print(
        kind,
        A,
        B,
        p,
        "words",
        raw,
        "invariant",
        cochains,
        "ranks",
        ranks[1:-1],
        "Cartan",
        counts,
    )


if __name__ == "__main__":
    for kind, A, B in [
        ("B", 4, 4),
        ("C", 4, 4),
        ("B", 5, 4),
        ("C", 5, 4),
        ("B", 5, 5),
        ("C", 5, 5),
        ("D", 3, 3),
        ("D", 4, 3),
    ]:
        for prime in (1000003, 1000033):
            check(kind, A, B, prime)
