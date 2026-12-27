"""Direct divided-jet split using complete finite-colour matrix cochains."""

from collections import Counter, defaultdict
from functools import cache
from itertools import permutations, product
from math import prod
from random import Random
from flint import nmod_mat
from characters import odd, ghost, content, multiplicity, series, euler
from hall import sign
from towers import rank_test


@cache
def parity(w):
    return sum(odd(i) for i in w) % 2


@cache
def cycle(w, oriented):
    d = len(w)
    k = sum(odd(s) for s in w)
    options = {}
    reps = [(w, 1)]
    if not oriented:
        reps.append((w[::-1], (-1) ** (d + k * (k - 1) // 2)))
    for t, c in reps:
        p = 0
        for i in range(d):
            v = t[i:] + t[:i]
            s = c * (-1) ** (p * (k - p))
            if options.get(v, s) != s:
                return 0, ()
            options[v] = s
            p += odd(t[i])
    u = min(options)
    return options[u], u


@cache
def cycles(letters, oriented):
    if not letters:
        return [()]
    if len(letters) == 1:
        return []
    pieces = sorted(Counter(letters[1:]).items())
    out = set()
    for lengths in product(*(range(k + 1) for s, k in pieces)):
        if not sum(lengths) or sum(lengths) == len(letters) - 2:
            continue
        sub = tuple(s for (s, k), v in zip(pieces, lengths) for _ in range(v))
        rest = tuple(s for (s, k), v in zip(pieces, lengths) for _ in range(k - v))
        tails = cycles(rest, oriented)
        if not tails:
            continue
        for seq in set(permutations(sub)):
            w = (letters[0],) + seq
            s, v = cycle(w, oriented)
            if not s or v != w:
                continue
            for tail in tails:
                if w not in tail or not parity(w):
                    out.add(tuple(sorted((w,) + tail)))
    return sorted(out)


@cache
def differential(a):
    m, f = divmod(a, 4)
    terms = Counter()
    if f == 3:
        # q c_{m+1}=-[c,c]_{m+1}/2
        for i in range(1, m + 1):
            terms[4 * i - 1, 4 * (m + 1 - i) - 1] -= 1
    else:
        for u in range(1, m + 1):
            c = 4 * u - 1
            v = 4 * (m - u) + f
            terms[c, v] -= 1
            terms[v, c] += 1 - 2 * odd(v)
        if f == 2:
            for i in range(m + 1):
                x = 4 * i
                y = 4 * (m - i) + 1
                terms[x, y] += 1
                terms[y, x] -= 1
    return terms


def apply_split(terms, oriented):
    res = Counter()
    s = 1
    for j, w in enumerate(terms):
        for i, a in enumerate(w):
            for new, c in differential(a).items():
                z, u = cycle(w[:i] + new + w[i + 1 :], oriented)
                if not z:
                    continue
                p = terms[:j] + (u,) + terms[j + 1 :]
                odd_words = [v for v in p if parity(v)]
                if len(set(odd_words)) == len(odd_words):
                    res[tuple(sorted(p))] += c * s * z * sign(odd_words)
            if odd(a):
                s = -s
    return {v: k for v, k in res.items() if k}


def sampling(kind, letters, p, rng):
    n = {"S": 3, "B": 7, "C": 6}[kind]

    def letter():
        u = nmod_mat([[rng.randrange(p) for j in range(n)] for i in range(n)], p)
        if kind == "S":
            u[n - 1, n - 1] = -sum(int(u[j, j]) for j in range(n - 1))
            return u
        if kind == "B":
            return u - u.transpose()
        j = nmod_mat(
            [
                [int(i + n // 2 == s) - int(i == s + n // 2) for s in range(n)]
                for i in range(n)
            ],
            p,
        )
        return (u + u.transpose()) * j

    items = sorted(Counter(letters).items())
    letters0 = {}
    factors = []
    for i, k in items:
        if odd(i):
            keys = tuple(i + 100 * j for j in range(k))
            for a in keys:
                letters0[a] = letter()
            factors.append([(i, part, sign(part)) for part in permutations(keys)])
        else:
            letters0[i] = letter()

    @cache
    def matrix(w):
        if len(w) == 1:
            return letters0[w[0]]
        return matrix(w[:-1]) * letters0[w[-1]]

    @cache
    def trace(w):
        m = matrix(w)
        return sum(int(m[i, i]) for i in range(n)) % p

    def value(terms):
        z = 0
        # Canonical exterior order first groups all slots of each species.
        reorder = sign([a for w in terms for a in w if odd(a)])
        for f in product(*factors):
            change = {i: iter(a) for i, a, s in f}
            q = prod(s for i, a, s in f)
            for w in terms:
                q *= trace(tuple(next(change[i]) if i in change else i for i in w))
            z += q
        return reorder * z % p

    return value


def check(kind, i, j, t, p):
    rng = Random(4622)
    basis = defaultdict(list)
    table = {}
    dims = series(kind, i, j, t)
    oriented = kind == "S"
    for letters in content(i, j, t):
        d = multiplicity(kind, letters)
        h = ghost(letters)
        if not d:
            continue
        columns = cycles(letters, oriented)
        mat = nmod_mat(
            [
                [f(w) for w in columns]
                for f in (sampling(kind, letters, p, rng) for _ in range(d + 3))
            ],
            p,
        )
        values, rk = mat.rref()
        assert rk == d, (letters, rk, d)
        for pos in range(d):
            lead = next(j for j in range(len(columns)) if values[pos, j])
            basis[h].append(columns[lead])
        for nc, w in enumerate(columns):
            table[w] = (values, nc, len(basis[h]) - d, d)
    for h, d in dims.items():
        assert len(basis[h]) == d
    last = None
    ranks = Counter()
    for h in range(min(dims), max(dims)):
        m = nmod_mat(dims[h + 1], dims[h], p)
        for k, term in enumerate(basis[h]):
            for w, z in apply_split(term, oriented).items():
                if w not in table:
                    assert (
                        multiplicity(kind, tuple(sorted(a for v in w for a in v))) == 0
                    )
                    continue
                values, nc, begin, d = table[w]
                for a in range(d):
                    m[begin + a, k] = int(m[begin + a, k]) + int(values[a, nc]) * z
        if last is not None:
            assert not (m * last).rank()
        ranks[h] = m.rank()
        last = m
    heights = {h: d - ranks[h - 1] - ranks[h] for h, d in dims.items()}
    twist = euler(series("T" if oriented else kind, i, j, t))
    lower, _ = rank_test(kind, i, j, t, p, target=sum(heights.values()))
    assert all(lower.get(h, 0) == a for h, a in heights.items())
    assert twist == (-1) ** (i + j) * sum(heights.values()) and euler(heights) == euler(
        dims
    )
    print(
        kind,
        i,
        j,
        t,
        p,
        "from",
        min(dims),
        "dimensions",
        list(dims.values()),
        "ranks",
        list(ranks.values()),
        "homology",
        list(heights.values()),
        "index",
        euler(dims),
        "twined",
        twist,
        flush=True,
    )


if __name__ == "__main__":
    for i, j, t in [(2, 2, 2), (3, 2, 2), (3, 3, 2)]:
        for kind in ("S", "B", "C"):
            for p in (1000003, 1000033):
                check(kind, i, j, t, p)

    for kind in ("B", "C"):
        for p in (1000003, 1000033):
            check(kind, 4, 4, 2, p)
            cycle.cache_clear()
            parity.cache_clear()
            cycles.cache_clear()
