"""Build every two-letter Gram block by expanding the top orthogonal invariant."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import prod, factorial, comb
from flint import fmpz_mat, fmpq as Q


@cache
def pf(ts):
    if not ts:
        return (((), 1),)
    return tuple(
        (((ts[0], j),) + u, (-1) ** k * c)
        for k, j in enumerate(ts[1:])
        for u, c in pf(ts[1 : k + 1] + ts[k + 2 :])
    )


def polynomial(m):
    out = Counter()
    for sub in combinations(range(m), m - 1):
        terms = pf(sub)
        for j, (u, x) in enumerate(terms):
            for k in range(j + 1):
                v, y = terms[k]
                out[tuple(sorted(u + v))] += x * y * (1 + (k != j))
    return {w: c for w, c in out.items() if c}


def spectrum(m):
    n = m - 1
    poly = polynomial(m)
    gram = defaultdict(int)
    blocks = defaultdict(list)
    for e, t in combinations_with_replacement(combinations(range(m), 2), 2):
        blocks[tuple(sorted(set(e) ^ set(t)))].append((e, t))
    total = 0
    # The residual monomial determines the missing pair up to a small parity block.
    # Compute one column from a fixed residual and all ways to restore the degree.
    # A residual contains at most two copies of an entry.
    for word, c in poly.items():
        rep = Counter(word)
        f = prod(factorial(z) for z in rep.values())
        total += f * c * c
        for e, t in combinations_with_replacement(rep, 2):
            if e == t and rep[e] < 2:
                continue
            cut = e, t
            mask = tuple(sorted(set(e) ^ set(t)))
            rem = list(word)
            rem.remove(e)
            rem.remove(t)
            for a, b in blocks[mask]:
                new = tuple(sorted(rem + [a, b]))
                y = poly.get(new, 0)
                if y:
                    mult = (rem.count(a) + 1) * (rem.count(b) + 1 + (a == b))
                    gram[cut, (a, b)] += c * f * y * mult
    assert total == factorial(n + 1)
    trace = n * (n - 1) * total
    dim = n * n * (n * n - 1) // 12
    roots = Counter()
    for entries in blocks.values():
        mat = fmpz_mat(
            [[gram[a, b] * (1 + (b[0] != b[1])) for b in entries] for a in entries]
        )
        for a, b in combinations(entries, 2):
            assert gram[a, b] == gram[b, a]
        for fac, mult in mat.charpoly().factor()[1]:
            assert fac.degree() == 1
            roots[Q(-int(fac[0]) * dim, int(fac[1]) * trace)] += mult
    want = {
        Q(1): 1,
        Q(2 * (n - 2), 3 * (n - 1)): m * (m + 1) // 2 - 1,
        Q(n - 3, 3 * (n - 1)): m * (m + 1) * (m + 2) * (m - 3) // 12,
        Q(4 * n, 3 * (n - 1)): comb(m, 4),
    }
    assert roots == want, (roots, want)
    size = comb(m, 2)
    assert sum(roots.values()) == size * (size + 1) // 2
    pairs = comb(n, 2)

    def diff(p):
        return pairs**p * (sum(v * x**p for x, v in roots.items()) - dim) / dim**p

    assert diff(2) == 0
    expected = Q(4 * (n - 2) * (n + 2) * (n + 3), n**2 * (n - 1) * (n + 1) ** 2)
    assert diff(3) == expected
    print(
        m,
        n,
        len(poly),
        total,
        len(blocks),
        sum(roots.values()),
        sorted(roots.items()),
        diff(3),
        diff(4),
        flush=True,
    )


if __name__ == "__main__":
    print("size degree monomials norm blocks dimension scaled_spectrum differences_6_8")
    for m in [5, 7, 9]:
        spectrum(m)
