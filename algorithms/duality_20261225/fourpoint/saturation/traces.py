"""One-loop trace splitting and joining and the leading charge-one evaluation.

Slots numbered 0 denote Z. Even tensors have two pairs labelled 1,2.
Odd tensors have five alternating labels 1,...,5, including another Z.
"""

from collections import defaultdict
from itertools import combinations, permutations, product
from functools import cache
from math import prod
from sys import argv

from flint import fmpz_mat, fmpz_poly, nmod_mat, fmpq, fmpq_poly

from counts import partitions, multiplicity

if not __debug__:
    raise RuntimeError("enable assertions")


def sign(seq):
    return (-1) ** sum(a > b for a, b in combinations(seq, 2))


def cuts(word, sizes):
    h = 0
    for n in sizes:
        yield word[h : h + n]
        h += n
    assert h == len(word)


@cache
def canonical_loop(a, alternating):
    # Preserve original labels to track the sign of an alternating tensor.
    least, orientation, actual = None, 0, ()
    for w, eps in ((a, 1), (a[::-1], (-1) ** len(a))):
        for j in range(len(w)):
            b = w[j:] + w[:j]
            idx = tuple(min(x, 1) for x in b) if alternating else b
            s = eps * sign([x for x in b if x]) if alternating else eps
            if least is None or idx < least:
                least, orientation, actual = idx, s, b
            elif idx == least and orientation != s:
                orientation = 0
    return least, orientation, tuple(sorted(x for x in actual if x))


def canonical(traces, alternating):
    if alternating:
        a = sorted(canonical_loop(w, True) for w in traces)
        orient = prod(t for w, t, p in a) * sign([x for w, t, p in a for x in p])
        if not orient or any(x[0] == y[0] and len(x[2]) % 2 for x, y in zip(a, a[1:])):
            return (), 0
        k = iter(range(1, 6))
        return tuple(tuple(next(k) if i else i for i in w) for w, s, p in a), orient
    best, orient = None, 0
    for replace in ((0, 1, 2), (0, 2, 1)):
        a = [canonical_loop(tuple(replace[i] for i in w), False) for w in traces]
        b = tuple(sorted(w for w, s, p in a))
        t = prod(s for w, s, p in a)
        if best is None or b < best:
            best, orient = b, t
        elif best == b and orient != t:
            orient = 0
    return best, orient


def words(n, odd):
    for pos in combinations(range(n), 5 if odd else 4):
        if odd:
            w = [0] * n
            for j, i in enumerate(pos, 1):
                w[i] = j
            yield tuple(w)
        else:
            for h in pos[1:]:
                w = [0] * n
                for i in pos:
                    w[i] = 1 if i in (pos[0], h) else 2
                yield tuple(w)


def basis(n, odd):
    result = set()
    for sizes in partitions(n, minimum=2):
        for w in words(n, odd):
            c, eps = canonical(tuple(cuts(w, sizes)), odd)
            if eps:
                result.add(c)
    return sorted(result)


@cache
def geometry(sizes, i, j):
    # Decorate both slots with commutators, then contract two generators.
    terms = []
    for left, right in product([0, 1], repeat=2):
        eps = (-1) ** (left + right)
        marked, others = [], []
        for word in cuts(tuple(range(sum(sizes))), sizes):
            if i not in word and j not in word:
                others.append(word)
                continue
            p = []
            for k in word:
                if k in (i, j):
                    p += [-1, k] if (left if k == i else right) == 0 else [k, -1]
                else:
                    p.append(k)
            start = p.index(-1)
            marked.append(tuple(p[start + 1 :] + p[:start]))
        if len(marked) == 1:
            w = marked[0]
            k = w.index(-1)
            a, b = w[:k], w[k + 1 :]
            terms.append(((*others, a, b), eps))
            terms.append(((*others, a[::-1] + b), eps * (-1) ** len(a)))
        else:
            a, b = marked
            terms.append(((*others, a + b), eps))
            terms.append(((*others, a[::-1] + b), -eps * (-1) ** len(a)))
    out = []
    for loops, s in terms:
        if not any(len(w) == 1 for w in loops):
            out.append((tuple(w for w in loops if w), loops.count(()), s))
    return tuple(out)


def Raction(word, i, j, odd):
    if not word[i] and not word[j]:
        return
    if word[i] != word[j]:
        yield word, 2
        w = list(word)
        w[i], w[j] = w[j], w[i]
        yield w, -2
    if not odd:
        if word[i] == word[j]:
            yield word, 6
        else:
            w = list(word)
            a, b = sorted((word[i], word[j]))
            for k, x in enumerate(word):
                if x == b:
                    w[k] = a
            w[i] = w[j] = b
            yield w, 1


def D2(column, r, odd):
    sizes = tuple(map(len, column))
    x = sum(column, ())
    vec = defaultdict(int)
    for i, j in combinations(range(len(x)), 2):
        for w, c in Raction(x, i, j, odd):
            w = tuple(w)
            for loops, empty, s in geometry(sizes, i, j):
                seq = tuple(tuple(w[k] for k in loop) for loop in loops)
                key, eps = canonical(seq, odd)
                if eps:
                    vec[key] -= c * s * eps * (2 * r) ** empty
    # The matrix in this frame is twice D2.
    return {k: v for k, v in vec.items() if v}


labels = list(combinations(range(4), 2))
phases = [sign(a + labels[5 - j]) for j, a in enumerate(labels)]


@cache
def trace(word):
    a, b = labels[word[0]]
    total = 0
    for start, x, phase in ((a, b, 1), (b, a, -1)):
        for letter in word[1:]:
            i, j = labels[letter]
            if x == i:
                x = j
            elif x == j:
                x = i
                phase *= -1
            else:
                break
        else:
            if x == start:
                total -= phase
    return total


def evaluation(column, odd):
    def at(indices):
        return prod(trace(tuple(indices[i] for i in w)) for w in column)

    if odd:
        return sum(sign(p) * at((0,) + p) for p in permutations(range(5)))
    total = 0
    for i, j in product(range(6), repeat=2):
        m = iter((i, 5 - i))
        h = iter((j, 5 - j))
        total += (
            phases[i]
            * phases[j]
            * prod(
                trace(tuple(next(m) if a == 1 else next(h) if a == 2 else 0 for a in w))
                for w in column
            )
        )
    return total


def rows(r, odd, p=None):
    vectors = basis(2 * (p or r) + 2, odd)
    loc = {v: i for i, v in enumerate(vectors)}
    a = []
    for v in vectors:
        row = {loc[k]: c for k, c in D2(v, r, odd).items()}
        a.append(row)
    start = [evaluation(v, odd) for v in vectors]
    assert any(start) or (odd and p == 1 and not start)
    return a, start


def orbit(matrix, start, p, d):
    # Transposed matrix on the evaluation column, in spanning trace coordinates.
    v = [u % p for u in start]
    table = []
    for _ in range(d):
        v = [sum(c * v[j] for j, c in row.items()) % p for row in matrix]
        table.append(v)
    return nmod_mat(table, p).rank()


def exact(matrix, start, degree):
    # Take a characteristic polynomial on the spanning list. Factor out
    # redundant directions by exact annihilation of the row.
    n = len(start)
    m = fmpz_mat(n, n)
    for i, row in enumerate(matrix):
        for j, v in row.items():
            m[i, j] = v
    char = m.charpoly()
    factors = char.factor()[1]
    v = fmpz_mat([[s] for s in start])

    def vanishes(f):
        current = fmpz_mat(n, 1)
        for c in f.coeffs()[::-1]:
            current = m * current + v * c
        return current == fmpz_mat(n, 1)

    f = fmpz_poly([1])
    for g, e in factors:
        f *= g
    assert vanishes(f)
    for g, e in factors:
        if vanishes(f // g):
            f = f // g
    assert vanishes(f) and f.degree() == degree and f[0]
    d = f.degree()
    g = fmpq_poly([fmpq(x, 2 ** (d - i)) for i, x in enumerate(f.coeffs())])
    return g


def compute(r, odd):
    n = 2 * r + 2
    physical = multiplicity(n, r)[odd]
    stable = multiplicity(n, n)[odd]
    a, v = rows(r, odd)
    print(
        "rank",
        r,
        "odd",
        int(odd),
        "physical",
        physical,
        "stable",
        stable,
        "traces",
        len(a),
        "nonzero",
        sum(x != 0 for x in v),
        flush=True,
    )
    assert len(a) >= stable >= physical
    return physical, a, v


def spectrum(r):
    even, a, v = compute(r, False)
    odd, b, w = compute(r, True)
    matrix = a + [{j + len(a): c for j, c in row.items()} for row in b]
    start = v + w
    total = even + odd
    deg = [orbit(matrix, start, p, total) for p in (1000000007, 1000000009)]
    print("dimensions from first power", *deg, "of", total, flush=True)
    assert deg[0] == deg[1] == total
    if r <= 4:
        for matrix, start, d in ((a, v, even), (b, w, odd)):
            g = exact(matrix, start, d)
            print(
                "factor degrees",
                [(h.degree(), e) for h, e in g.factor()[1]],
                "denominator",
                g.denom(),
                "sum",
                -g[d - 1],
                flush=True,
            )
            if r <= 3:
                print("polynomial", g)


if __name__ == "__main__":
    for r in range(2, (int(argv[1]) if len(argv) > 1 else 6) + 1):
        spectrum(r)
