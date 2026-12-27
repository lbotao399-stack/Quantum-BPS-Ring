"""Exact scalar kernels of rooted cubic product forests, in the ordered edge convention.

Write (AB) for a triangle, ((AB)(AB)) for the fork. Trees are depth first with
an internal child before a terminal and A before B when both are terminals.
For each tree give the two components of its root injection, then the single A
injection for the forest. Use Fraction or int. Derivatives are pairs of powers
per leaf, in the displayed order, left to right and then tree to tree.
No vertex, field dictionary, colour, or graph automorphism factors are included.
"""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, prod


@lru_cache(maxsize=16384)
def rising(x, n):
    return prod(range(x, x + n))


def beta(a, b, x, y):
    return Q(rising(a, x) * rising(b, y), rising(a + b, x + y))


def parse(word):
    """Return ordered children or a leaf. Reject a zero parallel pair."""
    it = iter(word)

    def read():
        a = next(it, None)
        if a in ("A", "B"):
            return a
        if a != "(":
            raise ValueError(word)
        lft, rgt = read(), read()
        if (
            next(it, None) != ")"
            or isinstance(lft, str)
            and (isinstance(rgt, tuple) or lft != "A" or rgt != "B")
        ):
            raise ValueError("use depth-first lexicographic edge order in " + word)
        return lft, rgt

    result = read()
    if not isinstance(result, tuple) or next(it, None) is not None:
        raise ValueError(word)
    return result


def det(u, v):
    return u[0] * v[1] - u[1] * v[0]


def vertex(total, powers):
    """Integrate the two updated branch fractions and the signed difference."""
    a, b, c, d = total
    i, j, k, h = powers
    if i and not a or j and not b or k and not c or h and not d:
        return Q(0)
    diff = Q(a + i, a + b + i + j) - Q(c + k, c + d + k + h)
    return diff * beta(a, b, i, j) * beta(c, d, k, h)


def mul_linear(poly, coefficients):
    out = defaultdict(Q)
    for degrees, c in poly.items():
        for i, d in enumerate(coefficients):
            if d:
                row = (
                    degrees
                    if not i
                    else degrees[: i - 1] + (degrees[i - 1] + 1,) + degrees[i:]
                )
                out[row] += c * d
    return {row: c for row, c in out.items() if c}


class Forest:
    def __init__(self, words):
        self.trees = []
        self.leaves = []
        self.counts = []

        def visit(node, i, path):
            if isinstance(node, str):
                self.leaves.append((i, int(node == "B"), path))
                return (int(node == "A"), int(node == "B"))
            k = len(self.counts)
            self.counts.append(None)
            a, c = visit(node[0], i, path + ((k, 0),))
            b, d = visit(node[1], i, path + ((k, 1),))
            self.counts[k] = (a, b, c, d)
            return a + b, c + d

        for i, w in enumerate(words):
            self.trees.append(visit(parse(w), i, ()))
        self.n = len(self.counts)
        self.m = len(self.trees)

    def undifferentiated(self):
        """Single-tree coefficient of det(root, A)^n at zero displacement."""
        if self.m != 1:
            raise ValueError("this shortcut is for one tree")
        return prod(vertex(row, (0, 0, 0, 0)) for row in self.counts) / (
            factorial(self.n + 1) * factorial(self.n)
        )

    def kernel(self, roots, source, orders=(), *, displacement=False, divided=False):
        """Insert products of positive currents, or negative for displacements.

        With divided=True return Taylor coefficients, including all multi-index
        factorials. No polynomial interpolation is needed at rational sources.
        """
        if len(roots) != self.m or any(len(r) != 2 for r in (*roots, source)):
            raise ValueError("one two-component momentum per tree and one at A")
        roots = tuple(tuple(Q(v) for v in r) for r in roots)
        source = tuple(Q(v) for v in source)
        if not orders:
            orders = [(0, 0)] * len(self.leaves)
        if len(orders) != len(self.leaves) or any(
            len(k) != 2 or any(not isinstance(t, int) or t < 0 for t in k)
            for k in orders
        ):
            raise ValueError("one nonnegative pair of dot degrees per leaf")
        dets = {(0,) * self.m: Q(1)}
        for root, (a, b) in zip(roots, self.trees):
            coeff = [det(root, x) for x in (source,) + roots]
            for _ in range(a + b - 1):
                dets = mul_linear(dets, coeff)
        # First two powers are components of U. Then powers of a,1-a,
        # the four fractions at each vertex, and the common simplex z.
        bi = 2 + 2 * self.m
        zi = bi + 4 * self.n
        expansion = {(0,) * (zi + self.n): Q(1)}
        normalization = Q(
            1, factorial(self.n + 1) * prod(factorial(a + b - 1) for a, b in self.trees)
        )
        for (i, kind, path), degrees in zip(self.leaves, orders):
            for component, k in enumerate(degrees):
                if not k:
                    continue
                if divided:
                    normalization /= factorial(k)
                if displacement:
                    normalization *= (-1) ** k
                positions = tuple(bi + 4 * v + 2 * kind + side for v, side in path)
                choices = [(roots[i][component], (2 + 2 * i + kind,) + positions)]
                for j, (v, _) in enumerate(path):
                    choices.append((2 * kind - 1, (component, zi + v) + positions[j:]))
                for _ in range(k):
                    updated = defaultdict(Q)
                    for exponents, c in expansion.items():
                        for weight, idx in choices:
                            if not weight:
                                continue
                            new = list(exponents)
                            for u in idx:
                                new[u] += 1
                            updated[tuple(new)] += weight * c
                    expansion = {row: c for row, c in updated.items() if c}

        @lru_cache(maxsize=4096)
        def coupled(p, q, ab):
            poly = dets
            for j, h in enumerate((p, q)):
                coeff = [r[j] for r in (source,) + roots]
                for _ in range(h):
                    poly = mul_linear(poly, coeff)
            return sum(
                c
                * prod(
                    beta(a, b, d[i] + ab[2 * i], ab[2 * i + 1])
                    for i, (a, b) in enumerate(self.trees)
                )
                for d, c in poly.items()
            )

        answer = Q(0)
        for row, c in expansion.items():
            for v, counts in enumerate(self.counts):
                j = bi + 4 * v
                c *= vertex(counts, row[j : j + 4])
                if not c:
                    break
            if not c:
                continue
            powers = row[zi:]
            c *= Q(prod(factorial(j) for j in powers), rising(self.n + 2, sum(powers)))
            answer += c * coupled(row[0], row[1], row[2:bi])
        return normalization * answer


if __name__ == "__main__":
    for word in ("(AB)", "((AB)A)", "(((AB)A)A)", "(((AB)B)A)", "((AB)(AB))"):
        print(word, Forest([word]).undifferentiated())
    fork = Forest(["((AB)(AB))"])
    for j in ((1, 0), (0, 1)):
        print(
            "fork positive first spoke",
            j,
            fork.kernel([(1, 0)], (0, 1), [j] + [(0, 0)] * 3),
        )
