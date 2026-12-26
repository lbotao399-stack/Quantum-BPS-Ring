"""Schwinger Jacobians and two independent angular-moment sums over Q."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial, prod

from flint import fmpq, fmpq_mat


@cache
def trees(n):
    """Unordered binary trees, no vertex with two identical external spokes."""
    if n == 0:
        return ("A", "B")
    words = set()
    for i in range(n):
        for a, b in product(trees(i), trees(n - 1 - i)):
            if a <= b and not (a == b and a in ("A", "B")):
                words.add("(" + a + b + ")")
    return tuple(sorted(words))


@cache
def forests(n, first=""):
    if not n:
        return ((),)
    return tuple(
        (a,) + tail
        for i in range(1, n + 1)
        for a in trees(i)
        if a >= first
        for tail in forests(n - i, a)
    )


def graph(forest):
    # B grounded, A at row 0. Each right branch is a chord, all left
    # branches and the mark give a spanning tree.
    edges, roots, stack = [], [], []
    for w in forest:
        roots.append(1 + len(edges) // 2)
        for token in w[::-1]:
            if token == "(":
                v = 1 + len(edges) // 2
                edges.extend([(v, stack.pop()), (v, stack.pop())])
                if not stack:
                    roots[-1] = v
                stack.append(v)
            elif token in "AB":
                stack.append(0 if token == "A" else -1)
        assert len(stack) == 1
        stack.clear()
    return edges, roots


def eye(n):
    return fmpq_mat([[int(i == j) for j in range(n)] for i in range(n)])


def incidence(edges, vertices):
    return fmpq_mat([[int(i == u) - int(i == v) for u, v in edges] for i in vertices])


def jacobian(inc, conduct, inverse, drops):
    # Derivatives wrt physical conductances, with both current components.
    r = inc.ncols()
    response = eye(r) - conduct * inc.transpose() * inverse * inc
    return fmpq_mat(
        [
            [response[i, j] * drops[j, k] for j in range(r)]
            for i in range(1, r, 2)
            for k in range(2)
        ]
    ).det()


def local(edges, conduct, injection, w):
    n = len(edges) // 2
    inc = incidence(edges, range(1, n + 1))
    bound = incidence(edges, [0])
    inv = (inc * conduct * inc.transpose()).inv()
    imposed = bound.transpose() * w
    volts = inv * (injection - inc * conduct * imposed)
    drops = inc.transpose() * volts + imposed
    through = (
        bound
        * conduct
        * (
            bound.transpose()
            - inc.transpose() * inv * inc * conduct * bound.transpose()
        )
    )
    return jacobian(inc, conduct, inv, drops), through[0, 0]


def check_forest(forest, sample):
    edges, roots = graph(forest)
    n = len(edges) // 2
    inc = incidence(edges, range(n + 1))
    g = eye(2 * n)
    for i in range(2 * n):
        g[i, i] = fmpq(2 + (sample + 5 * i) % 13, 1 + (2 * sample + 7 * i) % 11)
    lap = inc * g * inc.transpose()
    lap[0, 0] += 1
    inv = lap.inv()
    inject = fmpq_mat(n + 1, 2)
    inject[0, 0] = 7 + sample
    inject[0, 1] = -3
    for i, v in enumerate(roots):
        inject[v, 0] = 2 * i + 1
        inject[v, 1] = 5 + i
    volts = inv * inject
    w = fmpq_mat([[volts[0, 0], volts[0, 1]]])
    direct = jacobian(inc, g, inv, inc.transpose() * volts)
    fixed, c = local(
        edges, g, fmpq_mat([[inject[i + 1, j] for j in range(2)] for i in range(n)]), w
    )
    assert fixed == (1 + c) ** 2 * direct
    # Re-evaluate each tree alone, with basis momentum and potential.
    ct = fmpq(0)
    jt = fmpq(1)
    offset = 0
    for a, root in zip(forest, roots):
        ed, rt = graph((a,))
        size = len(ed) // 2
        source = fmpq_mat(size, 2)
        source[rt[0] - 1, 1] = 1
        block = eye(2 * size)
        for j in range(2 * size):
            block[j, j] = g[2 * offset + j, 2 * offset + j]
        standard, c1 = local(ed, block, source, fmpq_mat([[1, 0]]))
        other, c2 = local(ed, block * 3, source, fmpq_mat([[1, 0]]))
        # In raw coordinates the density at conductance times three acquires
        # 3^(-size) before restoring the coordinate differentials.
        assert c2 == 3 * c1 and other * 3**size == standard
        det = w[0, 0] * inject[root, 1] - w[0, 1] * inject[root, 0]
        jt *= standard * det**size
        ct += c1
        offset += size
    assert ct == c and jt == fixed
    return bool(direct)


def times(p, q):
    a = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            a[i + j] += x * y
    return a


def angle(factors, beta, powers, data, moment):
    # bar{x}_1^j bar{x}_2^(d-j) has index j in the coefficient list.
    base = [1]
    for n, (a, b) in zip(powers, data):
        for _ in range(n):
            base = times(base, [-a, b])
    for j in (0, 1):
        for _ in range(beta[j]):
            base = times(base, [j, 1 - j])
    # At radius one do each conductance integral before averaging all trees.
    for n, (a, b), group in zip(powers, data, factors):
        # A dictionary also keeps degree, since the polynomials are inhomogeneous.
        poly = {(0, 0): Q(1)}
        for u, v, comp in group:
            new = Counter()
            for (i, j), x in poly.items():
                new[i, j] += x * u * (a, b)[comp]
                new[i + 1 - comp, j + comp] += x * v
            poly = new
        # Keep the actual two degrees for the angular projection.
        base_items = (
            {(i, len(base) - 1 - i): x for i, x in enumerate(base)}
            if isinstance(base, list)
            else base
        )
        new = Counter()
        for (i, j), x in poly.items():
            for (k, h), y in base_items.items():
                new[i + k, j + h] += x * y * factorial(n + i + j - 1)
        base = new
    answer = Q(0)
    for (i, j), v in base.items():
        # Expand the translated exponential and integrate powers around S^3.
        holomorphic = Q(
            comb(i + j, i) * moment[0] ** i * moment[1] ** j, factorial(i + j)
        )
        sphere = Q(factorial(i) * factorial(j), factorial(i + j + 1))
        answer += v * holomorphic * sphere
    return answer * factorial(sum(beta) + 1)


def heat(factors, beta, powers, data, moment):
    # First project to fixed injected momentum, then integrate over all
    # conductances by the multivariate beta integral. No angular polynomials.
    total = sum(powers)
    pre = prod((moment[0] * b - moment[1] * a) ** n for n, (a, b) in zip(powers, data))
    pre *= moment[0] ** beta[0] * moment[1] ** beta[1]
    s = Q(0)
    for flags in product((0, 1), repeat=sum(map(len, factors))):
        it = iter(flags)
        coefficient = 1
        for n, (a, b), group in zip(powers, data, factors):
            k = 0
            for u, v, i in group:
                if next(it):
                    coefficient *= v * moment[i]
                    k += 1
                else:
                    coefficient *= u * (a, b)[i]
            coefficient *= factorial(n + k - 1)
        s += Q(
            coefficient * factorial(1 + sum(beta)),
            factorial(1 + total + sum(beta) + sum(flags)),
        )
    return pre * s


def angular_cases():
    count = positive = 0
    for n in range(1, 10):
        for powers in ((n,), (n, 1), (1, n, 2), (2, 1, n, 1)):
            for r in range(5):
                factors = [
                    [(i + 1, -j - 2, (i + j + r) % 2) for j in range((i + r) % 3)]
                    for i in range(len(powers))
                ]
                data = [(i + 1, i * i + 2) for i in range(len(powers))]
                for beta in product(range(4), repeat=2):
                    moment = (r + 2, 3 - r)
                    x = heat(factors, beta, powers, data, moment)
                    y = angle(factors, beta, powers, data, moment)
                    assert x == y
                    positive += bool(x)
                    count += 1
    print("angular moments", count, "nonzero", positive)
    for n in (1, 2, 3, 4):
        args = ([[]] * n, (0, 0), [1] * n, [(0, 1)] * n, (1, 0))
        assert angle(*args) == heat(*args) == Q(1, factorial(n + 1))
        print("disjoint triangles", n, "common", angle(*args), "separate", Q(1, 2) ** n)


if __name__ == "__main__":
    for n in range(1, 7):
        cases = forests(n)
        nonzero = sum(check_forest(f, s) for f in cases for s in (1, 4))
        assert nonzero
        print(
            "order",
            n,
            "single trees",
            len(trees(n)),
            "forests",
            len(cases),
            "direct determinants",
            2 * len(cases),
            "nonzero",
            nonzero,
        )
    angular_cases()
