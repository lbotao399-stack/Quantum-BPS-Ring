"""Integer ranks of the superpolynomial shear operations in the terminal proof."""

from collections import defaultdict
from math import factorial, gcd, prod
from itertools import product


def labels(n):
    for mask in range(4):
        r = n - mask.bit_count()
        for i in range(r + 1):
            for j in range(r - i + 1):
                yield (i, j, r - i - j, mask)


def monomial(k):
    return (int(k == 0), int(k == 1), int(k == 2), 0 if k < 3 else 1 << (k - 3))


def mul(u, v):
    i, j, k, e = u
    a, b, c, f = v
    return (
        (i + a, j + b, k + c, e | f),
        0 if e & f else -1 if (e & 2 and f & 1) else 1,
    )


def derivative(u, i):
    a, b, c, e = monomial(i)
    x, y, z, f = u
    if i < 3:
        return (x - a, y - b, z - c, f), u[i]
    return (x, y, z, f ^ e), (0 if not f & e else -1 if i == 4 and f & 1 else 1)


def add(basis, old):
    # Sparse fraction-free pivots.
    v = {i: x for i, x in old.items() if x}
    while v:
        i = min(v)
        if i not in basis:
            basis[i] = v
            return True
        w = basis[i]
        m, n = w[i], v[i]
        v = {
            j: x
            for j in w.keys() | v.keys()
            if (x := m * v.get(j, 0) - n * w.get(j, 0))
        }
        if v:
            g = gcd(*v.values())
            v = {j: x // g for j, x in v.items()}
    return False


def action(field):
    # Coordinates of a vector field use left coefficients and left derivatives.
    div = defaultdict(int)
    radial = defaultdict(int)
    for (i, f), val in field.items():
        u, c = derivative(f, i)
        div[u] += val * c * (-1 if i >= 3 and f[3].bit_count() % 2 else 1)
        # q=x^2+y^2+z^2+2LM
        u, c = mul(f, monomial(i if i < 3 else 7 - i))
        radial[u] += val * c * (-2 if i == 4 else 2)
    return ({i: x for i, x in div.items() if x}, {i: x for i, x in radial.items() if x})


def polarize(n):
    # v=a x+b y+c z+eta L+xi M with eta,xi on the left.
    for i, j in product(range(3), range(5)):
        if i == j:
            continue
        fields = defaultdict(lambda: defaultdict(int))
        for f in labels(n - 1):
            g = f[3]
            a = factorial(n - 1) // prod(factorial(u) for u in f[:3])
            if g == 3:
                a = -a
            for coord, source, sgn in [(j, i, 1), (i, j, -1)]:
                m, c = mul(f, monomial(source))
                if not c:
                    continue
                # D_j v = -eta or -xi in the odd directions. Move that
                # parameter past the odd letters of v^(n-1).
                if source >= 3 and g.bit_count() % 2 == 0:
                    c = -c
                fields[m][coord, f] += a * sgn * c
        yield from fields.values()


def qpower(d):
    t = {}
    for mask in (0, 3):
        s = d - int(mask == 3)
        for i in range(s + 1):
            for j in range(s - i + 1):
                a, b, c = i, j, s - i - j
                t[a, b, c, mask] = (
                    (2 if mask else 1)
                    * factorial(d)
                    // (factorial(a) * factorial(b) * factorial(c))
                )
    return {(2 * a, 2 * b, 2 * c, j): x for (a, b, c, j), x in t.items()}


def laplace(pair):
    out = defaultdict(int)
    for f, b in pair.items():
        for i in range(4):
            m, c = derivative(f, i if i < 3 else 4)
            if c:
                v, k = derivative(m, i)
                out[v] += b * c * k * (2 if i == 3 else 1)
    return {f: x for f, x in out.items() if x}


def check(d):
    n = 2 * d
    ns = len(list(labels(n)))
    assert ns == 2 * n * n + 2 * n + 1
    fields, values, divs = {}, {}, {}
    for i in range(5):
        for u in labels(n - 1):
            add(divs, action({(i, u): 1})[0])
    for f in polarize(n):
        div, r = action(f)
        assert not div
        if add(fields, f):
            add(values, r)
    assert len(fields) + len(divs) == 5 * len(list(labels(n - 1)))
    assert len(values) == ns - 1
    q = qpower(d)
    assert add(values, q)
    for _ in range(d):
        q = laplace(q)
    assert q == {(0, 0, 0, 0): factorial(n)}
    print(n, len(fields), ns - 1, len(values), q[0, 0, 0, 0])


if __name__ == "__main__":
    print("degree, fields, shear rank, with radial term, dual evaluation")
    for d in range(2, 11):
        check(d)
