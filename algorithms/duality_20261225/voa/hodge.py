"""Direct Wick and oscillator checks with real antisymmetric gauge generators.

For the defining trace this strips the common phase and magnitude i/sqrt(2)
from every term of the current. It is restored in the paper's adjoint sign.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product


def plus(a, b, k=1):
    for key, val in b.items():
        a[key] += k * val
        if not a[key]:
            del a[key]
    return a


def normal(word):
    sign = 1
    for i, x in enumerate(word):
        if not odd(x):
            continue
        for y in word[i + 1 :]:
            if x == y:
                return 0, ()
            if odd(y) and x > y:
                sign = -sign
    return sign, tuple(sorted(word))


def odd(x):
    return x[0] in ("b", "p", "c")


def scalar(word):
    out = 1
    for i, x in enumerate(word):
        out *= 1 + x[2] if odd(x) else 1 + word[:i].count(x)
    return out


def representation(n, flavours):
    pairs = list(combinations(range(n), 2))
    mats = [{(i, j): 1, (j, i): -1} for i, j in pairs]

    def bracket(x, y):
        a = Counter()
        for (i, j), u in x.items():
            for (k, ell), v in y.items():
                if j == k:
                    a[i, ell] += u * v
                if ell == i:
                    a[k, j] -= u * v
        return a

    adjoint = []
    for x in mats:
        mat = {}
        for j, y in enumerate(mats):
            b = bracket(x, y)
            for i, key in enumerate(pairs):
                if b[key]:
                    mat[i, j] = b[key]
        adjoint.append(mat)
    if flavours is None:
        return adjoint, adjoint, len(adjoint)
    return (
        adjoint,
        [
            {
                (f * n + i, f * n + j): v
                for (i, j), v in x.items()
                for f in range(flavours)
            }
            for x in mats
        ],
        flavours * n,
    )


def current(adjoint, matter):
    for i, (a, t) in enumerate(zip(adjoint, matter, strict=True)):
        for (j, k), v in t.items():
            yield (("c", i), ("X", j), ("Y", k)), -v
        # a[j,k]=f[ikj], with k the second ghost.
        for (j, k), v in a.items():
            yield (("c", i), ("c", k), ("b", j)), F(-v, 2)


def taylor(x, k):
    name, i = x
    if name == "c":
        if k == 0:
            return None, 0
        return ("p", i, k - 1), F(1, k)
    return (name, i, k), 1


def remove(inputs):
    """Return each allowed contraction, its pole offset and sign."""
    dual = {"X": "Y", "Y": "X", "b": "p", "c": "b"}
    for i, (name, label) in enumerate(inputs):
        sign = -1 if name == "Y" else 1
        tail = inputs[i + 1 :]
        if name in ("b", "c") and sum(odd(x) for x in tail) % 2:
            sign = -sign
        yield (dual[name], label), sign, int(name == "b"), inputs[:i] + tail


def rotate(x):
    name, i, k = x
    return ({"b": "p", "p": "b"}.get(name, name), i, k), (-1 if name == "p" else 1)


def count_nonzero(d):
    return sum(bool(val) for val in d.values())


def run(n, flavours, bound=4):
    ad, matter, dim = representation(n, flavours)
    single = defaultdict(Counter)
    double = defaultdict(Counter)
    for term, m in current(ad, matter):
        for a, r, e, left in remove(term):
            single[a][left, e] += r * m
            for b, t, f, last in remove(left):
                double[a, b][last[0], e, f] += m * r * t

    @lru_cache(None)
    def split(x):
        out = Counter()
        k = x[2]
        for ((a, b), e), value in single[x[:2]].items():
            pole = k + e + 1
            for j in range(pole):
                u, c = taylor(a, j)
                v, d = taylor(b, pole - 1 - j)
                if u is not None and v is not None:
                    s, w = normal((u, v))
                    if s:
                        out[w] += s * value * c * d * (k + 1 if e else 1)
        return {w: c for w, c in out.items() if c}

    @lru_cache(None)
    def rotated(x):
        # Inverse quarter-turn on the argument, forward on the two outputs.
        a, s = rotate(x)
        if odd(x):
            s = -s
        out = Counter()
        for (u, v), c in split(a).items():
            r, i = rotate(u)
            t, j = rotate(v)
            sign, w = normal((r, t))
            out[w] += s * c * i * j * sign
        return dict(out)

    @lru_cache(None)
    def join(x, y):
        out = Counter()
        for (last, e, f), v in double[x[:2], y[:2]].items():
            k = x[2] + y[2] + 1 + e + f
            z, c = taylor(last, k)
            out[z] += v * c * (1 + e * x[2]) * (1 + f * y[2])
        return {w: c for w, c in out.items() if c}

    sizes = {"b": len(ad), "p": len(ad), "X": dim, "Y": dim}
    expected = defaultdict(Counter)
    for name, num in sizes.items():
        for i in range(num):
            for k in range(2 * bound + 2):
                z = name, i, k
                for w, val in rotated(z).items():
                    if max(x[2] for x in w) <= bound:
                        expected[w][z] += val * F(scalar(w), scalar((z,)))
    seen = set()
    for a, b in list(double):
        for i, j in product(range(bound + 1), repeat=2):
            x, y = (*a, i), (*b, j)
            sign, w = normal((x, y))
            data = join(x, y)
            if sign:
                assert data == {
                    z: sign * c for z, c in expected.get(w, {}).items() if c
                }
                if data:
                    seen.add(w)
            else:
                assert not data
    assert seen == {w for w, coeff in expected.items() if count_nonzero(coeff)}

    def act(d, how):
        out = Counter()
        for w, c in d.items():
            left = 1
            for i, x in enumerate(w):
                if how in ("q", "rot"):
                    for terms, a in (split(x) if how == "q" else rotated(x)).items():
                        sign, v = normal(w[:i] + terms + w[i + 1 :])
                        if sign:
                            out[v] += left * sign * c * a
                else:
                    mid = 1
                    for j in range(i + 1, len(w)):
                        y = w[j]
                        for z, a in join(x, y).items():
                            # Moving y next to x, then odd pair removal.
                            sign, v = normal(w[:i] + (z,) + w[i + 1 : j] + w[j + 1 :])
                            if sign:
                                out[v] += left * sign * c * a * (mid if odd(y) else 1)
                        if odd(y):
                            mid = -mid
                if odd(x):
                    left = -left
        return Counter({w: v for w, v in out.items() if v})

    def contract(a, b, d, second):
        out = Counter()
        for i in range(d):
            sign, w = normal(((a, i, 0), (b, i, second)))
            if sign:
                out[w] = sign
        return out

    def invariant(letter, order):
        out = Counter()
        for i, t in enumerate(matter):
            for (j, k), val in t.items():
                sign, w = normal(((letter, i, order), ("X", j, 0), ("Y", k, 0)))
                out[w] += sign * val
        return out

    probes = [contract("b", "p", len(ad), j) for j in range(3)]
    probes += [contract("X", "Y", dim, j) for j in range(1, 4)]
    probes += [invariant(g, j) for g in ("b", "p") for j in range(3)]
    qrot, qs = 0, 0
    record = []
    for word in probes:
        q = act(word, "q")
        s = act(word, "s")
        rot = act(word, "rot")
        assert not act(q, "q") and not act(s, "s") and not act(rot, "rot")
        u = act(q, "rot")
        v = act(s, "q")
        qrot += len(u)
        qs += len(v)
        assert not plus(u, act(rot, "q"))
        diff = plus(v, act(q, "s"))
        record.append((len(diff), sum(value**2 for value in diff.values())))
    assert qrot and qs
    if flavours in (None, n - 2):
        assert not any(x[0] for x in record)
    else:
        assert any(x[0] for x in record)
    print(
        "SO",
        n,
        "adjoint" if flavours is None else f"vectors={flavours}",
        "pairs",
        len(seen),
        "jet max",
        bound,
        "invariants",
        len(probes),
        "nonzero intermediate",
        qrot,
        qs,
        "anomaly terms",
        sum(d for d, _ in record),
        "coefficient square sum",
        sum(a for _, a in record),
    )
    for f in (split, rotated, join):
        f.cache_clear()


if __name__ == "__main__":
    for inputs in (None, 4, 3):
        run(6, inputs)
