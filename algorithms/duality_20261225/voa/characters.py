"""Weyl coefficients and a twined coefficient on traceless three-colour matrices."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from hall import group, plus


def odd(letter):
    return letter % 4 >= 2


def weight(letter):
    # At each order m these are X_m,Y_m,b_m,c_(m+1).
    level, family = divmod(letter, 4)
    return int(family in (0, 2)), int(family in (1, 2)), level + int(family == 3)


def ghost(letters):
    return sum((0, 0, -1, 1)[s % 4] for s in letters)


@cache
def content(i, j, t, low=0):
    if min(i, j, t) < 0:
        return ()
    if not (i or j or t):
        return ((),)
    out = []
    for s in range(low, 4 * (t + 1)):
        a, b, c = weight(s)
        for suffix in content(i - a, j - b, t - c, s):
            out.append((s,) + suffix)
    return tuple(out)


@cache
def measure(kind):
    if kind == "T":
        # Torus (z,1,z^-1), signed eigenvalues on the adjoint.
        eig = [((0,), 1), ((0,), -1)]
        for e in (1, -1):
            eig.extend([((e,), 1), ((e,), -1), ((2 * e,), -1)])
        # Positive root spaces with eigenvalues z,-z,-z^2.
        den = Counter()
        for k in range(4):
            for part in combinations([1, -1, -2], k):
                w = sum(map(abs, part))
                den[w,] += (-1) ** (k + sum(x < 0 for x in part))
        assert dict(+den) == {(0,): 1} and dict(-den) == {(4,): 1}
        return eig, den
    weights, den = group("A" if kind == "S" else kind)
    weights = weights.copy()
    if kind == "S":
        weights.remove((0, 0, 0))
    return [(w, 1) for w in weights], den


@cache
def factor(kind, m, exterior):
    eig, _ = measure(kind)
    layers = [Counter() for _ in range(m + 1)]
    layers[0][(0,) * len(eig[0][0])] = 1
    for z, s in eig:
        for k in range(m, 0, -1) if exterior else range(1, m + 1):
            for w, d in layers[k - 1].items():
                layers[k][plus(z, w)] += s * d
    return layers[m]


@cache
def coefficient(kind, groups):
    _, steps = measure(kind)
    layers = sorted([factor(kind, n, ext) for n, ext in groups], key=len)
    if not layers:
        return steps[(0,) * len(next(iter(steps)))]
    last = layers.pop()
    values = {(0,) * len(next(iter(steps))): 1}
    for layer in layers:
        upd = defaultdict(int)
        for w, i in values.items():
            for z, s in layer.items():
                upd[plus(w, z)] += s * i
        values = upd
    return sum(
        i * s * last[tuple(-v for v in plus(w, z))]
        for w, i in values.items()
        for z, s in steps.items()
        if s
    )


def multiplicity(kind, letters):
    return coefficient(
        kind, tuple(sorted((n, odd(a)) for a, n in Counter(letters).items()))
    )


def series(kind, i, j, t):
    entries = Counter()
    for letters in content(i, j, t):
        entries[ghost(letters)] += multiplicity(kind, letters)
    return dict(sorted(entries.items()))


def euler(terms):
    return sum((1 - 2 * (k % 2)) * d for k, d in terms.items())


if __name__ == "__main__":
    for i, j, t in [
        (2, 2, 2),
        (3, 2, 2),
        (3, 3, 2),
        (4, 2, 2),
        (4, 3, 2),
        (3, 3, 3),
        (3, 3, 4),
        (2, 2, 6),
    ]:
        for kind in ("S", "T", "B", "C"):
            tab = series(kind, i, j, t)
            print(kind, i, j, t, "ghost", tab, "trace", euler(tab))
