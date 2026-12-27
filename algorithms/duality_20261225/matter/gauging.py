"""Two distinct matter integrals for the complete h=2 cochain spaces."""

from collections import Counter
from itertools import combinations
from exceptional import exceptional_report


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def times(n, x):
    return tuple(n * a for a in x)


def convolve(x, y):
    out = Counter()
    for a, i in x.items():
        for b, j in y.items():
            if a[0] + b[0] <= 4:
                out[add(a, b)] += i * j
    return out


def integrate(magnetic, adj=None, second=None):
    if magnetic:
        defining = [(1,), (-1,)]
    else:
        defining = [(1, 0), (0, 1), (-1, -1)]
    zero = times(0, defining[0])
    unit = (0, 0, 0) + zero
    roots = [add(i, times(-1, j)) for i, j in combinations(defining, 2)]
    result = Counter({unit: 1})
    if magnetic:
        for h, data in enumerate((adj, second), start=1):
            for w, count in data.items():
                result[2 * h, 0, 0, w] = count
    for degree in (1, 3):
        for w in defining:
            for sign in (1, -1):
                power = (degree, 0, (3 if magnetic else 1) * sign) + times(sign, w)
                factor = {times(i, power): 1 for i in range(4 // degree + 1)}
                for _ in range(1 if magnetic else 6):
                    result = convolve(result, factor)

    def extract(terms):
        denominator = Counter({unit: 1})
        for root in roots:
            denominator = convolve(denominator, {unit: 1, (0, 0, 0) + root: -1})
        dims = Counter()
        for key, amount in terms.items():
            dims[key[:3]] += amount * denominator[(0, 0, 0) + times(-1, key[3:])]
        assert all(x >= 0 for x in dims.values())
        return +dims

    plain = extract(result)
    for degree in (2, 4):
        for w in roots + [times(-1, x) for x in roots] + [zero] * len(zero):
            for number in (-1, 1):
                result = convolve(result, {unit: 1, (degree, number, 0) + w: 1})
    dims = extract(result)
    print(
        "magnetic" if magnetic else "electric",
        "without ghosts at 2",
        sorted((c, x) for (h, g, c), x in plain.items() if h == 4),
    )
    print("all cochains", sorted(dims.items()))
    assert all(g == 0 or (h == 4 and abs(g) == 1) for h, g, c in dims)
    return dims


if __name__ == "__main__":
    electric = integrate(False)
    magnetic = integrate(True, *exceptional_report())
    for data, expect in ((electric, (36, 739, 36)), (magnetic, (4, 675, 4))):

        def sector(c):
            return tuple(data[4, g, c] for g in (-1, 0, 1))

        totals = tuple(sum(sector(c)[j] for c in (-6, 0, 6)) for j in range(3))
        assert totals == expect
        assert {c for h, g, c in data if h == 4} <= {-6, 0, 6}
        assert sector(0) == ((36, 739, 36) if data is electric else (2, 671, 2))
        assert sector(6) == sector(-6) == ((0, 0, 0) if data is electric else (1, 2, 1))
        assert totals[1] - totals[0] - totals[2] == 667
        assert data[3, 0, -3] == data[3, 0, 3] == 20
        assert data[2, 0, 0] == 36
        print("total", totals, "Euler coefficient", totals[1] - totals[0] - totals[2])
