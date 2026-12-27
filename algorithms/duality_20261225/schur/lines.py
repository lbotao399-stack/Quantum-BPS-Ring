"""Compare the Wilson and flux integrals by finite character calculations."""

from collections import Counter
from functools import cache
from math import factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "root_collision_20261224"))
from roots import cartan, orbits


def integral(family, rank, node, magnetic):
    """Keep all Dynkin labels, including the abelian charge of the centralizer."""
    matrix = cartan(family, rank)
    simple = tuple(zip(*matrix, strict=True))
    active = [i for i in range(rank) if not magnetic or i != node]
    # Electric pair via orthogonality. Magnetic pair via the Weyl group of the Levi.
    seed = tuple(
        int(i in active) + int(not magnetic and i == node) for i in range(rank)
    )
    letters = [[], []]
    for orbit in orbits(matrix):
        for root in orbit:
            charged = abs(root[node]) if magnetic else 0
            assert charged in (0, 1)
            letters[charged].append(
                tuple(
                    sum(x * y for x, y in zip(row, root, strict=True)) for row in matrix
                )
            )

    @cache
    def fold(v):
        sign = 1
        while True:
            for i in active:
                if v[i] == 0:
                    return (), 0
                if v[i] < 0:
                    v = tuple(a - v[i] * b for a, b in zip(v, simple[i], strict=True))
                    sign = -sign
                    break
            else:
                return v, sign

    @cache
    def step(s, cycle):
        k, charged = cycle
        out = Counter() if charged else Counter({s: rank})
        for root in letters[charged]:
            v, sign = fold(tuple(x + k * y for x, y in zip(s, root, strict=True)))
            if sign:
                out[v] += sign
        return tuple((v, m) for v, m in out.items() if m)

    @cache
    def expand(cycles):
        if not cycles:
            return {seed: 1}
        out = Counter()
        for old, coeff in expand(cycles[:-1]).items():
            for weight, mult in step(old, cycles[-1]):
                out[weight] += coeff * mult
        return {v: m for v, m in out.items() if m}

    def inner(left, right):
        a, b = expand(tuple(sorted(left))), expand(tuple(sorted(right)))
        if len(a) > len(b):
            a, b = b, a
        return sum(m * b.get(v, 0) for v, m in a.items())

    def measure(cycles):
        left, right = [], []
        left_degree = right_degree = 0
        for c in reversed(cycles):
            if left_degree <= right_degree:
                left.append(c)
                left_degree += c[0]
            else:
                right.append(c)
                right_degree += c[0]
        ans = inner(left, right)
        if left_degree + right_degree <= 6:
            assert ans == inner(cycles[::2], cycles[1::2])
        return ans

    def clear():
        for func in (expand, step, fold):
            func.cache_clear()

    return len(letters[1]) // 2, measure, clear


@cache
def single(cap, cycle):
    k, charged = cycle
    # s^k and x^k in the k-th Adams operation. A negative letter stays negative.
    if charged:
        numerator = ((1, 0, -1), (2, 1, 1), (2, -1, 1), (3, 0, -1))
    else:
        numerator = ((1, 1, 1), (1, -1, 1), (2, 0, -2))
    out = Counter()
    for i, j, c in numerator:
        for d in range(k * i, cap + 1, 2 * k):
            out[d, k * j] += c
    return tuple(sorted(out.items()))


def calculate(family, rank, node, magnetic, cap):
    pairs, measure, clear = integral(family, rank, node, magnetic)
    kinds = range(2 if magnetic else 1)
    cycles = [(k, a) for k in range(1, cap + 1) for a in kinds]
    common = factorial(cap)
    total = Counter()

    def visit(parts, start, room, poly, order):
        assert common % order == 0
        m = (common // order) * measure(parts)
        if m:
            for v, c in poly.items():
                total[v] += m * c
        for i in range(start, len(cycles)):
            cycle = cycles[i]
            k = cycle[0]
            if k > room:
                break
            new = Counter()
            for (a, b), c in poly.items():
                for (d, e), f in single(cap, cycle):
                    if a + d > cap:
                        break
                    new[a + d, b + e] += c * f
            visit(
                parts + (cycle,), i, room - k, new, order * k * (parts.count(cycle) + 1)
            )

    visit((), 0, cap, {(0, 0): 1}, 1)
    clear()
    assert all(c % common == 0 for c in total.values())
    result = {v: c // common for v, c in total.items() if c}
    assert result[0, 0] == 1
    for (i, j), c in result.items():
        assert (i + j) % 2 == 0 and result[i, -j] == c
    return pairs, result


def compare(family, rank, cap):
    dual = {"B": "C", "C": "B"}.get(family, family)
    roots = set().union(*orbits(cartan(family, rank)))
    for node in range(rank):
        if max(v[node] for v in roots) != 1:
            continue
        _, electric = calculate(dual, rank, node, False, cap)
        pairs, magnetic = calculate(family, rank, node, True, cap)
        assert magnetic == electric, (
            family,
            rank,
            node,
            sorted(magnetic.items() ^ electric.items())[:25],
        )
        values = [
            electric.get((i, j), 0)
            for i in range(cap + 1)
            for j in range(i % 2, i + 1, 2)
        ]
        print(
            f"{family}{rank} {node + 1} {dual}{rank}",
            pairs,
            cap,
            len(electric),
            *values,
            flush=True,
        )
        yield len(electric)


if __name__ == "__main__":
    print(
        "magnetic node electric charged-pairs cutoff support coefficients-by-degree-nonnegative-flavour"
    )
    cases = [("A", 2, 6), ("B", 3, 7), ("C", 3, 7), ("D", 4, 6), ("E", 6, 7)]
    counts = []
    for f, low, high in cases:
        for n in range(low, high + 1):
            cap = 18 if f in "BC" and n <= 4 else 12
            counts.extend(compare(f, n, cap))
    print("comparisons", len(counts), "nonzero signed entries", sum(counts))
