"""Compare gauge-theory Wick contractions before imposing Schur kinematics."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, factorial, prod
from pathlib import Path
from subprocess import check_call, check_output
from tempfile import TemporaryDirectory


def graphs(n):
    """All labelled arrays with vertex degrees four and no self contractions."""
    pairs = list(combinations(range(n), 2))
    left = [4] * n

    def assign(edge):
        if edge == len(pairs):
            if not any(left):
                yield ()
            return
        i, j = pairs[edge]
        for k in range(min(left[i], left[j]) + 1):
            if j == n - 1 and k != left[i]:
                continue
            left[i] -= k
            left[j] -= k
            for tail in assign(edge + 1):
                yield (k,) + tail
            left[i] += k
            left[j] += k

    return list(assign(0))


def orbits(n):
    pairs = list(combinations(range(n), 2))
    moves = [
        tuple(pairs.index(tuple(sorted((s[i], s[j])))) for i, j in pairs)
        for s in permutations(range(n))
    ]
    todo = set(graphs(n))
    while todo:
        g = min(todo)
        orb = {tuple(g[i] for i in m) for m in moves}
        assert orb <= todo
        todo -= orb
        yield g, orb


def pentad():
    pairs = list(combinations(range(5), 2))
    result = {}
    for p in permutations(range(5)):
        edges = {tuple(sorted((p[i - 1], p[i]))) for i in range(5)}
        key = tuple(int(e in edges) for e in pairs)
        sign = (-1) ** sum(p[i] > p[j] for i, j in pairs)
        assert result.setdefault(key, sign) == sign
    assert len(result) == 12
    return result


def square(poly):
    out = Counter()
    for m, i in poly.items():
        for n, j in poly.items():
            out[tuple(a + b for a, b in zip(m, n))] += i * j
    return out


def compute(binary, n):
    data = list(orbits(n))
    inp = "".join(" ".join(map(str, (n,) + g)) + "\n" for g, _ in data)
    out = check_output([binary], input=inp, text=True).splitlines()
    signed = {}
    print(f"points={n} labelled={sum(len(o) for _, o in data)} orbits={len(data)}")
    for line, (g, orb) in zip(out, data, strict=True):
        nums = list(map(int, line.split()))
        scale = Fraction(24**n, 3**n * 2 ** (2 * n) * prod(factorial(m) for m in g))
        b, c = nums[: 4 * n + 1], nums[4 * n + 1 :]
        assert len(b) == len(c)
        assert all(b[k] == (-1) ** (n + k) * c[k] for k in range(len(c)))
        diff = tuple(
            scale * (sum(comb(j, k) * b[j] for j in range(k, len(b))) - c[k])
            for k in range(len(b))
        )
        while diff and not diff[-1]:
            diff = diff[:-1]
        for graph in orb:
            signed[graph] = diff

        def value(poly, colour):
            return scale * sum(a * colour**i for i, a in enumerate(poly))

        print(
            "".join(map(str, g)),
            len(orb),
            value(b, 7),
            value(c, 6),
            "diff(2r)",
            *(map(str, diff) if diff else ["0"]),
        )
    return signed


def main():
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / "ribbons"
        check_call(
            [
                "c++",
                "-O3",
                "-std=c++17",
                str(Path(__file__).with_name("ribbons.cpp")),
                "-o",
                str(binary),
            ]
        )
        for n in [2, 3, 4, 5]:
            result = compute(binary, n)
            if n < 5:
                assert not any(result.values())
            else:
                predicted = square(pentad())
                assert set(predicted) <= set(result)
                mult = next(result[g] for g, v in predicted.items() if v == 1)
                assert mult == (0, -192, -64, 240, 80, -48, -16)
                assert len(result) == 158
                for key, poly in result.items():
                    s = predicted[key]
                    assert poly == (tuple(s * a for a in mult) if s else ())
                print(
                    "square",
                    sorted(Counter(predicted.values()).items()),
                    "multiple",
                    *map(str, mult),
                )


if __name__ == "__main__":
    main()
