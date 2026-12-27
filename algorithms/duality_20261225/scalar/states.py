"""Two free dots, the cubic adjugate, and multiplication before the quotient."""

from collections import Counter
from itertools import permutations, combinations_with_replacement
from math import comb
from pathlib import Path
import sys
from flint import fmpq, fmpq_mat, fmpz_mat
from fibres import powers, units, orthogonal, multiply

if not __debug__:
    raise RuntimeError("enable assertions")

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE / "dressing"), str(HERE.parent / "contour")]
import relations as mixed  # noqa: E402
from cascade import Q, diagram, strip  # noqa: E402


def exchange():
    """Resolve the two dots last on the FCC path, without free-plane symmetrization."""
    z, s, t = map(diagram, ("DCC", "FCC", "FECB"))
    p = z + (0,)
    v = {a + b: i * j for a, i in strip(z, s).items() for b, j in strip(s, t).items()}

    def swap(v, j):
        ans = {}
        for path, h in v.items():
            x, y = path[j : j + 2]
            delta = (
                p[y] - y + path[:j].count(y) - p[x] + x - path[:j].count(x) + (x == y)
            )
            ans[path] = ans.get(path, 0) + h / delta
            if abs(delta) > 1:
                w = path[:j] + (y, x) + path[j + 2 :]
                ans[w] = ans.get(w, 0) + h * (1 - Q(1, delta))
        return {k: x for k, x in ans.items() if x}

    def dots(v):
        return {k[:-2]: x for k, x in v.items() if k[-2:] == (3, 3)}

    assert dots(v) == {(0, 0, 1, 1): Q(1, 15)}
    print("two dots last, same plane", sum(dots(v).values()))
    for j in (1, 2, 3, 4):
        w = swap(v, j)
        assert swap(w, j) == v
        v = w
    assert dots(v) == {
        (0, 0, 1, 1): -Q(1, 360),
        (0, 1, 0, 1): -Q(1, 180),
        (0, 1, 1, 0): -Q(1, 60),
    }
    assert sum(dots(v).values()) == -Q(1, 40)
    print("two dots last, split", *dots(v).values(), "sum", sum(dots(v).values()))


def test_frames(allocation):
    basis = list(powers(5))
    rows = []
    for j, frame in enumerate(orthogonal(), 1):
        term = Counter({(0, 0, 0): 1})
        for n, u in zip(allocation, frame):
            for _ in range(n):
                term = multiply(term, u)
        for a in units:
            coeff = multiply(term, a)
            row = [coeff[t] for t in basis]
            if fmpz_mat(rows + [row]).rank() > len(rows):
                rows.append(row)
        if len(rows) == 21:
            break
    assert len(rows) == 21 and j == 8
    det = fmpz_mat(rows).det()
    assert det
    print("free scalar counts", *allocation, "frames", j, "determinant", det)


def alternating():
    for slots in permutations("xyz"):
        yield slots, 1 if "".join(slots) in ("xyz", "yzx", "zxy") else -1


def highest():
    # Twice the adjugate contraction, then the determinant.
    adj = Counter()
    det = Counter()
    for x, e in alternating():
        q = ("xxx",)
        for i, slot in zip("xyz", x):
            q = mixed.multiply(q, mixed.sorted_word(i, slot))
        det[q] += e
        for y, f in alternating():
            q = (mixed.sorted_word("x", x[0], y[0]),)
            for i, slot in zip(x[1:], y[1:]):
                q = mixed.multiply(q, mixed.sorted_word(i, slot))
            adj[q] += e * f
    assert adj[("xxx", "zz", "yy")] == 2 and det[("xxx", "zz", "yy", "xx")] == 1
    return adj, det


def in_mixed_ideal():
    relations = [r for w in mixed.words(5) for r in mixed.relations(w, {})]
    assert len(relations) == 15
    for k, t in enumerate(highest(), 2):
        weight = mixed.sorted_word(*next(iter(t)))
        rows = []
        for r in relations:
            for m in combinations_with_replacement(mixed.words(2), k - 1):
                if mixed.sorted_word(*(next(iter(r)) + m)) != weight:
                    continue
                z = r.copy()
                for x in m:
                    z = {mixed.multiply(a, x): v for a, v in z.items()}
                rows.append(z)
        keys = sorted(set(t).union(*rows))
        matrix = [[fmpq(str(r.get(i, 0))) for i in keys] for r in rows + [t]]
        a, b = fmpq_mat(matrix[:-1]).rank(), fmpq_mat(matrix).rank()
        assert a == b == (8 if k == 2 else 11)
        print(
            "mixed span", weight, "rows", len(rows), "columns", len(keys), "ranks", a, b
        )


def rank_four(k, all_traces):
    # Independent expansion before using any scalar relations. The free
    # DCC fundamental and the three dot allocations have distinct outputs.
    from itertools import product

    alphabet = mixed.words
    traces = alphabet(2) + (alphabet(4) if all_traces else [])
    polys = {}
    for j in range(1, k + 1):
        for factors in combinations_with_replacement(traces, j):
            if sum(map(len, factors)) != 2 * k:
                continue
            for v in alphabet(3):
                entries = Counter()
                for i, a in enumerate(v):
                    remaining = v[:i] + v[i + 1 :]
                    for h, slot in product((0, 1), repeat=2):
                        a0, a1 = remaining
                        # The two orders contribute to one split coefficient.
                        for f in product((0, 1), repeat=j):
                            x = [a0] if h == 0 else []
                            y = [a0] if h == 1 else []
                            (x if slot == 0 else y).append(a1)
                            for u, b in zip(factors, f):
                                (x if b == 0 else y).append(u)
                            entries[
                                a,
                                h + slot,
                                mixed.sorted_word(*x),
                                mixed.sorted_word(*y),
                            ] += 1
                polys.setdefault(mixed.sorted_word(v, *factors), []).append(entries)
    n = rank = 0
    for rows in polys.values():
        keys = sorted(set().union(*rows))
        n += len(rows)
        rank += fmpz_mat([[r[c] for c in keys] for r in rows]).rank()
    predicted = 10 * (comb(k + 5, 5) - comb(k + 2, 5)) - 3 * (
        comb(k + 3, 5) - comb(k, 5)
    )
    if all_traces:
        assert (k, n, rank) == (2, 360, 357)
    else:
        assert n == 10 * comb(k + 5, 5) and rank == predicted
    print("four", k, "quartic", all_traces, n, rank)


if __name__ == "__main__":
    exchange()
    for allocation in ((2, 2, 0), (1, 1, 2)):
        test_frames(allocation)
    in_mixed_ideal()
    for k in (1, 2, 3):
        rank_four(k, False)
    rank_four(2, True)
