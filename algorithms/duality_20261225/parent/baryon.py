"""Independent fixed-charge Littlewood counts above the two extreme baryons."""

from collections import Counter
from quiver import vacuum, move, distance


def sym_power(seed, mult, n):
    if n < 0:
        return {}
    rows = [seed]
    for k in range(1, n + 1):
        row = Counter()
        for h in range(1, k + 1):
            row.update(mult(rows[k - h], h, n - k))
        assert all(c % k == 0 and c >= 0 for c in row.values())
        rows.append({x: c // k for x, c in row.items() if c})
    return rows[-1]


def single(seed, group, letter, step):
    out = Counter()
    for x, c in seed.items():
        for y, v in move(group, x, letter, step):
            out[y] += c * v
    return {y: v for y, v in out.items() if v}


def link(seed, old, new, n, extra):
    def apply(row, h, left):
        out = Counter()
        for (x, y), c in row.items():
            for s, a in move(old, x, "X", -h):
                if distance(old, s) > left:
                    continue
                for t, b in move(new, y, "X", h):
                    out[s, t] += c * a * b
        return {z: c for z, c in out.items() if c}

    row = {(x, vacuum(new)): c for x, c in seed.items()}
    if extra:
        row = apply(row, extra, n - extra)
    row = sym_power(row, apply, n - extra)
    return {t: c for (s, t), c in row.items() if s == vacuum(old)}


def final(seed, group, letter, power):
    # Opposite highest weight in the required degree. The tensor
    # symmetric algebra has multiplicity one on the indicated shapes.
    dim = 0
    if power < 0:
        return 0
    for x, c in seed.items():
        h = tuple((j - i) // 2 for i, j in zip(x, vacuum(group)))[::-1]
        shift, rem = divmod(2 * power - sum(h), len(x))
        if rem or h[-1] + shift < 0:
            continue
        y = tuple(i + shift for i in h)
        if letter == "A":
            keep = y[::2] == (y + (0,))[1::2]
        else:
            keep = not any(i % 2 for i in y)
        if keep:
            dim += c
    return dim


def dimension(r, L, k, odd, adj=-1, extra=-1, step=0):
    if L:
        if odd:
            groups = [("B", r)] + [("A", 2 * (r - i) + 1) for i in range(1, L + 1)]
        else:
            groups = [("C", r - L)] + [("A", 2 * (r - i)) for i in reversed(range(L))]
        n = 2 * k if odd else 0
        tail = [("A", 2 * (r - L) * k)] if odd else [("S", 2 * r * k)]
    else:
        groups = [("A", 2 * r + 1)]
        tail = (
            [("S", k), ("A", 2 * r * k)] if odd else [("A", 0), ("S", (2 * r + 1) * k)]
        )
    seed = {vacuum(groups[0]): 1}
    for i, g in enumerate(groups):
        if i == adj:
            seed = single(seed, g, "V", 1)
        if i < L:
            seed = link(seed, g, groups[i + 1], n, step if i == extra else 0)
    for j, (letter, power) in enumerate(tail):
        if j + L == extra:
            seed = single(seed, g, letter, step)
            power -= step
        if j == len(tail) - 1:
            return final(seed, g, letter, power)
        seed = sym_power(seed, lambda row, h, left: single(row, g, letter, h), power)


def case(r, L, k, odd):
    def f(*args):
        return dimension(r, L, k, odd, *args)

    n = L + 1 if L else 2
    adj = [f(i) for i in range(L + 1)]
    pairs = [f(-1, i, -1) for i in range(n)]
    deriv = [f(-1, i, 1) for i in range(n)]
    rank = max(1, L) if odd else 0
    assert f() == 1
    assert sum(adj) == rank and sum(pairs) == n + rank and sum(deriv) == rank + 1, (
        r,
        L,
        k,
        odd,
        adj,
        pairs,
        deriv,
    )
    print(r, L, k, int(odd), adj, pairs, deriv, flush=True)


if __name__ == "__main__":
    print("r L k Pfaffian_end adjoints momentum_pairs derivatives")
    for r, L in [(2, 0), (3, 0), (5, 0), (3, 1), (4, 1), (4, 2), (5, 3), (7, 4)]:
        for k in (1, 2, 3, 4):
            for odd in (True, False):
                case(r, L, k, odd)
