"""Separate all derivative distributions by the diagonal action of the raisings."""

from collections import defaultdict, Counter
import gzip
import json
from functools import cache
from three import base as b, label

rows = b.rows


def order(s):
    return (b.level(b.shape(s)), s)


limited = sorted([s for s in rows if s and order(s)[0] <= 35], key=order)


def entries():
    outside = Counter()
    invisible = Counter()
    for s in limited:
        v = rows[s]
        for y, h in enumerate(v["H"]):
            if not h:
                continue
            k = v["stable"][y]
            m = b.cartan.get((s, y), 0)
            opposite = v["opposite"][y]
            assert k >= m and h >= k + opposite
            for sign in (1, -1):
                o = opposite if sign != (-1) ** y else h - k - opposite
                if o:
                    outside[s, y, sign] = o
            if k != m:
                invisible[s, y, (-1) ** y] = k - m
    return outside, invisible


def lowest(count):
    result = Counter()
    for (s, y, sign), v in sorted(count.items(), key=lambda k: order(k[0][0])):
        v -= sum(
            n
            for (u, length, c), n in result.items()
            if length == y and c == sign and b.vertical(b.shape(u), b.shape(s))
        )
        assert v >= 0
        if v:
            result[s, y, sign] = v
    return result


def physical(s, y, sign):
    return label(s, y)[:-1] + (sign,)


@cache
def pieri(s, d, mode):
    strip = b.horizontal if mode == "h" else b.vertical
    return [
        t
        for t in limited
        if b.degree(t) == b.degree(s) + d and strip(b.shape(s), b.shape(t))
    ]


def hook(s, m, k):
    x = Counter()
    for r in range(k + 1):
        for u in pieri(s, m + r, "h"):
            for t in pieri(u, k - r, "v"):
                x[t] += (-1) ** r
    assert all(n >= 0 for n in x.values())
    return +x


def littlewood(s, m, k):
    """Count lattice words directly with right-to-left row reading."""
    out = Counter()
    for t in limited:
        if b.degree(t) != b.degree(s) + m + k or not b.inside(s, t):
            continue
        a = b.shape(s) + (0,) * (len(t) - len(s))
        cells = [
            (i, j) for i, r in enumerate(b.shape(t)) for j in range(r - 1, a[i] - 1, -1)
        ]
        cap = (m,) + (1,) * k
        used = Counter()
        entry = {}

        def fill(q):
            if q == len(cells):
                out[t] += 1
                return
            i, j = cells[q]
            for x in range(k + 1):
                if used[x] >= cap[x] or (x and used[x - 1] <= used[x]):
                    continue
                if entry.get((i - 1, j), -1) >= x or entry.get((i, j + 1), k) < x:
                    continue
                used[x] += 1
                entry[i, j] = x
                fill(q + 1)
                del entry[i, j]
                used[x] -= 1

        fill(0)
    return out


def compare():
    outside, invisible = entries()
    targets = defaultdict(list)
    for label0, counts, expect in [
        ("outside", outside, (42, 46, 16)),
        ("marked", invisible, (25, 27, 8)),
    ]:
        bottom = lowest(counts)
        assert (len(counts), sum(counts.values()), sum(bottom.values())) == expect
        for s in limited:
            for y, c in {(i, z) for u, i, z in bottom}:
                assert counts[s, y, c] == sum(
                    n
                    for (r, i, z), n in bottom.items()
                    if i == y and z == c and b.vertical(b.shape(r), b.shape(s))
                )
        for (s, y, c), n in bottom.items():
            targets[physical(s, y, c)].append((label0, s, y, n))
        print(label0, expect)
    ranks = Counter()
    tested = Counter()
    for s, y, c in lowest(outside):
        for m in (2, 3):
            for k in range((35 - order(s)[0] - 2 * m) // 2 + 1):
                h = hook(s, m, k)
                assert h == littlewood(s, m, k)
                for t, n in h.items():
                    key = physical(t, y + m, c * (-1) ** m)
                    ranks[s, m] += n
                    if key in targets:
                        tested[t] += n
                        print(order(t)[0], s, y, m, k, "->", t, y + m, n, targets[key])
                        if t == "ECCBB":
                            assert targets[key] == [("outside", "FDDB", 11, 1)]
                            z = rows["FDDB"]
                            assert z["H"][11] == z["products"][11] + 1
                        else:
                            v = rows[t]
                            i = y + m
                            assert v["H"][i] == v["products"][i]
                            assert any(w == ("outside", t, i, 1) for w in targets[key])
                            print(
                                "   full, marked, proper",
                                v["H"][i],
                                v["stable"][i],
                                v["products"][i],
                            )
    assert ranks == {("BBBBB", 2): 18, ("BBBBB", 3): 13, ("GDD", 2): 5}
    assert tested == Counter(
        "DCCBB DBBBBAA CCBBBB CBBBBAAA DCCBBA ECCBB IDD HDDA".split()
    )
    print("counts", sorted(ranks.items()))
    cart = {
        (b.code(v["t"]), v["Y"]): v["C"]
        for v in map(json.loads, gzip.open(b.BASE / "su3-36-cartan.jsonl.gz"))
    }
    for s, y, c in lowest(outside):
        if order(s)[0] > 31:
            continue
        slots = [
            (t, i, cart.get((t, i), 0), b.cartan.get((t, i), 0))
            for t in limited
            for i in range(2, b.degree(t) + 1)
            if label(t, i) == physical(s, y, c)
        ]
        assert (
            slots
            == {
                "BBBBB": [("BBBBB", 7, 1, 0), ("DDD", 9, 0, 0)],
                "GDD": [("FCCB", 9, 178, 81)],
            }[s]
        )
        print("incoming", s, y, c, slots)


if __name__ == "__main__":
    compare()
