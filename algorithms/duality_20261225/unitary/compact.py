"""The full projected mixed channel, by branching and by alternating weights."""

from collections import Counter
from itertools import permutations
import sys
import csv
import gzip
from hashlib import sha256
from three import ALG, base

if not __debug__:
    raise RuntimeError("enable assertions")

sys.path.insert(0, str(ALG / "su3_primary_20261220"))
import census  # noqa: E402

SOURCE = (7, 4, 4)
TARGET = (8, 5, 4)
WINDOW = ALG / "su3_window_20261221/level35/data/su3-35.csv.gz"


def branch(theta):
    out = Counter()
    for s, v in base.rows.items():
        t = base.shape(s)
        dots = sum(theta) - sum(t)
        y = sum(t) - 5
        if y < 2 or not 0 <= dots <= min(theta):
            continue
        m = census.branch(tuple(z - dots for z in theta), dots, t)
        if not m:
            continue
        h = v["opposite"][y] if y % 2 == 0 else v["H"][y] - v["opposite"][y]
        k = v["stable"][y] if y % 2 else 0
        diag = base.cartan.get((s, y), 0) if y % 2 else 0
        assert k == diag
        if k != h:
            assert (s, y, m, h, k) == ("GDD", 10, 1, 1, 0)
        if h:
            out[y, "classical"] += m * h
        if k:
            out[y, "stable"] += m * k
    return out


def weights(theta):
    c = Counter()
    for a in range(min(theta) + 1):
        y = sum(theta) - a - 5
        if y < 2:
            continue
        for p in permutations((2, 1, 0)):
            inv = sum(p[i] < p[j] for j in range(3) for i in range(j))
            t = tuple(v - a + 2 - i - p[i] for i, v in enumerate(theta))
            if min(t) < 0:
                continue
            c[a, a, *t, y] += (-1) ** inv
            if a:
                c[a + 1, a - 1, *t, y] -= (-1) ** inv
    z = Counter()
    with gzip.open(WINDOW, "rt") as f:
        for r in csv.DictReader(f):
            if int(r["j"]) != 2 * sum(theta) or r["conjugation"] != "-1":
                continue
            a = tuple(
                int(r[k])
                for k in (
                    "n_plus",
                    "n_minus",
                    "theta_1",
                    "theta_2",
                    "theta_3",
                    "length",
                )
            )
            m = c[a]
            if m:
                for k in ("classical", "stable"):
                    z[a[-1], k] += m * int(r[k])
    assert all(x >= 0 for x in z.values())
    return +z


def check():
    print(WINDOW.name, sha256(gzip.decompress(WINDOW.read_bytes())).hexdigest())
    for t, expected in ((SOURCE, (560, 559)), (TARGET, (3149, 3148))):
        a = branch(t)
        b = weights(t)
        assert a == b, (a, b)
        ans = tuple(
            sum(n for (y, k), n in a.items() if k == s) for s in ("classical", "stable")
        )
        assert ans == expected
        print(
            t,
            "by length",
            [(i, a[i, "classical"], a[i, "stable"]) for i in sorted({j for j, k in a})],
        )
        print(t, "full, marked, marked diagonal", *ans, ans[1])
    v = base.rows["HED"]
    assert v["opposite"][12] == 0
    print("HED 12 negative", v["opposite"][12])
    print("flavour dimensions", 4 * 1 * 5 // 2, 4 * 2 * 6 // 2)
    print("component ranks", 559 * 24, 560 * 24, 24)


if __name__ == "__main__":
    check()
