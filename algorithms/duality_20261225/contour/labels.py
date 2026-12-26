"""All inputs that can mix into a non-Cartan marked multiplicity."""

from collections import defaultdict
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parents[1] / "level34"
sys.path.insert(0, str(BASE))
from data34 import C, PLANE, level, name  # noqa: E402
from relations34 import THREE, KERNEL3, PLANE3  # noqa: E402
from marked34 import check  # noqa: E402
from states34 import states  # noqa: E402


def label(t, y):
    tail = sum(t[3:])
    triple = tuple(2 * u + tail for u in (t + (0,) * 3)[:3])
    return (*triple, t[3:].count(1), sum(t) - y)


def scan(r):
    data, plane = (THREE, PLANE3) if r == 3 else (C, PLANE)
    final = check(states())[1] if r == 4 else {}
    index = defaultdict(list)
    for t, a in data.items():
        for y, n in enumerate(a["stable"]):
            if not t or not n:
                continue
            d = plane[t, y]
            assert n >= d and y % 2 == 0
            if n == d:
                continue
            h = final[t, y] if r == 4 else n - KERNEL3.get((t, y), n - d)
            assert n >= h >= d
            index[label(t, y)].append((t, y, n - d, h - d))
    active = []
    for k, band in sorted(index.items(), key=lambda a: (sum(a[0][:3]), a[0])):
        if not any(z for _, _, _, z in band):
            continue
        assert all(sum(k[:3]) == level(t) for t, y, g, z in band)
        print(
            r, sum(k[:3]), *k, "|", *(f"{name(t)}-{y}:{g}/{z}" for t, y, g, z in band)
        )
        active.extend(band)
    print(
        "rank",
        r,
        "affected",
        sum(z > 0 for _, _, _, z in active),
        "competing",
        sum(z == 0 for _, _, _, z in active),
        "inputs",
        len(active),
    )
    return active


if __name__ == "__main__":
    for r in (3, 4):
        scan(r)
