"""Low Levi factors and the two possible lowest terms of one-plane restriction."""

from collections import Counter
from csv import DictReader
import gzip
import json
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("enable assertions")

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / "level34"))
import marked34 as m  # noqa: E402


def levis():
    for folder, stem, cap, sizes in [
        ("sp2_window_20261221/level32", "sp2-32", 2, [54, 237, 748]),
        ("su3_window_20261221/level36", "su3-36", 2, [77, 301, 1014]),
        ("su4_window_20261221/level30", "su4-30", 2, [464, 2449, 7900]),
        ("sp3_window_20261221/level30", "sp3", 1, [207, 1266]),
    ]:
        path = ALG / folder / "data"
        with gzip.open(path / (stem + ".json.gz")) as f:
            table = json.load(f)
        rows = Counter()
        if stem == "su3-36":
            with gzip.open(path / (stem + "-cartan.jsonl.gz")) as f:
                for item in map(json.loads, f):
                    rows[tuple(item["t"]), item["Y"]] += item["cartan"]
        else:
            for line in (path / "cartan.txt").read_text().splitlines():
                t, y, _, r = line.split()
                rows[m.diagram(t), int(y)] = int(r)
        rows[(), 0] = 1
        size = Counter()
        deficit = []
        for item in table:
            t = tuple(item["t"])
            if m.level(t) > 30:
                continue
            for y, h in enumerate(item["H"]):
                e = sum(t) - y
                assert e >= 0
                if e > cap:
                    continue
                size[e] += h
                assert h >= rows[t, y]
                if h != rows[t, y]:
                    deficit.append((m.name(t), y, h, rows[t, y]))
                else:
                    assert item["stable_image" if stem == "sp3" else "stable"][y] == h
        assert [size[i] for i in range(cap + 1)] == sizes
        if stem == "sp2-32":
            assert sorted(deficit) == [("CBBB", 7, 1, 0), ("DCC", 8, 1, 0)]
            with (path / "orders.csv").open() as f:
                row = next(DictReader(f))
            assert (row["source"], row["target"], row["order"]) == ("DCC", "CBBB", "1")
            with gzip.open(path / "physical-compact.csv.gz", "rt") as f:
                inside = [
                    r for r in DictReader(f) if int(r["j"]) <= 30 and int(r["2JL"]) <= 2
                ]
            assert len(inside) == 828 and not any(int(r["outside"]) for r in inside)
        else:
            assert not deficit
        print(stem, "through 30", sizes, "Cartan deficit", sorted(deficit))


def bottom():
    path = HERE.parent / "level34/data/compact.csv"
    with path.open() as f:
        selected = [
            r
            for r in DictReader(f)
            if all(int(r[k]) == v for k, v in zip(list(r)[:6], (34, 18, 8, 8, 0, 2)))
        ]
    (row,) = selected
    assert [int(row[k]) for k in ("outside", "mixed_outside", "outside_all")] == [
        2,
        1,
        1,
    ]
    q = m.check(m.states())[2]
    for group, table in q.items():
        found = []
        for p in range(3):
            t = (9 - p, 4 - p, 4 - p) + (2,) * p
            y = sum(t) - 2
            assert m.level(t) == 34
            if table.get((t, y), 0):
                found.append((m.name(t), y, table[t, y]))
        assert found == ([("HCCB", 14, 1)] if group == "SO9" else [("GBBBB", 13, 1)])
        print(group, "(9,4,4) outside", row["outside"], "lowest", found)


if __name__ == "__main__":
    levis()
    bottom()
