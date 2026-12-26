"""Rank-four collision and physical marked upper bounds for four colours."""

import os
import sys
import gzip
import json
import shutil
import subprocess
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[1]
LAST = ALG / "su4_window_20261221" / "level31"
sys.path.insert(0, str(LAST))
import reproduce as old  # noqa: E402

BASE = old.BASE
OLDER = old.OLDER
PY = [sys.executable, "-Bu"]


def call(d, cmd, path=None, collect=False):
    with open(path or os.devnull, "wb") as f:
        p = subprocess.run(
            list(map(str, cmd)),
            cwd=d,
            check=True,
            stdout=subprocess.PIPE if collect else f if path else None,
        )
    if collect:
        return p.stdout.decode()


def edit(t, a, b):
    assert t.count(a) == 1, a
    return t.replace(a, b)


def shape(s):
    return tuple(ord(x) - 64 for x in s)


def name(t):
    return "".join(chr(64 + x) for x in t)


def level(t):
    return 2 * sum(t) + sum(t[3:])


def label(t, y):
    h = sum(t[3:])
    v = tuple(2 * j + h for j in (t + (0,) * 3)[:3])
    return v + (t[3:].count(1), sum(t) - y, (-1) ** y)


def inside(t, u):
    return len(t) <= len(u) and all(x <= y for x, y in zip(t, u))


def tables():
    data = LAST / "data" / "su4-31.json.gz"
    a = {tuple(r["t"]): r for r in json.load(gzip.open(data))}
    assert len(a) == 466
    diag = {}
    for tag, y, _, k in map(
        str.split, (OLDER / "data" / "cartan.txt").read_text().splitlines()
    ):
        diag[shape(tag), int(y)] = int(k)
    holes = {}
    outside = set()
    for t, r in a.items():
        if not t:
            continue
        for y, h in enumerate(r["stable"]):
            m = diag.get((t, y), 0)
            assert h >= m and not r["opposite"][y]
            if h > m:
                assert h == m + 1
                holes[name(t), y] = h
            if r["H"][y] > h:
                assert r["H"][y] == h + 1
                outside.add(label(t, y))
    pairs = {
        (name(t), y) for t in a for y in range(2, sum(t) + 1) if label(t, y) in outside
    }
    assert len(holes) == 7 and len(outside) == 7
    assert len(pairs) == 14 and set(holes) <= pairs
    return a, diag, holes, pairs


def prepare(d, tags):
    w = (old.THREE / "weyl.py").read_text()
    w = w[: w.index("    from compare import")]
    w = edit(w, "Path(__file__).resolve().parent.parent", "Path(sys.argv[2])")
    w += "    make(" + repr(sorted({shape(s) for s in tags})) + ",int(sys.argv[1]))\n"
    (d / "weights.py").write_text(w)
    shutil.copyfile(old.THREE / "diagonal.cpp", d / "cart.cpp")
    call(d, ["patch", "-s", "-p0", "-i", OLDER / "cart.patch"])
    old.edit(d / "cart.cpp", "int y = 2;", "int y = max(2,d-4);")
    for f in ["operators.cpp", "relations.py"]:
        shutil.copyfile(OLDER / f, d / f)
    old.edit(
        d / "relations.py",
        'assert (t, y) in [("B", 2), ("C", 3)] and H[end] == h == 1',
        'assert ((t, y) in [("B", 2), ("C", 3)] and H[end] == h == 1) or (t, y) == ("BBBBBB", 9) and H[end] == h == 0',
    )
    s = (old.SU3 / "level35/relations.py").read_text()
    s = edit(
        s[s.index("def wt(") : s.index("def run()")],
        "j in (2, 3) for j in key[n:]",
        "j in (2, 3, 4) for j in key[n:]",
    )
    (d / "op.py").write_text(
        "from collections import defaultdict\nfrom functools import cache\nimport numpy as np\nfrom flint import nmod_mat\n"
        + s
    )
    for f in ("cart", "operators"):
        call(
            d,
            [
                old.old.CXX,
                "-O3",
                "-std=c++20",
                "-I",
                BASE,
                f + ".cpp",
                BASE / "prefix.cpp",
                *old.sources(),
                *old.old.LIB,
                "-o",
                f,
            ],
        )


def relations(d, p, targets, holes, diag, table):
    s = (OLDER / "primary.py").read_text()
    i = s.index("for a, i, k in ")
    j = s.index("@cache", i)
    s = (
        s[:i]
        + f"""for (a,i),k in {dict(sorted(holes.items()))!r}.items():
    rows[a]["stable"][i]=k

def candidates():
    return {sorted(targets)!r}

"""
        + s[j:]
    )
    (d / "primary.py").write_text(s)
    (d / "cartan.txt").write_text(
        "".join(f"{a} {y} 0 {n}\n" for (a, y), n in sorted(diag.items()))
    )
    call(d, [*PY, "primary.py"], d / "subset")
    path = d / str(p)
    call(path, [d / "operators", table, d / "subset", d / f"op{p}"])
    call(d, [*PY, "relations.py", p])


def main(d):
    data, diag, holes, pairs = tables()
    print("extra", sorted(holes.items()), flush=True)
    print("possible slots", sorted(pairs), flush=True)
    prepare(d, {s for s, y in pairs} | {"FECB"})
    for p in [251, 239]:
        path = d / str(p)
        path.mkdir()
        table = path / "table"
        call(d, [*PY, "weights.py", p, ALG], table)
        raw = call(path, [d / "cart", table], collect=True)
        print(
            p, sha256(table.read_bytes()).hexdigest(), sha256(raw.encode()).hexdigest()
        )
        matrix = {
            (a, int(y)): int(k) for a, y, _, k in map(str.split, raw.splitlines())
        }
        targets = set(pairs)
        for t in data:
            if not t:
                continue
            if not any(inside(t, shape(q)) for q, y in pairs) and not inside(
                t, shape("FECB")
            ):
                continue
            for y in range(max(2, sum(t) - 4), sum(t) + 1):
                assert matrix.get((name(t), y), 0) == diag.get((t, y), 0)
                matrix.setdefault((name(t), y), 0)
        from itertools import product

        for t in product(*(range(k + 1) for k in shape("FECB"))):
            if sorted(t, reverse=True) != list(t):
                continue
            t = tuple(a for a in t if a)
            if level(t) <= 31:
                continue
            for y in range(sum(t) - 2, sum(t) + 1):
                key = name(t), y
                matrix.setdefault(key, 0)
                print("collision", name(t), y, matrix[key])
                targets.add(key)
        relations(d, p, targets, holes, matrix, table)


if __name__ == "__main__":
    for e in ["VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]:
        os.environ[e] = "1"
    with TemporaryDirectory(suffix=".nosync") as tmp:
        main(Path(tmp).resolve())
