"""Test all three-colour marked kernels with a possible non-Cartan component."""

import contextlib
import sys
import os
import subprocess
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[1]
Q = ALG / "su_quantum_20261221"
sys.path.insert(0, str(Q))
import primary as base  # noqa: E402
import run as engine  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def label(s, y):
    t = base.shape(s)
    v = sum(t[3:])
    return tuple(2 * j + v for j in (t + (0,) * 3)[:3]) + (
        t[3:].count(1),
        sum(t) - y,
        (-1) ** y,
    )


def targets(limit):
    slots = {
        (s, y)
        for s, r in base.rows.items()
        if base.level(base.shape(s)) <= limit
        for y in range(2, base.degree(s) + 1)
    }
    holes = {
        (s, y)
        for s, y in slots
        if base.rows[s]["stable"][y] > base.cartan.get((s, y), 0)
    }
    ids = {label(s, y) for s, y in holes}
    allkeys = {(s, y) for s, y in slots if label(s, y) in ids}
    empty = {k for k in allkeys if not base.parents(*k)}
    assert all(base.rows[s]["stable"][y] == 0 for s, y in empty)
    print(
        limit,
        "all",
        len(allkeys),
        "holes",
        len(holes),
        "others",
        len(allkeys - holes),
        "empty",
        sorted(empty),
        flush=True,
    )
    return holes, allkeys - empty


def closure(ends):
    nodes = set()

    def walk(t, y):
        if (t, y) in nodes:
            return
        nodes.add((t, y))
        for s, i, _ in base.parents(t, y):
            walk(s, i)

    for k in ends:
        walk(*k)
    return nodes


def generate(d, p, nodes):
    assert p in [251, 239]
    path = engine.BASE / "cartan.py"
    data = path.read_text().replace("251", str(p))
    env = dict(__file__=str(path), __name__="weights")
    exec(compile(data, str(path), "exec"), env)
    with (d / "table").open("w") as f, contextlib.redirect_stdout(f):
        env["make"]([base.shape(s) for s in sorted({s for s, y in nodes})])
    with (d / "subset").open("w") as f:
        for s, y in sorted(nodes):
            print(s, y, base.cartan.get((s, y), 0), file=f)
    engine.call(d, [d.parent / "cartan", "table"], "log")
    engine.call(d, [d.parent / "maps", "table", "subset", "operations"])
    for name in ("table", "routes", "operations"):
        print(p, name, sha256((d / name).read_bytes()).hexdigest(), flush=True)


def test(d, p, keys, nodes):
    sys.argv = [str(Q / "relations.py"), str(p)]
    base.candidates = lambda: keys
    base.scope = lambda: nodes
    os.chdir(d)
    import relations

    # The two seven-letter boundary cases require further differentiated multipliers.
    def extend(module, start, stop):
        t = Path(module.__file__).read_text()
        t = t[t.index(start) : t.index(stop, t.index(start))]
        assert t.count("(1, 2, 3)") == (1 if module is relations.op else 2)
        t = t.replace("(1, 2, 3)", "(1, 2, 3, 4, 5)")
        exec(compile(t, str(module.__file__), "exec"), vars(module))

    extend(relations.op, "def generators(", "def flint(")
    extend(relations, "def relations(", "def step(")
    relations.input_maps()
    for s, y in sorted(nodes, key=lambda x: (base.degree(x[0]), x)):
        relations.step(s, y)
    assert all(
        relations.H[base.shape(s), y] == base.rows[s]["stable"][y] for s, y in nodes
    )
    print("verified", p)


def main(d, limit):
    _, keys = targets(limit)
    nodes = closure(keys)
    print("scope", len(nodes), flush=True)
    engine.build(d)
    for p in [251, 239]:
        out = d / str(p)
        out.mkdir()
        generate(out, p, nodes)
        subprocess.run(
            [sys.executable, "-Bu", str(Path(__file__).resolve()), str(limit), str(p)],
            cwd=out,
            check=True,
        )


if __name__ == "__main__":
    if len(sys.argv) == 3:
        _, keys = targets(int(sys.argv[1]))
        test(Path.cwd(), int(sys.argv[2]), keys, closure(keys))
    else:
        assert len(sys.argv) == 1
        with TemporaryDirectory(suffix=".nosync") as t:
            main(Path(t), 35)
