"""Constrain the Cartan value of the level-30 three-colour generator."""

import contextlib
import gzip
import json
from collections import Counter
from hashlib import sha256
from tempfile import TemporaryDirectory
from pathlib import Path
from flint import nmod_mat
from three import HERE, base, engine, closure
from products import entries, physical

ends = ["FECB", "GDCB", "FDCBA", "GCCBA", "HCCB"]
low = ["ECCB", "FCBB", "FCCA"]


def generate(d, p):
    keys = {(s, 11) for s in ends}
    nodes = closure(keys)
    assert {("FCCB", 9), *((s, 9) for s in low)} <= nodes
    path = engine.BASE / "cartan.py"
    env = dict(__file__=str(path), __name__="weights")
    exec(compile(path.read_text().replace("251", str(p)), str(path), "exec"), env)
    with (d / "table").open("w") as f, contextlib.redirect_stdout(f):
        env["make"]([base.shape(s) for s in ends])
    with (d / "subset").open("w") as f:
        for s, y in sorted(nodes):
            print(s, y, base.cartan.get((s, y), 0), file=f)
    engine.call(d, [d.parent / "projected", "table", "subset"], "shapes")


def build(root):
    engine.call(
        root,
        [
            engine.CXX,
            "-std=c++17",
            "-O3",
            "-I",
            engine.BASE,
            HERE / "projected.cpp",
            *[s + ".o" for s in engine.OBJECTS],
            *engine.LIB,
            "-o",
            "projected",
        ],
    )


def read(d, p):
    def load(tag, i, j):
        data = memoryview((d / tag).read_bytes()).cast("b")
        assert len(data) == i * j and max(map(abs, data), default=0) <= p // 2
        return nmod_mat(i, j, bytes(x % p for x in data), p)

    return {
        tag: load(tag, int(i), int(j))
        for tag, i, j in map(str.split, (d / "shapes").read_text().splitlines())
    }


def ker(X):
    M, n = X.nullspace()
    return nmod_mat(
        M.nrows(),
        n,
        [int(M[i, j]) for i in range(M.nrows()) for j in range(n)],
        M.modulus(),
    )


def spectrum(a, p):
    # Compare the lowering followed by translation on the full polynomial
    # space with the independent vertical-strip decomposition.
    t = "FCCB"
    raw = {
        (base.code(v["t"]), v["Y"]): v["C"]
        for v in map(json.loads, gzip.open(base.BASE / "su3-36-cartan.jsonl.gz"))
    }
    seed = {}
    eig = Counter()
    for s in sorted([s for s in base.rows if base.inside(s, t)], key=base.degree):
        k = raw.get((s, 9), 0) - sum(
            v for q, v in seed.items() if base.vertical(base.shape(q), base.shape(s))
        )
        assert k >= 0
        if k:
            seed[s] = k
            if base.vertical(base.shape(s), base.shape(t)):
                r = 14 - base.degree(s)
                c = sum(
                    j - i - 1
                    for i, j in enumerate(base.shape(t))
                    if i >= len(s) or s[i] != t[i]
                )
                eig[13 * r - c - r * (r - 1) // 2] += k
    Z = sum((a[s + ".up"] * a[s + ".down"] for s in low), nmod_mat(178, 178, p))
    assert Z.rank() == 122 and sum(eig.values()) == 178
    got = Counter()
    for f, n in Z.charpoly().factor()[1]:
        assert f.degree() == 1
        got[int(-f[0]) % p] += int(n)
    assert got == eig
    print("return eigenvalues", sorted(got.items()))


def test(d, p):
    a = read(d, p)
    digest = sha256()
    for f in sorted(a):
        digest.update((d / f).read_bytes())
    print("matrices", p, digest.hexdigest())
    spectrum(a, p)
    X = a["source"]
    n = X.nrows()
    N = nmod_mat(n, n, [int(i == j) for i in range(n) for j in range(n)], p)
    assert (n, X.ncols(), X.rank()) == (178, 81, 81)
    print("source", p, n, X.rank())
    outside, invisible = entries()
    for s, remain in zip(low + ends, (84, 52, 43, 34, 6, 1, 0, 0), strict=True):
        y = 9 if s in low else 11
        matches = [
            (t, j, c, m)
            for (t, j, c), m in outside.items()
            if physical(t, j, c) == physical(s, y, -1)
        ]
        assert not any(physical(*i) == physical(s, y, -1) for i in invisible)
        assert matches == {
            "GCCBA": [("HDDA", 12, -1, 1)],
            "HCCB": [("IDD", 12, -1, 1)],
        }.get(s, [])
        M = a[s + ".marked"]
        V = a[s + (".down" if s in low else ".quadratic")]
        assert M.rank() == base.cartan[s, y]
        U = ker(M.transpose()).transpose() * V
        assert not U * X
        T = U * N
        print(
            s,
            M.nrows(),
            M.rank(),
            V.rank(),
            U.rank(),
            T.rank(),
            "left",
            N.ncols() - T.rank() - X.rank(),
            flush=True,
        )
        assert N.ncols() - T.rank() - X.rank() == remain
        if s in ("GCCBA", "HCCB"):
            assert T.rank() == 1
        else:
            N = N * ker(T)
    assert N.ncols() == 82


def run(root):
    build(root)
    for p in (251, 239):
        d = root / f"low{p}"
        d.mkdir()
        generate(d, p)
        test(d, p)


if __name__ == "__main__":
    with TemporaryDirectory(suffix=".nosync") as t:
        root = Path(t)
        engine.build(root)
        run(root)
