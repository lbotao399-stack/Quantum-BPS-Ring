"""Restriction of zero-Cartan marked expressions, using exact tableau paths."""

from contextlib import chdir
from functools import cache
from itertools import product
from math import prod
from tempfile import TemporaryDirectory
from hashmaps import compare
import json
from pathlib import Path
import sys

from flint import fmpq_mat as Mat, fmpq as Q

HERE = Path(__file__).resolve().parent
LINE = HERE.parent / "mixed" / "line"
SMALL = HERE.parents[1] / "so7_sp3_mixed_20261223" / "exact"
sys.path.insert(0, str(LINE))
sys.path.insert(0, str(SMALL))
sys.path.insert(0, str(HERE.parent / "level34"))
from data34 import ALG, C, PLANE, diagram, horizontal, level, name, read, rows  # noqa: E402
from basis import cat, take, solve, span, piv, ker, load, find, records  # noqa: E402
from polarization import chart, instrument, check as quadratic  # noqa: E402


@cache
def dim(t):
    return len(find(t)) if t else 1


@cache
def parts(t):
    if not t:
        return (), 0
    a, n = t.split("-")
    return diagram(a), int(n)


def ident(n):
    a = Mat(n, n)
    for i in range(n):
        a[i, i] = 1
    return a


@cache
def edges(t):
    out = []
    start = 0
    for row in Path("source", t).read_text().splitlines():
        v, y, h = row.split()
        a = v + "-" + y
        stop = start + dim(a)
        if int(h) == 3:
            break
        out.append((a, int(h), start, stop))
        start = stop
    shape, y = parts(t)
    if len(shape) == 1 and sum(shape) == y:
        out.append(("", y, start, start + 1))
    assert max(find(t)) < out[-1][-1]
    return out


@cache
def coord(t):
    A = load("r7/" + t)
    return take(A, find(t)).solve(A, algorithm="dixon")


@cache
def append(s, t):
    for a, _, i, j in edges(t):
        if a == s:
            return take(coord(t), range(i, j))
    raise KeyError((s, t))


@cache
def diag(rank, t):
    R = load(f"r{rank}/" + t)
    assert R.ncols() == load("r7/" + t).ncols()
    return ker(take(R, find(t)))


GOALS = {
    (2, "DCC-8"): 5,
    (3, "FCC-10"): 9,
    (3, "EDCB-12"): 55,
    (3, "FCCB-12"): 57,
    (3, "FDCA-12"): 105,
    (4, "FECB-14"): 131,
}


@cache
def relations(rank, t):
    shape, y = parts(t)
    v = diag(rank, t)
    assert dim(t) == C[shape]["stable"][y]
    assert dim(t) - v.ncols() == PLANES[rank].get((shape, y), 0)
    if rank == 3:
        assert dim(t) == THREE[shape]["stable"][y]
        assert KERNEL3.get((shape, y), v.ncols()) == GOALS.get((rank, t), v.ncols())
    if (rank, t) not in GOALS:
        if rank == 4:
            assert (shape, y) not in EXCESS4
        return v
    X = coord(t)
    offset = 0
    cols = []
    for row in Path("source", t).read_text().splitlines():
        v, y, _ = row.split()
        a = v + "-" + y
        d = dim(a)
        K = relations(rank, a)
        if K.ncols():
            cols.append(take(X, range(offset, offset + d)) * K)
        offset += d
    assert offset == X.ncols()
    E = span(cat(*cols))
    assert E.ncols() == GOALS[rank, t]
    assert not take(load(f"r{rank}/" + t), find(t)) * E
    return E


@cache
def axes(rank, t):
    L = relations(rank, t)
    K = diag(rank, t)
    if rank == 3 and t in ("EDCB-12", "FCCB-12"):
        U = load(SMALL / "results" / (t.split("-")[0] + ".last"))
    elif rank == 4:
        U = load(LINE / "basis.txt")
    else:
        U = take(K, [i - L.ncols() for i in piv(cat(L, K)) if i >= L.ncols()])
    assert not take(load(f"r{rank}/" + t), find(t)) * U
    assert len(piv(cat(L, U))) == K.ncols() == L.ncols() + U.ncols()
    return U


def add(t, i):
    s = list(t) + ([0] if i == len(t) else [])
    s[i] += 1
    return tuple(s)


@cache
def strip(s, t):
    assert horizontal(s, t)
    if s == t:
        return {(): Q(1)}
    out = {}
    boxes = [
        (i, j + 1 - i)
        for i, x in enumerate(t)
        for j in range((s + (0,) * len(t))[i], x)
    ]
    for i in set(j for j, _ in boxes):
        u = add(s, i)
        c = u[i] - i
        p = Q(1) * prod(1 + Q(1, b - c) for a, b in boxes if b != c) / len(boxes)
        for path, z in strip(u, t).items():
            out[(i,) + path] = p * z
    assert sum(out.values()) == 1
    return out


@cache
def interchange(z, s, t, w):
    q = {
        x + y: i * j
        for (x, i), (y, j) in product(strip(z, s).items(), strip(s, t).items())
    }
    a = sum(s) - sum(z)
    b = sum(t) - sum(s)
    for i in range(b):
        for j in reversed(range(i, a + i)):
            new = {}
            for u, v in q.items():
                if not v:
                    continue
                x, y = u[j : j + 2]
                p = z + (0,) * len(t)
                d = p[y] - y + u[:j].count(y) - p[x] + x - u[:j].count(x) + (x == y)
                new[u] = new.get(u, 0) + v / d
                if abs(d) > 1:
                    alt = u[:j] + (y, x) + u[j + 2 :]
                    new[alt] = new.get(alt, 0) + v * (1 - Q(1, d))
            q = new
    words = {
        x + y: i * j
        for (x, i), (y, j) in product(strip(z, w).items(), strip(w, t).items())
    }
    k = sum(q.get(u, 0) for u in words)
    assert all(q.get(u, 0) == v * k for u, v in words.items())
    return k


def contained(s, t):
    v, y = parts(s)
    w, n = parts(t)
    return y <= n and sum(w) - sum(v) == n - y and horizontal(v, w)


@cache
def deletion(t, w):
    if t == w:
        return ident(dim(t))
    assert contained(w, t), (w, t)
    u, n = parts(t)
    v, y = parts(w)
    D = Mat(dim(w), edges(t)[-1][-1])
    for s, h, i, j in edges(t):
        X = Mat(dim(w), j - i)
        if h > 1 and contained(w, s):
            X += deletion(s, w)
        if w:
            for z, b, _, _ in edges(w):
                if h != b or not contained(z, s):
                    continue
                M = deletion(s, z)
                if M:
                    k = interchange(parts(z)[0], parts(s)[0], u, v)
                    if k:
                        X += k * (append(z, w) * M)
        for a in range(X.nrows()):
            for b in range(X.ncols()):
                D[a, i + b] = X[a, b]
    M = take(D, find(t))
    assert M * take(coord(t), range(D.ncols())) == D, (t, w)
    return M


def restrict(rank, t, w):
    a = axes(rank, t)
    b = axes(rank - 1, w)
    D = deletion(t, w)
    low = relations(rank - 1, w)
    assert low * solve(low, D * relations(rank, t)) == D * relations(rank, t)
    X = solve(cat(low, b), D * a)
    M = take(X.transpose(), range(low.ncols(), X.nrows())).transpose()
    print(rank, t, w, "rank", M.rank(), flush=True)
    print(M, flush=True)
    return M


def show():
    for k, t in GOALS:
        print(
            k,
            t,
            dim(t),
            diag(k, t).ncols(),
            relations(k, t).ncols(),
            axes(k, t).ncols(),
            flush=True,
        )


TWO = ALG / "sp2_window_20261221/level32/data"
BASE = ALG / "sp3_window_20261221/level30/data"
THREE = read(BASE / "sp3.json.gz")
KERNEL3 = {
    (diagram(v["input"]), int(v["Y"])): int(v["constant_kernel"])
    for v in rows(BASE / "orders.csv")
}
PLANE3 = {
    (diagram(v), int(y)): int(n)
    for v, y, _, n in map(str.split, (BASE / "cartan.txt").read_text().splitlines())
}
PLANES = {
    2: {
        (diagram(v), int(y)): int(n)
        for v, y, _, n in map(str.split, (TWO / "cartan.txt").read_text().splitlines())
    },
    3: PLANE3,
    4: PLANE,
}
EXCESS4 = {
    (t, y)
    for t, a in C.items()
    for y, z in enumerate(a["stable_image"])
    if z > PLANE[t, y]
}
EXCESS4.update(
    (diagram(r["input"]), int(r["Y"]))
    for r in rows(HERE.parent / "level34/data/gains.csv")
    if r["group"] == "Sp4"
)


def bottom():
    tables = read(TWO / "sp2-32.json.gz")
    relevant = {}
    count = 0
    for t, a in tables.items():
        if not t or level(t) > 26:
            continue
        for y, h in enumerate(a["H"]):
            if sum(t) - y > 2 or not h:
                continue
            count += 1
            marked = PLANES[2].get((t, y), 0)
            assert h >= marked
            if h > marked:
                relevant[name(t), y] = h - marked
    assert relevant == {("DCC", 8): 1, ("CBBB", 7): 1}
    assert axes(2, "DCC-8") == take(ident(7), [0, 2])
    print("rank two", count, "nonempty,", sorted(relevant.items()))


def lower_constant():
    # For every new parent above level 30 generate only proved relations.
    # A full rank on the Cartan kernel then supplies an upper bound as well.
    higher = {
        "EECB-14": (19, 0),
        "FDCB-14": (54, 0),
        "FEBB-14": (47, 0),
        "FECA-14": (68, 5),
        "FECB-14": (322, 24),
    }
    seen = set()

    @cache
    def propagated(t):
        s, y = parts(t)
        if level(s) <= 30:
            return relations(3, t)
        seen.add(t)
        assert dim(t) == C[s]["stable"][y]
        X = coord(t)
        cols, offset = [], 0
        for line in Path("source", t).read_text().splitlines():
            a, b, _ = line.split()
            k = a + "-" + b
            block = take(X, range(offset, offset + dim(k)))
            cols.append(block * propagated(k))
            offset += dim(k)
        assert offset == X.ncols()
        Z = span(cat(*cols))
        M = take(load("r3/" + t), find(t))
        assert not M * Z
        assert (dim(t), M.rank()) == higher[t]
        assert M.rank() + Z.ncols() == dim(t)
        print("constant", t, dim(t), M.rank(), Z.ncols(), flush=True)
        return Z

    t = "FECB-14"
    K = propagated(t)
    assert seen == set(higher)
    U = axes(4, t)
    L = append("FCCB-12", t) * axes(3, "FCCB-12")
    A = cat(U, L, relations(4, t))
    assert K * solve(K, A) == A
    assert not take(load("r3/" + t), find(t)) * A
    print("zero constant restriction", A.ncols())


def digest_quadratic(p):
    def rational(a, b):
        return [int(x.p) * pow(int(x.q), -1, p) % p for x in deletion(a, b).entries()]

    compare(p, find, rational)


def exchange():
    t, u = "FECB-14", "DCC-8"
    P = ["ECCA-10", "EDC-10", "FCC-10"]
    T = ["EDCB-12", "FCCB-12", "FDCA-12"]
    assert set(P + T) == {
        a.name
        for a in Path("pick").iterdir()
        if dim(a.name) and contained(a.name, t) and contained(u, a.name)
    }

    def transition(before, after):
        return Mat(
            [
                [
                    interchange(parts(u)[0], parts(v)[0], parts(t)[0], parts(s)[0])
                    for v in before
                ]
                for s in after
            ]
        )

    A = transition(P, T)
    assert A * transition(T, P) == ident(3)
    M = {s: deletion(s, u) * deletion(t, s) for s in P + T}
    for i, s in enumerate(T):
        assert M[s] == sum(
            (M[v] * A[i, j] for j, v in enumerate(P)), Mat(dim(u), dim(t))
        )
    assert take(A, [2]) == Mat([[Q(-48, 5)], [Q(7, 10)], [Q(1, 2)]])
    print("exchange", 3 * dim(t) * dim(u), "entries")
    print(A)


def test():
    assert records() == json.loads((SMALL / "results/recipes.json").read_text())
    print("common recipes", len(records()))
    show()
    bottom()
    low = Mat([[0, Q(1, 12)], [1, 0]])
    data = {
        "FCC-10": (Mat([[Q(8, 45)], [Q(256, 45)]]), Mat([[0, Q(375, 29)]])),
        "EDCB-12": (low, Mat([[0, Q(-20480, 29)], [0, Q(-7680, 29)]])),
        "FCCB-12": (low, Mat([[0, Q(4480, 87)], [0, Q(560, 29)]])),
        "FDCA-12": (
            Mat([[Q(-1, 4), Q(2, 9)], [0, Q(64, 9)]]),
            Mat([[0, 0], [0, Q(150, 29)]]),
        ),
    }
    for s, (a, b) in data.items():
        assert restrict(3, s, "DCC-8") == a
        assert restrict(4, "FECB-14", s) == b
        assert Mat([[32, -1]]) * a * b == Mat(1, 2)
    for tag in ("EDCB", "FCCB"):
        M = load(SMALL / "results" / (tag + ".quot"))
        assert M.nrows() >= 8
        for j in [0, 1]:
            assert M[7, j] and 3 * M[6, j] == 8 * M[7, j]
    for p in [251, 239]:
        digest_quadratic(p)
    exchange()
    lower_constant()


def build():
    chart.construct(instrument)
    chart.check()
    quadratic()
    f = Path("assembly.py")
    s = f.read_text()
    assert s.count("(4, 7)") == 1
    f.write_text(s.replace("(4, 7)", "(2, 3, 4, 7)"))
    for k in ["2", "3"]:
        Path("r" + k).mkdir()
        with open("w" + k, "w") as f:
            chart.rational.run(sys.executable, "-B", "assembly.py", k, 0, ALG, stdout=f)
        with open("l" + k, "w") as f:
            chart.rational.run("../planes", "../w" + k, cwd="r" + k, stdout=f)
    test()


if __name__ == "__main__":
    with TemporaryDirectory(suffix=".nosync") as tmp, chdir(tmp):
        build()
