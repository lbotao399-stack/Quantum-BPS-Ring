"""Recover exact marked relations from products, translations and contours."""

from contextlib import chdir, redirect_stdout
from hashlib import sha256
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import sys

from flint import nmod_mat

from hashmaps import compare
from labels import C, PLANE, THREE, PLANE3, level, name, scan
from data34 import ALG, MARKED, diagram, horizontal, vertical
import relations34 as r

HERE = Path(__file__).resolve().parent
stage = r.stage
call = r.previous.call
replace = r.previous.replace


def insertions():
    goal = diagram("FFCA")
    out = []
    for k in (1, 2, 3):
        for t in sorted(C, reverse=True):
            if sum(t) != 13 + k or C[t]["stable"][12] <= PLANE[t, 12]:
                continue
            for mid in sorted(C, reverse=True):
                if sum(mid) == 13 and vertical(mid, t) and horizontal(mid, goal):
                    out.append((k, name(t), mid))
    return out


def parents():
    return {s for _, s, _ in insertions()}


def active(rank):
    with redirect_stdout(StringIO()):
        z = scan(rank)
    return {name(t) + "-" + str(y): h - excess for t, y, h, excess in z}


def sources(w, tags):
    with redirect_stdout(StringIO()):
        r.previous.sources(w)
    f = w / "assembly.py"
    v = replace(f.read_text(), '["FECB","GFD"]', repr(sorted(tags)))
    f.write_text(replace(v, "in (4, 7)", "in (3, 4, 7)"))
    f = w / "planes.cpp"
    extra = []
    for k, tag, mid in insertions():
        left = ",".join(map(str, diagram(tag)))
        through = ",".join(map(str, mid))
        extra.append("{{" + left + "},{" + through + "}}")
    v = replace(
        f.read_text(),
        '#include "rank.hpp"',
        '#include "pair.cpp"\n#include "lower.cpp"\n#include "rank.hpp"',
    )
    v = replace(
        v,
        "  if (y == 14 && d == 16) {",
        """
  if(y==12 && d==14) {
    for(auto &[key,v]:history){
      auto &[s,k]=key;
      if(k!=10 || degree(s)!=11 || !horizontal(s,t))continue;
      auto Z=zeros(space,v.n);Paths q(s,0);vary(q,p,v.x,Z);
      sources.push_back({key,3});M=hcat(M,gather(Z));
    }
  }
  if (y == 14 && d == 16) {""",
    )
    v = replace(
        v,
        "  auto z = Factor(Mat(M));",
        """
  if (label == "FFCA-14") {
    const vector<pair<Shape,Shape>> actions = {
"""
        + ",\n".join(extra)
        + """
    };
    int op=-2;
    for (const auto &[s,mid]:actions) {
      auto key = make_pair(s, 12);
      auto &v = history.at(key);
      auto Z = zeros(space, v.n);
      Paths q(s, 0);
      if (degree(s)==14)
        moment(q,p,mid,v.x,Z);
      else
        packet_action(q,p,mid,v.x,Z);
      sources.push_back({key,op--});
      M = hcat(M,gather(Z));
    }
    for (auto s:{Shape{7,6,4},Shape{7,7,3}}) {
      auto key=make_pair(s,14);
      auto &v=history.at(key);
      auto Z=zeros(space,v.n);
      Paths q(s,0);
      lower_quadratic(q,p,Shape{6,6,3},v.x,Z);
      sources.push_back({key, -200});
      M=hcat(M,gather(Z));
    }
  }
  auto z = Factor(Mat(M));""",
    )
    above = {
        10: ["FCCAA", "FDCA", "GCCA", "GDD"],
        12: ["HCCAA", "HDCA", "ICCA", "HDD", "IDC"]
        + [s for k, s, _ in insertions() if k == 3],
    }
    conditions = [
        "n - y <= 3",
        "y <= 8 && n - y <= 5",
        "y<=12 && n - y <= 5 && inside(t,Shape{9,4,4})",
        "y <= 10 && n-y<=4 && n<=14",
    ]
    for length, labels in above.items():
        for a in sorted(set(labels)):
            cond = ",".join(map(str, diagram(a)))
            conditions.append(f"y == {length} && inside(t,Shape{{{cond}}})")
    condition = "(" + " || ".join(conditions) + ') && !(serial(t) == "FFCA" && y == 14)'
    v = replace(v, "n - y <= (y<=12?4:3)", condition)
    # Some additional sources have the same number of boxes as FFCA.
    # There is no larger shape containing FFCA in this level range.
    assert v.rstrip().endswith("}")
    v = replace(
        v,
        "    int n = degree(t);",
        """    int n = degree(t);
    int level = 2*n;
    for(int l=3;l<len(t);++l) level+=t[l];
    if (unitary == 3 && level > 30) continue;
""",
    )
    v = replace(v, "y <= 14; y += 2", "y <= (unitary==3?12:14); y += 2")
    f.write_text(v.rstrip()[:-1] + "  if (unitary!=3) compute(Shape{6,6,3,1},14);\n}\n")
    flags = [
        stage.CXX,
        "-std=c++20",
        "-O3",
        "-I",
        stage.FRONT,
        "-I",
        MARKED / "planes",
        "-I",
        HERE,
    ]
    call(w, *flags, "planes.cpp", *stage.SOURCES, *stage.LIB, "-o", "planes")
    call(
        w,
        *flags,
        HERE.parent / "level34" / "deletion.cpp",
        stage.FRONT / "field.cpp",
        *stage.LIB,
        "-o",
        "deletion",
    )


def planes(w, p, ranks):
    d = w / str(p)
    for folder in ("pick", "source", "del", "r7", *(f"r{x}" for x in ranks)):
        (d / folder).mkdir(exist_ok=True, parents=True)
    for n in ("7", *map(str, ranks)):
        with (d / ("w" + n)).open("w") as f:
            call(d, sys.executable, "-B", w / "assembly.py", ALG, n, str(p), stdout=f)
        print(
            "input",
            p,
            n,
            *(sha256((d / (s + n)).read_bytes()).hexdigest() for s in ("w", "pow")),
            flush=True,
        )
        with (d / ("l" + n)).open("w") as f:
            call(d / ("r" + n), w / "planes", "../w" + n, stdout=f)

    with (d / "stats").open("w") as f:
        call(d, w / "deletion", str(p), stdout=f)
    print(*(d / "stats").read_text().split()[:4], flush=True)


def check(d, rank, p):
    r.P = p
    target = active(rank)
    todo = dict(target)
    ops = insertions()
    diag = {}
    data, plane = (THREE, PLANE3) if rank == 3 else (C, PLANE)
    done = {}
    with chdir(d):
        for line in Path("l7").read_text().splitlines():
            a, b, _, _, n, *_ = line.split()
            t, y, k = diagram(a), int(b), int(n)
            if rank == 3 and (level(t) > 30 or y > 12):
                continue
            assert k == data[t]["stable"][y], (rank, a, b, k)
            if not k:
                continue
            tag = a + "-" + b
            picks = list(map(int, Path("pick", tag).read_text().split()))
            assert k == len(picks)
            D = r.matrix(f"r{rank}/" + tag)
            assert D.nrows() == plane[t, y], (rank, tag, D.nrows(), plane[t, y])
            M = r.columns(D, picks)
            assert M.rank() == D.nrows()
            if k == M.nrows():
                done[tag] = nmod_mat(k, 0, p)
                continue
            diag[tag] = r.kernel(M)
            if tag not in target:
                done[tag] = diag[tag]
                continue
            A = r.matrix("r7/" + tag)
            B = r.columns(A, picks)
            parts = []
            offset = 0
            last = 0
            steps = []
            for v in Path("source", tag).read_text().splitlines():
                parent, ell, h = v.split()
                op = int(h)
                R = done[parent + "-" + ell]
                idx = range(offset, offset + R.nrows())
                offset += R.nrows()
                if not R.ncols():
                    continue
                channel = op
                if op == -200:
                    assert tag == "FFCA-14" and ell == "14" and parent in ("GFD", "GGC")
                    channel = -4
                elif op <= -2:
                    h, origin, mid = ops[-2 - op]
                    assert origin == parent and tag == "FFCA-14" and ell == "12"
                    channel = -h
                if (channel == 3 or channel < 0) and channel != last:
                    steps.append((str(channel), r.cat(k, parts).rank()))
                    last = channel
                if op <= -2:
                    assert M * B.solve(r.columns(A, idx)) == r.columns(D, idx)
                if op == -200:
                    # Overestimate the available relations by all diagonal identities.
                    W = r.columns(A, idx) * diag[parent + "-" + ell]
                    assert W.rank() == {"GFD": 65, "GGC": 58}[parent]
                    assert r.cat(k, [*parts, W]).rank() == 83
                parts.append(r.columns(A, idx) * R)
                assert not r.columns(D, idx) * R, (tag, parent, ell, op)
            assert offset == A.ncols() == D.ncols()
            Z = r.basis(r.cat(k, parts))
            L = B.solve(Z) if Z.ncols() else nmod_mat(k, 0, p)
            assert not M * L
            print(
                "rank",
                rank,
                tag,
                k,
                k - M.nrows(),
                target[tag],
                L.ncols(),
                *(f"{a}={m}" for a, m in steps),
                flush=True,
            )
            if tag == "FFCA-14":
                assert steps == [
                    ("3", 82),
                    ("-1", 83),
                    ("-2", 83),
                    ("-3", 83),
                    ("-4", 83),
                ]
                assert L.ncols() == 83
            if L.ncols() == target[tag]:
                todo.pop(tag)
            done[tag] = L
    return todo, done, diag


def deletion(d, low, lo_diag, high, hi_diag):
    key = "FFCA-14"
    dest = "FDCA-12"
    B = r.matrix(d / "del" / (key + "-FDCA"))
    K = hi_diag[key]
    proj = r.kernel(low[dest].transpose()).transpose()
    z = proj * B
    assert not r.kernel(lo_diag[dest].transpose()).transpose() * B * K
    assert not z * high[key]
    assert (z * K).rank() == 1
    exact = K * r.kernel(z * K)
    assert exact.ncols() == 84 and not z * exact
    assert r.cat(K.nrows(), [high[key], exact]).rank() == 84
    print(
        "deletion", key, dest, K.ncols(), (z * K).rank(), high[key].ncols(), flush=True
    )


def digest_quadratic(d, p):
    r.P = p

    def find(tag):
        return list(map(int, (d / "pick" / tag).read_text().split()))

    def read(a, b):
        return [
            int(i) for i in r.matrix(d / "del" / (a + "-" + b.split("-")[0])).entries()
        ]

    compare(p, find, read)


def run(w):
    tags = (
        {"HDAA"} | set(parents()) | {t.split("-")[0] for i in (3, 4) for t in active(i)}
    )
    sources(w, tags)
    for p in (251, 239):
        planes(w, p, (4, 3))
        d = w / str(p)
        todo, low, lo_diag = check(d, 3, p)
        assert not todo, todo
        todo, high, hi_diag = check(d, 4, p)
        assert todo == {"FFCA-14": 84}, todo
        deletion(d, low, lo_diag, high, hi_diag)
        digest_quadratic(d, p)


if __name__ == "__main__":
    for s in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[s] = "1"
    with TemporaryDirectory(suffix=".nosync") as root:
        run(Path(root).resolve())
