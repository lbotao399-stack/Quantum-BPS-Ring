"""Exact upper and lower bounds in the 20 Taylor sectors of the quartic."""

from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import struct
import sys

if not __debug__:
    raise RuntimeError("enable assertions")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import generate as g  # noqa: E402
from generate import r, stage, call, ALG, diagram, name, replace  # noqa: E402
import data34 as q  # noqa: E402

sys.path.insert(0, str(ALG / "so11_window_20261220"))
from spectrum import c, stable  # noqa: E402


def targets():
    mids = [m for m in q.C if sum(m) == 15 and q.vertical(m, diagram("FECB"))]
    assert sorted(map(name, mids)) == ["EECB", "FDCB", "FEBB", "FECA"]
    tags = []
    for t in c.partitions(18):
        if sum(t[3:]) <= 2 and any(q.horizontal(m, t) for m in mids):
            tags.append(name(t))
    assert len(tags) == 20
    return sorted(tags)


def prepare(w):
    with redirect_stdout(StringIO()):
        r.previous.sources(w)
    tags = targets() + ["FECAA", "HDAA", "FDCA", "GECA", "FFCA"]
    f = w / "assembly.py"
    source = replace(f.read_text(), '["FECB","GFD"]', repr(tags))
    source = replace(source, "min(14,", "min(16,")
    f.write_text(replace(source, "(4, 7)", "(3, 4, 8)"))
    f = w / "planes.cpp"
    source = f.read_text()
    start = source.index("  if (y == 14 && d == 16)")
    stop = source.index("  auto z = Factor(Mat(M));", start)
    source = source[:start] + '#include "extra.inc"\n' + source[stop:]
    source = replace(source, "unitary == 7", "unitary == 8")
    source = replace(source, "unitary != 7", "unitary != 8")
    source = replace(source, "y <= 14;", "y <= 16;")
    source = replace(
        source, "n - y <= (y<=12?4:3)", "n-y <= 2 && (unitary!=3 || y<=12)"
    )
    f.write_text(source)
    flags = [
        stage.CXX,
        "-std=c++20",
        "-O3",
        "-I",
        stage.FRONT,
        "-I",
        g.MARKED / "planes",
        "-I",
        HERE,
    ]
    call(w, *flags, "planes.cpp", *stage.SOURCES, *stage.LIB, "-o", "planes")
    for group in ("strips", "bounds"):
        call(
            w,
            *flags,
            HERE / (group + ".cpp"),
            stage.FRONT / "field.cpp",
            *stage.LIB,
            "-o",
            group,
        )


def axes(d, p):
    # Input and output coordinates calibrated by the rational deletion maps.
    rows = (HERE.parents[1] / "mixed/line/basis.txt").read_text().splitlines()
    a, b = map(int, rows[0].split())
    assert (a, b) == (322, 2)
    entries = bytearray(a * b)
    for row in rows[1:]:
        i, j, v = row.split()
        x = Fraction(v)
        k = x.numerator * pow(x.denominator, -1, p)
        entries[b * int(i) + int(j)] = ((k + p // 2) % p - p // 2) & 255
    (d / "axes.bin").write_bytes(struct.pack("ii", a, b) + entries)


def check(d, rank):
    # No use of the calculated column ranks to define the free dimensions.
    reached = set()
    for row in (d / f"l{rank}").read_text().splitlines():
        t, y, _, _, n, *_ = row.split()
        shape = diagram(t)
        y, n = int(y), int(n)
        if rank == 8:
            s = stable(y, sum(shape) - y)
            assert sum(v * c.character(shape, z) for z, v in s.items()) == n, (
                shape,
                y,
                n,
            )
            if sum(shape) == 18:
                reached.add(t)
        elif q.level(shape) <= (30 if rank == 3 else 34):
            tab, plane = (g.THREE, g.PLANE3) if rank == 3 else (g.C, g.PLANE)
            assert shape in tab and plane[shape, y] == n, (rank, t, y, n)
    if rank == 8:
        assert reached == set(targets())


def trial(w, p):
    d = w / str(p)
    for folder in ("pick", "source", "r8", "r4", "r3", "del"):
        (d / folder).mkdir(parents=True)
    axes(d, p)
    for rank in (8, 4, 3):
        print("inputs", p, rank, end=" ")
        if rank != 8:
            (d / f"rules{rank}").write_text(
                "".join(f"{s} {n}\n" for s, n in g.active(rank).items())
            )
        with (d / f"w{rank}").open("w") as f:
            call(
                d,
                sys.executable,
                "-B",
                w / "assembly.py",
                ALG,
                str(rank),
                str(p),
                stdout=f,
            )
        print(
            *(
                sha256((d / f"{x}{rank}").read_bytes()).hexdigest()
                for x in ("w", "pow")
            ),
            flush=True,
        )
        with (d / f"l{rank}").open("w") as f:
            call(d / f"r{rank}", w / "planes", f"../w{rank}", stdout=f)
        check(d, rank)
    call(d, w / "strips", str(p))
    g.digest_quadratic(d, p)
    call(d, w / "bounds", str(p))


if __name__ == "__main__":
    for env in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[env] = "1"
    with TemporaryDirectory(suffix=".nosync") as root:
        work = Path(root).resolve()
        prepare(work)
        for prime in (251, 239):
            trial(work, prime)
