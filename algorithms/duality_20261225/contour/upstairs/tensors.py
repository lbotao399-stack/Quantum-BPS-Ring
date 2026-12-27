"""Generate the universal, five-plane and lower multiplicity matrices."""

from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("run with assertions")
HERE = Path(__file__).resolve().parent
ORIGIN = HERE.parent / "origin"
sys.path.insert(0, str(HERE.parent))
import generate as g  # noqa: E402
from generate import r, stage, call, ALG, diagram, replace  # noqa: E402
from origin.verify import axes, c, stable  # noqa: E402
from data34 import horizontal, vertical  # noqa: E402

# Input, through the diagram after one removal, output.
EXTRA = [("HDAA", "GDAA", "GECA")]


def shape(t):
    return "Shape{" + ",".join(map(str, diagram(t))) + "}"


def quartics():
    block = (ORIGIN / "extra.inc").read_text().split('if (label == "GECA-14")')[0]
    block = replace(block, "d == y + 2", "(d == y + 2 || d == y + 1)")
    block = replace(
        block,
        "vary(q, p, v.x, Z);",
        "if (d==y+1) first(q,p,v.x,Z); else vary(q,p,v.x,Z);",
    )
    for s, m, t in EXTRA:
        u, v, z = map(diagram, (s, m, t))
        y = sum(z) - 2
        assert not all(a <= b for a, b in zip(u, z + (0,) * len(u)))
        assert sum(v) == y - 1 and sum(u) == y and vertical(v, u) and horizontal(v, z)
        # The unique common diagram in S^3 times the source and V times
        # the target must survive evaluation on three even and two odd slots.
        common = [a for a in c.partitions(y + 3) if horizontal(u, a) and vertical(z, a)]
        assert len(common) == 1 and common[0][3] <= 2
        block += f"""
        if (label == "{t}-{y}") {{
          auto key = make_pair({shape(s)}, {y - 2});
          auto &v = history.at(key);
          auto Z = zeros(space, v.n);
          Paths q(key.first, 0);
          moment(q, p, {shape(m)}, v.x, Z);
          sources.push_back({{key, -1}});
          M = hcat(M, gather(Z));
        }}
        """
    return block


def prepare(w):
    with redirect_stdout(StringIO()):
        r.previous.sources(w)
    tags = ["HEEB", "JCCB", "IDCB"] + [s for s, _, _ in EXTRA]
    f = w / "assembly.py"
    source = replace(f.read_text(), '["FECB","GFD"]', repr(tags))
    source = replace(source, "min(14,", "min(18,")
    source = replace(source, "(4, 7)", "(2, 3, 4, 5, 9)")
    # exchange(i,j,p) is empty outside these length-two paths.
    source = replace(
        source,
        "for i, j in product(range(N), repeat=2):\n        m = exchange",
        "for i in range(N):\n      for j in sorted({j for k in steps(i) for j in steps(k)}):\n        m = exchange",
    )
    f.write_text(source)
    f = w / "planes.cpp"
    source = replace(
        f.read_text(),
        '#include "moment.cpp"',
        '#include "moment.cpp"\n#include "first.hpp"',
    )
    a = source.index("  if (y == 14 && d == 16)")
    b = source.index("  auto z = Factor(Mat(M));", a)
    source = source[:a] + quartics() + source[b:]
    source = replace(source, "unitary == 7", "unitary == 9")
    source = replace(source, "unitary != 7", "unitary != 9")
    source = replace(source, "y <= 14;", "y <= 18;")
    source = replace(
        source,
        "n - y <= (y<=12?4:3)",
        """n-y<=2 && (unitary!=2 || y<=8)
                && (unitary!=3 || y<=16)
                && (inside(t,Shape{8,5,5,2}) || len(t)==1 ||
                    ((unitary<=3 || unitary==9) && y<=16))""",
    )
    f.write_text(source)
    source = (ORIGIN / "strips.cpp").read_text()
    source = replace(source, '"l8"', '"l9"')
    source = replace(source, '"r8/"', '"r9/"')
    source = replace(source, "      if (y == 16 && rem == 2)\n        continue;\n", "")
    assert source.count("y < 16") == 2
    source = source.replace("y < 16", "y < 18")
    source = replace(source, "rem > 6", "rem > 8")
    source = replace(source, "y <= 6", "y <= 8")
    (w / "strips.cpp").write_text(source)
    matrix = (ORIGIN / "bounds.cpp").read_text().split("// Each row tests")[0]
    (w / "matrix.hpp").write_text(matrix)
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
        "-I",
        ORIGIN,
        "-I",
        w,
    ]
    call(w, *flags, "planes.cpp", *stage.SOURCES, *stage.LIB, "-o", "planes")
    for source in (w / "strips.cpp", HERE / "relations.cpp"):
        call(
            w, *flags, source, stage.FRONT / "field.cpp", *stage.LIB, "-o", source.stem
        )


def check(d, rank):
    for row in (d / f"l{rank}").read_text().splitlines():
        t, y, full, _, n, *_ = row.split()
        shape0 = diagram(t)
        y, n = int(y), int(n)
        if rank == 9:
            s = stable(y, sum(shape0) - y)
            assert sum(v * c.character(shape0, z) for z, v in s.items()) == n, (t, y)
        elif sum(shape0) == y:
            assert int(full) == n
        elif rank in (3, 4) and g.level(shape0) <= (30 if rank == 3 else 34):
            tab, plane = (g.THREE, g.PLANE3) if rank == 3 else (g.C, g.PLANE)
            assert shape0 in tab and plane[shape0, y] == n, (rank, t, y, n)


def build(w, p):
    d = w / str(p)
    for folder in ("pick", "source", "r9", "r5", "r4", "r3", "r2", "del", "id"):
        (d / folder).mkdir(parents=True)
    axes(d, p)
    for rank in (9, 5, 4, 3, 2):
        if rank in (3, 4):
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
            "inputs",
            p,
            rank,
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
    call(d, w / "relations", str(p))
    return d
