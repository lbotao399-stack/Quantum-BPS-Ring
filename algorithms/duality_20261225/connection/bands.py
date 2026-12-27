"""Rebuild signed identity bands. Use lexicographic pivoting in the old field engine."""

from hashlib import sha256
from pathlib import Path
from subprocess import PIPE
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
IDEAL = HERE.parents[1] / "so9_sp4_marked_20261221" / "ideal"
sys.path.insert(0, str(IDEAL))
import replay as old  # noqa: E402


def compile_in(work):
    old.compile_in(work, [])
    source = (old.FRONT / "field.cpp").read_text()
    assert sha256(source.encode()).hexdigest() == (
        "4dc5d44db88a7a2c578ecc1363000803ab65e602466b0b3dba576ad580fed4ce"
    )
    # An eligibility scan must include all unsolved rows, in original order.
    start = source.index("    int l = k;\n    while (l < h")
    end = source.index("    if (l == h)", start)
    source = (
        source[:start]
        + """
    int l = h;
    for (int a = k; a < h; ++a)
      if (mod(tmp[a*w+b]) && (l == h || rows[i+a] < rows[i+l]))
        l = a;
"""
        + source[end:]
    )
    source = source.replace(
        "panel(h, j, A.m - h, w, true);", "panel(h, j, A.m - h, w, false);"
    )
    (work / "profile.cpp").write_text(source)
    old.command(
        work,
        old.CXX,
        "-std=c++20",
        "-O3",
        "-I",
        old.FRONT,
        "-I",
        work,
        HERE / "bands.cpp",
        work / "profile.cpp",
        *old.LIB,
        "-o",
        "bands",
    )


def degree(word):
    return sum(ord(k) - 64 for k in word)


def main(work, cases):
    compile_in(work)
    for idx in cases:
        group, act, _ = old.CASES[idx]
        dims = old.read(group)
        words = [k for k in act.split() if k.isupper()]
        keys = {f"{t}:{i}" for t in words for i in range(degree(t) - 2, degree(t) + 1)}
        with (work / "input").open("w") as f:
            old.command(
                work,
                sys.executable,
                "-B",
                IDEAL / "identities.py",
                group,
                *sorted(keys),
                stdout=f,
            )
        print(
            "branch table",
            idx,
            sha256((work / "input").read_bytes()).hexdigest(),
            flush=True,
        )
        n = 3 if idx < 2 else 2
        for off in range(0, len(words), n):
            band = words[off : off + n]
            diag = [dims[t]["ideal_out"][degree(t) - 2] for t in band]
            size = [
                sum(dims[t]["relations"][degree(t) - d] for t in band) for d in (1, 2)
            ]
            hit = int(band[0] != "DCCBB")
            expected = (
                [diag[0], hit, diag[1]]
                if n == 2
                else [diag[0], 0, hit, diag[1], 0, diag[2]]
            )
            for p in (251, 239):
                with TemporaryDirectory(dir=work) as sub:
                    out = old.command(
                        sub, work / "bands", work / "input", str(p), *band, stdout=PIPE
                    )
                (row,) = [a for a in out.stdout.splitlines() if a.startswith("profile")]
                print(group, p, *band, row.partition(" cpu ")[0], flush=True)
                print(row.partition(" cpu ")[2], file=sys.stderr, flush=True)
                assert list(map(int, row.partition(" cpu ")[0].split()[1:])) == [
                    *size,
                    sum(expected),
                    *expected,
                ]


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    with TemporaryDirectory() as tmp:
        main(Path(tmp), [int(x) for x in sys.argv[1:]] or range(3))
