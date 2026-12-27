"""Two-prime certificates and rational verification of the eight witnesses."""

from contextlib import redirect_stdout
from io import StringIO
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from flint import nmod_mat
from tensors import HERE, diagram, g, horizontal, r, prepare, build, call
from labels import scan  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def outputs():
    with redirect_stdout(StringIO()):
        table = scan(4)
    assert all(sum(t) - y >= 2 for t, y, _, n in table if n)
    active = {g.name(t): n for t, y, _, n in table if sum(t) - y == 2 and n}
    possible = {
        t: n for t, n in active.items() if horizontal(diagram(t), diagram("HECB"))
    }
    assert possible == dict(HCC=1, HEC=1, GECA=1, HDCA=1, FECB=2, GDCB=1, HCCB=1)
    print("positive outputs", sorted(possible.items()))
    parents = sorted(
        g.name(t) for t in g.C if sum(t) == 14 and horizontal(t, diagram("FECB"))
    )
    assert parents == "EDCB EEBB EECA FCCB FDBB FDCA FEBA FEC".split()
    assert not set(parents) & set(active)
    print("quadratic parents", *parents, flush=True)


def witness(d, tag, path):
    r.P = 251
    two = tag == "HECB-16"
    rows = [[int(v) for v in row.split()] for row in path.read_text().splitlines()]
    assert len(rows) == (2 if two else 6)
    V = nmod_mat(rows, r.P).transpose()
    assert V.nrows() == (1844 if two else 2416)
    stacked = []
    for low in ["FECB"] if two else ["FECB", "FEE", "HEC", "EEEA"]:
        M = r.matrix(d / "del" / (tag + "-" + low)) * V
        L = r.matrix(d / "id" / (low + "-14"))
        Q = r.kernel(L.transpose()).transpose() * M
        rank = Q.rank()
        assert rank == (2 if low in ["FECB", "FEE"] else 1)
        stacked.append(Q.transpose())
        if low == "FECB":
            A = r.cat(322, [L, r.matrix(d / "axes.bin")])
            B, n = A.transpose().rref()
            assert n == 133 and L.ncols() == 131
            piv = [next(j for j in range(B.ncols()) if B[i, j]) for i in range(n)]

            def sub(X):
                return r.columns(X.transpose(), piv).transpose()

            coeff = sub(A).solve(sub(M))
            assert A * coeff == M
            coord = r.columns(coeff.transpose(), [131, 132]).transpose()
            assert coord.rank() == 2
            if two:
                assert (
                    coord == nmod_mat([[23, 70], [0, 93]], 251)
                    and int(coord.det()) == 131
                )
            print(
                tag,
                "FECB coordinates mod 251",
                [[int(x) for x in row] for row in coord.tolist()],
            )
    rank = r.cat(len(rows), stacked).rank()
    assert rank == len(rows)
    print(
        tag,
        "joint witness rank",
        rank,
        "nonzero entries",
        *[sum(bool(i) for i in row) for row in rows],
        flush=True,
    )


if __name__ == "__main__":
    for env in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[env] = "1"
    outputs()
    with TemporaryDirectory(suffix=".nosync") as root:
        w = Path(root).resolve()
        call(w, sys.executable, "-B", HERE / "exchange.py")
        prepare(w)
        for p in (251, 239):
            d = build(w, p)
            if p == 251:
                for tag in ("HECB-16", "HEEB-18"):
                    witness(d, tag, HERE / (tag + ".txt"))
        call(w, sys.executable, "-Bu", HERE / "direct.py", w / "251")
