"""Test the entire Cartan multiplicity at the first rank-four primitive."""

import sys
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "mixed" / "line"))
import chart as chart  # noqa: E402
from basis import cat, ker, load, piv, find, take, stack, pick, Q, Mat  # noqa: E402


def instrument():
    p = Path("planes.cpp")
    old = "  auto z = Factor(Mat(M));"
    shutil.copyfile(HERE / "contractions.hpp", "contractions.hpp")
    s = p.read_text().replace(
        "void compute(", '#include "contractions.hpp"\nvoid compute('
    )
    assert s.count(old) == 1
    p.write_text(
        s.replace(
            old,
            """
  test(p, y, M);
  if (unitary == 4 && serial(t) == "FCCB" && y == 12)
    writefile("FCCB.raw", M);
  if (unitary == 4 && serial(t) == "FECB" && y == 14) {
    writefile("FECB.raw", M);
    Paths q(decode("FCCB"), 0);
    auto srcSpace = q.spaces(12);
    int m = size_of(srcSpace);
    auto src = scatter(eye(m), srcSpace);
    Mat out(n, m);
    for (int i = 0; i < gen.at(2).m; i++)
      if (gen.at(2)[i][0]) {
        auto dst = zeros(space, m);
        multiply(q, p, 12, 2, i, src, dst);
        out.view().plus(gather(dst), gen.at(2)[i][0]);
      }
    writefile("FECB.quadratic", out);
  }
"""
            + old,
        )
    )


def check():
    A = take(load("r4/FCCB.raw"), find("FCCB-12"))
    B = load("r4/FECB.raw")
    U = load("r4/FECB.quadratic")
    i = 0
    for row in Path("source/FECB-14").read_text().splitlines():
        tag, y, h = row.split()
        if tag == "FCCB" and y == "12":
            assert h == "2" and U * A == take(B, range(i, i + A.ncols()))
            break
        i += len(find(tag + "-" + y))
    else:
        raise ValueError("missing quadratic parent")
    assert (A.nrows(), U.ncols(), U.nrows(), B.nrows()) == (122, 122, 270, 270)
    T = cat(B, U)
    for p in [251, 239]:
        print(
            p,
            "source, target, map, joint",
            *(len(piv(x, p)) for x in (A, B, U, T)),
            flush=True,
        )
    assert len(piv(T)) == 244 and U.rank() == 122 and A.rank() == 65 and B.rank() == 189
    J = take(T, piv(T))
    K = ker(J.transpose()).transpose()
    assert K.nrows() == 26 and not K * T
    N = ker(ker(B.transpose()).transpose() * U)
    assert N.ncols() == 67 and len(piv(cat(N, A))) == 67
    print("rational rank", J.ncols(), flush=True)
    C = load("r4/FCCA.raw")
    assert C.nrows() == 20 and C.rank() == 12
    H = ker(C.transpose()).transpose()
    blocks = [H * load("r4/FCCA." + tag) for tag in ("ECCA", "FCBA")]
    for block in blocks:
        assert not block * A and block.rank() == 8 and (block * N).rank() == 1
    indices = [i - A.ncols() for i in piv(cat(A, N)) if i >= A.ncols()]
    assert indices == [1, 4]
    F = stack(*blocks)
    D = pick(F * take(N, indices), [0, 8])
    assert D == Mat([[Q(4, 70875), Q(-4, 1575)], [0, Q(-16, 4725)]])
    assert D.det() == Q(-64, 334884375)
    assert F.rank() == 16 and (F * N).rank() == 2
    print(
        "quadratic contour",
        C.nrows(),
        C.rank(),
        F.rank(),
        N.ncols(),
        (F * N).rank(),
        N.ncols() - (F * N).rank(),
    )
    print(D)
    print("determinant", D.det())
