"""Quadratic associativity at the first mixed channel, with rational matrices."""

from collections import Counter
from itertools import product, combinations_with_replacement
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "finite"))
from mixed import basis, column  # noqa: E402

sys.path.insert(
    0, str(Path(__file__).resolve().parents[2] / "so7_sp3_mixed_20261223" / "exact")
)
from basis import Mat, ker  # noqa: E402


def check():
    x, y = basis(3), basis(2)
    keys = list(product(x, y))
    marks = list(product(range(3), basis(4)))
    D = Mat(len(marks), len(keys))
    for j, (v, w) in enumerate(keys):
        for b, c in column({v: 1}, {w: 1}).items():
            D[marks.index(b), j] = c
    K = ker(D)
    assert K.ncols() == 15
    pairs = list(combinations_with_replacement(y, 2))
    out = list(product(x, pairs))
    A = Mat(len(out), K.ncols() * len(y))
    for j, k in enumerate(product(range(K.ncols()), y)):
        i, u = k
        for z, (v, w) in enumerate(keys):
            r = out.index((v, tuple(sorted((w, u)))))
            A[r, j] += K[z, i]
    N = ker(A)
    assert A.rank() == 84 and N.ncols() == 6
    weights = Counter()
    for j in range(N.ncols()):
        rows = set()
        for m, (i, u) in enumerate(product(range(K.ncols()), y)):
            if N[m, j]:
                for z, (v, w) in enumerate(keys):
                    if K[z, i]:
                        rows.add(tuple((v + w + u).count(a) for a in range(3)))
        (a,) = rows
        weights[a] += 1
    assert all(
        h == 1 and tuple(sorted(a)) in {(1, 3, 3), (2, 2, 3)}
        for a, h in weights.items()
    )
    print("two commuting scalar quadratics", A.nrows(), A.ncols(), A.rank(), N.ncols())
    print("weights", sorted(weights))


if __name__ == "__main__":
    check()
