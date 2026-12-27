"""Full Weyl images modulo individual translated quadratic products."""

from collections import Counter
from functools import cache
import sys
from flint import fmpz, nmod_mat
from origin import BASE, words

sys.path.insert(0, str(BASE / "su3_residue_20261224"))
from diagonal import columns  # noqa: E402
from cartan import pair, rows, mask  # noqa: E402


@cache
def project(w):
    """Substitute the triangular product with pivot w on the simple diagonal."""
    p = pair(w)
    if not p:
        return {w: 1}
    assert p[w] == 1
    z = Counter()
    for v, t in p.items():
        if v != w:
            for u, c in project(v).items():
                z[u] -= c * t
    return {u: v for u, v in z.items() if v}


def bound(h, d, prime):
    assert fmpz(prime).is_prime()
    values = []
    loc = {}
    total = miss = 0
    for w in words(0, h):
        assert len(w) < d + h
        x = tuple(sorted((1,) * (d + h - len(w)) + tuple(map(mask, w))))
        block, dims = rows(x)
        total += len(block)
        miss += sum(not pair(sm) for (_, sm), *_ in block)
        for col in columns(block, dims, prime).tolist():
            z = Counter()
            for ((cen, sm), *_), a in zip(block, col, strict=True):
                if a:
                    for key, t in project(sm).items():
                        z[loc.setdefault((cen, key), len(loc))] += a * t
            values.append(z)
    assert len(loc) <= miss
    M = nmod_mat(len(values), len(loc), prime)
    for i, z in enumerate(values):
        for j, t in z.items():
            M[i, j] = t % prime
    rank = M.rank()
    return total, miss, len(values), rank, miss - rank


def verify():
    for d, total, gap in (
        (17, 2349, 30),
        (16, 2120, 59),
        (15, 1895, 98),
        (14, 1666, 149),
    ):
        r = bound(2, d, 1000003)
        assert r == bound(2, d, 1000033)
        assert r[0] == total and r[1] == 686 and r[4] == gap
        print("Degree, reflected, unmatched, columns, rank, quotient bound", d, *r)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    verify()
