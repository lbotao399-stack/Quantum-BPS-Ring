"""Flags over Q. All input matrices are the coefficient matrices, without powers."""

from collections import Counter
from dataclasses import dataclass

from flint import fmpq_mat as Mat


def select(a, rows=None, cols=None):
    if rows is None:
        rows = range(a.nrows())
    if cols is None:
        cols = range(a.ncols())
    return Mat(len(rows), len(cols), [a[r, c] for r in rows for c in cols])


def stack(a, b):
    assert a.ncols() == b.ncols()
    return Mat(a.nrows() + b.nrows(), a.ncols(), a.entries() + b.entries())


def join(a, b):
    return stack(a.transpose(), b.transpose()).transpose()


def eye(n):
    a = Mat(n, n)
    for i in range(n):
        a[i, i] = 1
    return a


@dataclass
class Profile:
    pairs: list  # (input index, output index)
    right: Mat  # source basis columns
    left: Mat  # target basis columns
    source: tuple
    target: tuple

    def multiplicities(self):
        return Counter((self.source[c], self.target[r]) for c, r in self.pairs)

    def orders(self):
        return Counter(self.target[r] - self.source[c] for c, r in self.pairs)

    def unmatched(self):
        cols = {c for c, _ in self.pairs}
        rows = {r for _, r in self.pairs}
        return (
            [c for c in range(len(self.source)) if c not in cols],
            [r for r in range(len(self.target)) if r not in rows],
        )


def profile(a, source, target):
    """Lexicographic column sweep. Allows negative shifts."""
    m, n = a.nrows(), a.ncols()
    assert (m, n) == (len(target), len(source))
    order = sorted(range(m), key=target.__getitem__)
    left, right = eye(m), eye(n)
    pairs = []
    pivots = {}
    for c in sorted(range(n), key=source.__getitem__, reverse=True):
        v = [a[r, c] for r in range(m)]
        for r in order:
            x = v[r]
            if not x:
                continue
            if r in pivots:
                for i in range(m):
                    v[i] -= x * left[i, r]
                for i in range(n):
                    right[i, c] -= x * right[i, pivots[r]]
            else:
                pairs.append((c, r))
                pivots[r] = c
                for i in range(m):
                    left[i, r] = v[i] / x
                for i in range(n):
                    right[i, c] /= x
                break
    return Profile(pairs, right, left, tuple(source), tuple(target))


def induced(s, grades):
    """An adapted basis of im S, including the grade of each pivot."""
    p = profile(s, [0] * s.ncols(), grades)
    rows = [r for _, r in p.pairs]
    return select(p.left, cols=rows), [grades[r] for r in rows]


def marked(d, identities, incoming, source, target):
    """Orders of D on J. Positive orders only count marked zeros."""
    assert not any((d * incoming).entries())
    j, grades = induced(join(identities, incoming), source)
    return profile(d * j, grades, target), j


def rank_window(d, source, target, i, j, s=None):
    """Independent rectangle formula. s is an arbitrary spanning matrix at one."""
    rows = [r for r, h in enumerate(target) if h <= j]
    if s is None:
        cols = [c for c, h in enumerate(source) if h >= i]
        return select(d, rows, cols).rank()
    low = select(s, rows=[c for c, h in enumerate(source) if h < i])
    return stack(low, select(d, rows=rows) * s).rank() - low.rank()
