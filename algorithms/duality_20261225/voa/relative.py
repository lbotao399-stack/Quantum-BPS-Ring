"""Span of the relative Hamiltonian slots for one signed output."""

from itertools import product
from collections import Counter
from flint import fmpz_mat


def mons(n):
    return tuple((i, n - i) for i in range(n + 1))


def L(f):
    # Evaluate from (f_x(w)-f_x(z))*x - (f_y(w)-f_y(z))*y.
    i, j = f
    pairs = Counter()
    for dx, dy, c in ((1, 0, i), (0, 1, -j)):
        if c:
            pairs[(0, 0), f] += c
            pairs[(i - dx, j - dy), (dx, dy)] -= c
    return pairs


def shifted(form, shift):
    a, b = shift
    return {((a + i, b + j), w): q for ((i, j), w), q in form.items()}


def check(d):
    src = [(z, w) for i in range(1, d, 2) for z, w in product(mons(i), mons(d - i))]
    evaluate = fmpz_mat(
        [[int((a + x, b + y) == t) for ((a, b), (x, y)) in src] for t in mons(d)]
    )
    rel = [shifted(L(w), z) for z, w in src]
    det = []
    for z, w in src:
        row = Counter({(z, w): 1})
        row[w, z] -= 1
        det.append(row)
    m = fmpz_mat([[c.get(label, 0) for label in src] for c in rel + det])
    assert (evaluate * m.transpose()).is_zero()
    k = len(src) - evaluate.rank()
    r = fmpz_mat([[c.get(label, 0) for label in src] for c in rel]).rank()
    assert k - r == d - 1 and m.rank() == k
    print(d, len(src), evaluate.rank(), k, r, k - r, m.rank())


if __name__ == "__main__":
    print("degree source evaluation kernel Hamiltonian deficit combined")
    for d in range(2, 15, 2):
        check(d)
