"""Control by multiplying theta factors on the SU torus at t=q^d."""

from collections import defaultdict
from hashlib import sha256
from itertools import combinations_with_replacement, permutations

from flint import fmpq as Q

from pencil import Projection


def multiply(src, cut, degree, wt, i, j, sign, alternating=None, target=None):
    """Vector binomial if target is None, hyper geometric series otherwise."""
    dst = defaultdict(int)
    for (order, total, flavour, powers), v in src.items():
        dst[order, total, flavour, powers] += v
        x = list(powers)
        while True:
            order += degree
            if order > cut:
                break
            x[i] += sign
            v *= wt
            if target is None:
                x[j] -= sign
                dst[order, total, flavour, tuple(x)] -= v
                break
            total += sign
            if total > target + cut - order:
                break
            x[j] += sign
            flavour += sign * alternating
            dst[order, total, flavour, tuple(x)] += v
    return {h: c for h, c in dst.items() if c}


def factors(cut, q, d):
    for order in range(cut + 1):
        for s in [1, -1] if order else [1]:
            for j in range(d):
                yield order, q ** (s * j), s


def direct(m, k, cut, q, d):
    start = (0, 0, 0, (0,) * m)
    roots = {start: Q(1)}
    for order, c, s in factors(cut, q, d):
        if order:
            for _ in range(m - 1):
                roots = multiply(roots, cut, order, c, 0, 0, s)
        for i, j in permutations(range(m), 2):
            roots = multiply(roots, cut, order, c, i, j, s)
    vacuum = roots[start]
    matters = {start: Q(1)}
    for order, c, s in factors(cut, q, d):
        for i, j in combinations_with_replacement(range(m), 2):
            for alt in range(1 + (i != j)):
                matters = multiply(matters, cut, order, c, i, j, s, alt, m * k)
    out = [defaultdict(int) for _ in range(cut + 1)]
    for (order, total, flavour, powers), v in matters.items():
        if total != m * k:
            continue
        needed = tuple(2 * k - x for x in powers)
        for r in range(cut - order + 1):
            out[order + r][flavour] += v * roots.get((r, 0, 0, needed), 0) / vacuum
    return [{j: c for j, c in row.items() if c} for row in out]


if __name__ == "__main__":
    print("m k order q t vacuum_normalized_coefficients_digest")
    for m, k, r, q, d in [
        (3, 1, 4, Q(1, 2), 2),
        (3, 2, 2, Q(1, 3), 3),
        (5, 1, 1, Q(1, 2), 2),
    ]:
        got = direct(m, k, r, q, d)
        want = Projection(q, q**d).sectors(m, k, r)[1]
        assert got == want, (got, want)
        h = sha256(str([sorted(v.items()) for v in got]).encode())
        print(m, k, r, q, q**d, h.hexdigest(), flush=True)
