"""An independent polynomial integration and signed split on actual trace colours.

Each input group has its original total spectator momentum. At its next
contraction substitute the momentum of that particular spoke. Keep terms
reaching the specified coefficient (the classical split creates one letter).
"""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations
from math import factorial

from flint import fmpq, fmpq_mpoly_ctx, fmpz_mat

if not __debug__:
    raise RuntimeError("enable assertions")


def kinematics(m, planar, *, translated=False):
    # x_0, ..., x_{g-1} are the aggregate spectator momenta.
    # Next are all the triangle momenta, with two coordinates per momentum.
    n = m - 1 if planar else 2 * m - 3
    g = m if planar else 2
    ctx = fmpq_mpoly_ctx.get(
        [f"x{j}" for j in range(2 * (g + n))] + ["a", "b", "s", "t"]
    )
    variables = list(ctx.gens())
    a, b, s, t = variables[-4:]
    wave = [variables[2 * j : 2 * j + 2] for j in range(g + n)]
    old = ctx.constant(1)
    used = 0
    sizes = []
    for j in range(1, m):
        h = 1 if planar or j == 1 else 2
        roots = wave[g + used : g + used + h]
        # The old endpoint A includes all its surviving letters.
        old_slots = wave[: min(j, g)] + wave[g : g + used]
        u = [
            sum(v[k] for v in old_slots) + sum(x * v[k] for x, v in zip((a, b), roots))
            for k in range(2)
        ]
        # The contraction is at the end of the oriented spoke.
        images = variables.copy()
        for idx, (root, frac, mass) in enumerate(zip(roots, (a, b), (s, t))):
            for k in range(2):
                images[2 * idx + k] += frac * root[k] - mass * u[k]
        final = translated and not planar and j == m - 1
        if final:
            # At the last stage these physical components cannot change.
            # The two substitutions act AFTER the current insertions.
            kill = {2: 0, 2 * g: 0}
            images = [v.subs(kill) for v in images]
            u = [v.subs(kill) for v in u]
        val = old.compose(*images)
        for r in roots:
            # Remove one common det(transverse, longitudinal) per vertex.
            val *= r[1] * u[0] - r[0] * u[1]
        if translated and planar:
            # The current entering the new quadratic includes its free spectator.
            extra = wave[j][1] + (1 - a) * roots[0][1] + s * u[1]
            val *= extra ** (j - 1)
        elif translated and j == 1:
            val *= (wave[0][1] + wave[1][1] + roots[0][1]) ** ((m - 2) * (m - 3))
        terms = defaultdict(fmpq)
        for powers, c in val.terms():
            p = tuple(map(int, powers))
            if translated:
                if (planar or final) and sum(p[2:-4:2]) > 1:
                    continue
                if final and (
                    p[2 * g + 1] != 1 or sum(e != 0 for e in (p[1], p[3])) > 1
                ):
                    continue
                if planar and sum(v != 0 for v in p[3 : 2 * g : 2]) > 1:
                    continue
                if max(p[2 * g + 1 : -4 : 2]) > (n if planar else max(1, m - 2)):
                    continue
            elif sum(p[2 * g : -4]) > used + h + 1:
                # Each ordinary ghost has one dot before the split, which
                # inserts at most one extra. Old survivors retain their dots.
                continue
            i, k, f, idx = p[-4:]
            assert h == 2 or k + idx == 0
            # Direct integration on [0,1]^h and the simplex with
            # unnormalized density (1-s-t).  No closed product formula.
            c *= fmpq(
                factorial(f) * factorial(idx),
                (i + 1) * (k + 1) * factorial(f + idx + h + 1),
            )
            terms[p[:-4] + (0,) * 4] += c
        used += h
        old = ctx.from_dict({k: v for k, v in terms.items() if v})
        sizes.append(len(old))
    out = {}
    for powers, c in old.terms():
        p = tuple(map(int, powers))
        if sum(p[2:-4:2]) > 1 if translated else sum(p[1:-4]) > n + 1:
            continue
        key = tuple(p[2 * j : 2 * j + 2] for j in range(g + n))
        assert sum(i for i, _ in key) == n
        extra = (n * (n - 1) // 2 if planar else (m - 2) * (m - 3)) if translated else 0
        assert sum(j for _, j in key) == n + extra
        out[key] = Fraction(int(c.p), int(c.q))
    return n, g, out, sizes


def trace(x):
    return int(sum(x[i, i] for i in range(x.ncols())))


def bracket(x, y):
    return x * y - y * x


def matrix(d, entries):
    out = fmpz_mat(d, d)
    for i, j, v in entries:
        out[i, j] += v
    return out


def data(family, m, planar):
    # All indices in the signed examples use e_i, e_{-i}, then e_0 if present.
    n = m - 1 if planar else 2 * m - 3
    unitary = family == "A"
    r = (n + 2 if unitary else max(n + 1, 3)) if planar else max(3, m)
    d = r if unitary else 2 * r + int(family == "B")
    sym = 1 if family == "C" else -1

    def e(i, j):
        return matrix(d, [(i, j, 1)])

    def cartan(v):
        assert len(v) == r
        if unitary:
            assert sum(v) == 0
        else:
            v = v + [-x for x in v]
        return matrix(d, [(i, i, k) for i, k in enumerate(v)])

    if planar:
        if unitary:
            x = sum((e(0, k) for k in range(1, n + 1)), fmpz_mat(d, d))
            y = cartan([0] + list(range(1, n + 1)) + [-n * (n + 1) // 2])
            test = cartan([0] + [1] * n + [-n])
            odd = [e(k, 0) for k in range(1, n + 1)]
        else:
            if family == "C":
                x = matrix(d, [(i, r + j, 1) for i in range(r) for j in range(r)])
            else:
                x = matrix(
                    d,
                    [(0, r + j, 1) for j in range(1, r)]
                    + [(j, r, -1) for j in range(1, r)],
                )
            y = cartan(list(range(1, r + 1)))
            test = cartan([0] + [-1] * (r - 1))
            odd = [e(r + k, 0) + sym * e(r, k) for k in range(1, n + 1)]
        assert all(bracket(test, w) == w for w in odd)
        assert bracket(y, test).is_zero()
        scalars = [x] + [y ** (2 * i - 1) for i in range(1, n + 1)]
    else:
        if unitary:
            x = e(0, 1)
            # Differences of diagonal entries determine the test.
            # The scalar subtraction below never enters a commutator.
            test = matrix(d, [(k, k, 1) for k in range(2, r)])
            pairs = [(e(k, 0), e(0, k)) for k in range(2, m)]
        else:
            x = e(0, r) if family == "C" else e(0, r + 1) - e(1, r)
            test = cartan([0, 0] + [1] * (r - 2))
            pairs = [
                (e(k, 0) - e(r, r + k), e(0, k) - e(r + k, r)) for k in range(2, m)
            ]
        y = x.transpose()
        h = bracket(x, y)
        if m == 2:
            test = h
        else:
            assert bracket(test, x).is_zero() and bracket(test, y).is_zero()
        assert all(bracket(test, u) == u and bracket(test, v) == -v for u, v in pairs)
        odd = [h] + [w for pair in pairs for w in pair]
        scalars = [x, y]
    if unitary and trace(test):
        eye = matrix(d, [(i, i, 1) for i in range(d)])
        scale = d
        test = d * test - trace(test) * eye
    else:
        scale = 1
    assert trace(test) == 0
    if not unitary:
        form = matrix(
            d,
            [(j, r + j, 1) for j in range(r)]
            + [(r + j, j, -sym) for j in range(r)]
            + ([(2 * r, 2 * r, 1)] if family == "B" else []),
        )
        for op in scalars + [test] + odd:
            assert (op.transpose() * form + form * op).is_zero()
    # Verify the marked long trace tensor directly on noncommuting inputs.
    for base in scalars[: 1 if planar else 2]:
        assert (base * base).is_zero()
        rank = base.rank()
        for w in scalars + [test] + odd:
            assert (base * w * base) * rank == trace(base * w) * base
    return scalars, [test] + odd, scale


def sign(p):
    return (-1) ** sum(u > v for i, u in enumerate(p) for v in p[i + 1 :])


def colours(m, planar, scalars, ghosts):
    # The order of ghosts in this trilinear expression is always leg order.
    # The classical variation of a scalar acts on the full symmetric tensor.
    n = len(ghosts) - 1

    def row(i, w, X):
        x = X[0]
        if planar:
            return trace(bracket(x, X[i + 1]) * w)
        if i == 0:
            return trace(bracket(x, X[1]) * w)
        return bracket(w, X[int(i % 2 == 0)])

    def pieces(values, X):
        if planar:
            return [row(i, w, X) for i, w in enumerate(values)]
        return [row(0, values[0], X)] + [
            trace(row(i, values[i], X) * row(i + 1, values[i + 1], X))
            for i in range(1, n, 2)
        ]

    def value(values, X, variation=None):
        if variation is None:
            return int_product(pieces(values, X))
        i, by = variation
        # Interpolate the coefficient of the first power in a noncommuting
        # matrix perturbation. Each separate factor is linear in each input.
        v = pieces(values, X)
        Y = X.copy()
        Y[i] = X[i] + bracket(by, X[i])
        w = pieces(values, Y)
        return sum(
            (j - k) * int_product(v[:i]) * int_product(v[i + 1 :])
            for i, (j, k) in enumerate(zip(w, v))
        )

    plain = sum(
        sign(p) * value([ghosts[i] for i in p], scalars)
        for p in permutations(range(1, n + 1))
    )
    assert plain
    by_type = defaultdict(int)
    # Signed exterior expansion in the output monomials, in the order
    # test ghost first, followed by the transverse ghosts.
    for p in permutations(range(n + 1)):
        s = sign(p)
        for where in range(n):
            if p[where] > p[where + 1]:
                continue
            # The classical split of the ghost at this position.
            u, v = ghosts[p[where]], ghosts[p[where + 1]]
            a = (
                [ghosts[i] for i in p[:where]]
                + [bracket(u, v)]
                + [ghosts[i] for i in p[where + 2 :]]
            )
            coeff = (-1) ** where * s * value(a, scalars)
            if not coeff:
                continue
            pos = p.index(0)
            dots = [(0, 1)] * n
            if pos in (where, where + 1):
                dots[where] = (1, 1)
            else:
                dots[where] = (0, 2)
                dots[pos - int(pos > where)] = (1, 0)
                coeff *= 2
            by_type[tuple(dots), -1, -1] += coeff
        a = [ghosts[i] for i in p[1:]]
        dots = [(0, 1)] * n
        if p[0]:
            dots[p.index(0) - 1] = (1, 0)
        for i in range(len(scalars)):
            by_type[tuple(dots), i, int(p[0] != 0)] += s * value(
                a, scalars, (i, ghosts[p[0]])
            )
    return plain, by_type


def int_product(v):
    h = 1
    for k in v:
        h *= k
    return h


def account(m, planar, family, moment):
    n, g, coeff, sizes = moment
    scalars, ghosts, scale = data(family, m, planar)
    plain, split = colours(m, planar, scalars, ghosts)
    a = ((n, 0),) + ((0, 0),) * (g - 1) + ((0, 1),) * n
    assert coeff[a] == (
        Fraction(1, factorial(n + 1))
        if planar
        else Fraction(m, 2 * factorial(2 * m - 2))
    )
    # Spectator momenta on the first trace sum to one. Others vanish.
    parts = defaultdict(Fraction)
    for (dots, i, k), value in split.items():
        if not value:
            continue
        deg = 2 * n - sum(sum(b) for b in dots)
        idx = [0] * (2 * g)
        idx[0] = deg - int(i >= 0)
        if i >= 0:
            idx[2 * i + k] += 1
            value *= idx[2 * i + k]
        lab = tuple(zip(idx[::2], idx[1::2])) + dots
        v = coeff.get(lab, Fraction())
        group = "ghost" if i < 0 else ("test" if k == 0 else "survivor")
        parts[group] += v * value / (scale * plain)
    split = sum(parts.values())
    assert isinstance(split, Fraction)
    if planar:
        assert split == -Fraction(1, 2 * factorial(n - 1)), (family, m, split, parts)
    elif m > 2:
        assert split == Fraction(m - 2, 4 * factorial(2 * m - 3)), (
            family,
            m,
            split,
            parts,
        )
    else:
        assert split == 2, (family, m, split, parts)
    print(
        "plane" if planar else "three",
        m,
        family,
        plain,
        coeff[a],
        *(parts[s] for s in ("ghost", "test", "survivor")),
        split,
    )


if __name__ == "__main__":
    for planar in (False, True):
        for m in range(2, (6 if planar else 5)):
            moment = kinematics(m, planar)
            print("terms", m, moment[3], len(moment[2]))
            for family in ("A", "B", "C", "D"):
                account(m, planar, family, moment)
