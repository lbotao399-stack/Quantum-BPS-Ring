"""All ranks in dimension six, plus off-threshold checks in dimensions eight and ten."""

from flint import fmpq, fmpq_poly, fmpz_mat

from traces import rows, orbit, multiplicity

if not __debug__:
    raise RuntimeError("enable assertions")


def operators(r, p):
    a, v = rows(r, False, p)
    b, w = rows(r, True, p)
    return a + [{i + len(a): x for i, x in row.items()} for row in b], v + w


def dense(mat):
    return fmpz_mat([[row.get(i, 0) for i in range(len(mat))] for row in mat])


def pencil(p):
    a, v = operators(p + 1, p)
    b, w = operators(p + 2, p)
    assert v == w
    delta = dense(b) - dense(a)
    const = dense(a) - (p + 1) * delta
    return const, delta, v


def polynomial():
    a, b, v = pencil(2)
    n = len(v)
    assert n == 23 and v[-2:] == [-24, 12]
    assert [int(a[21, j]) for j in range(n)] == [0] * 21 + [48, 0]
    assert [int(b[21, j]) for j in range(n)] == [0] * 21 + [48, 0]
    assert [int(a[22, j]) for j in range(n)] == [0] * 21 + [8, 32]
    assert [int(b[22, j]) for j in range(n)] == [0] * 21 + [0, 32]

    def at(r):
        matrix = a + r * b
        q = fmpz_mat([[x] for x in v])
        tab = []
        for _ in range(n):
            tab.append(q.entries())
            q = matrix * q
        return fmpz_mat(tab).det(), matrix.det()

    values = []
    f, h = fmpq_poly(), fmpq_poly()
    basis = fmpq_poly([1])
    bound = n * (n - 1) // 2
    for r in range(bound + 1):
        values.append(at(r))
        for j in range(r, 0, -1):
            values[j - 1] = tuple(
                x - y for x, y in zip(values[j], values[j - 1], strict=True)
            )
        f += values[0][0] * basis
        h += values[0][1] * basis
        basis *= fmpq_poly([-r, 1]) / fmpq(r + 1)
    assert h.degree() <= n and f.degree() <= bound
    for r in (-11, 311):
        assert (f(r), h(r)) == at(r)
    for name, poly in (("orbit", f), ("operator", h)):
        assert poly.denom() == 1
        print(name, "degree", poly.degree(), "factors")
        for c, k in poly.factor()[1]:
            print("factor", c if c.degree() <= 2 else c.degree(), "power", k)
            if c.degree() == 1:
                root = -c[0] / c[1]
                assert root.q != 1 or root <= 2
    print("odd upper projection 567 squared, shares")
    for r in range(2, 13):
        C = 2 * (r + 1)
        d = r * (2 * r + 1)
        norm = fmpq(
            59535, 16 * r * (r - 1) * (r + 1) * (2 * r - 1) * (2 * r + 1) * (2 * r + 3)
        )
        weight = fmpq(567**2, 108 * C**2 * d * (d - 3)) / norm
        assert weight == fmpq(2 * r - 1, 5 * (r + 1))
        print(r, weight, 1 - weight)


def regular():
    for p in (3, 4):
        a, b, v = pencil(p)
        for r in range(p + 1, 2 * p + 3):
            e, o = multiplicity(2 * p + 2, r)
            assert (e, o) == multiplicity(2 * p + 2, 2 * p + 2)
            mat = (a + r * b).tolist()
            s = [{i: int(x) for i, x in enumerate(row) if x} for row in mat]
            ranks = [orbit(s, v, q, e + o) for q in (1000000007, 1000000009)]
            assert ranks == [e + o, e + o]
            print(
                "degree",
                2 * p + 2,
                "rank",
                r,
                "complete",
                e,
                o,
                "first-power dimensions",
                *ranks,
            )


if __name__ == "__main__":
    polynomial()
    regular()
