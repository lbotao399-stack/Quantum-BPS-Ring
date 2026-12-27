"""Minimal annihilators from exact free norms of the generated scalar polynomials."""

from flint import fmpz_mat, fmpq_mat, fmpz_poly
from fock import averaged, parity, apply, inner, control
from fractions import Fraction as Q


def spectrum(initial, orientation):
    prev = initial
    m0 = inner(prev, prev)
    moments = [m0]
    for d in range(1, 120):
        nxt = apply(prev)
        assert all(v % 2 == 0 for v in nxt.values())
        nxt = {k: v // 2 for k, v in nxt.items()}
        moments.extend([inner(prev, nxt), inner(nxt, nxt)])
        print("step", orientation, d, "length", len(nxt), "moment", Q(moments[-2], m0))
        H = fmpz_mat([[moments[i + j] for i in range(d + 1)] for j in range(d + 1)])
        if H.det() == 0:
            B = fmpq_mat([[moments[i + j] for i in range(d)] for j in range(d)])
            sol = B.solve(fmpq_mat([[-moments[i + d]] for i in range(d)]))
            coeff = [int(sol[i, 0]) for i in range(d)] + [1]
            assert all(co == sol[i, 0] for i, co in enumerate(coeff[:-1]))
            assert (
                sum(
                    a * b * moments[i + j]
                    for i, a in enumerate(coeff)
                    for j, b in enumerate(coeff)
                )
                == 0
            )
            f = fmpz_poly(coeff)
            assert f.gcd(f.derivative()).degree() == 0
            print("minimal", orientation, f)
            print("factors", f.factor())
            numerator = fmpz_poly(
                [
                    sum(coeff[j] * moments[j - 1 - i] for j in range(i + 1, d + 1))
                    for i in range(d)
                ]
            )
            assert numerator.gcd(f).degree() == 0
            print(
                "resolvent",
                orientation,
                [str(Q(int(x), m0)) for x in numerator.coeffs()],
            )
            if not coeff[0]:
                print("kernel", Q(int(numerator[0]), m0 * coeff[1]))
            return f
        prev = nxt
    raise RuntimeError("extend the tested degree range")


if __name__ == "__main__":
    control()
    state = averaged()
    odd = spectrum(parity(state, -1), -1)
    even = spectrum(parity(state, 1), 1)
    print("common", odd.gcd(even))
