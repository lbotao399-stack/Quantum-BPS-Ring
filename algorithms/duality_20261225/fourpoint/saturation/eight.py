"""A fixed 85 by 85 minor in dimension eight, as a polynomial in the rank."""

from flint import fmpz_mat

from six import pencil
from counts import multiplicity

if not __debug__:
    raise RuntimeError("enable assertions")


def run():
    a, b, v = pencil(3)
    keep = [j for j in range(len(v)) if j not in (83, 85, 86, 88, 89)]
    n = len(keep)
    assert len(v) == 90 and n == 85
    assert multiplicity(8, 4) == multiplicity(8, 8) == (76, 9)
    # Power one through n, so a nonzero value excludes zero eigenvalues too.
    bound = n * (n + 1) // 2
    differences = []
    for r in range(4, 4 + bound + 1):
        m = a + r * b
        q = fmpz_mat([[x] for x in v])
        tab = []
        for _ in range(n):
            q = m * q
            z = q.entries()
            tab.append([z[j] for j in keep])
        value = fmpz_mat(tab).det()
        assert value != 0
        differences.append(value)
        for j in range(len(differences) - 1, 0, -1):
            differences[j - 1] = differences[j] - differences[j - 1]
        if r == 4 or r % 256 == 0 or r == 4 + bound:
            print(
                "rank",
                r,
                "sign",
                1 if value > 0 else -1,
                "bits",
                value.bit_length(),
                "residues",
                value % 1000000007,
                value % 1000000009,
                flush=True,
            )
    highest = max(i for i, x in enumerate(reversed(differences)) if x)
    print(
        "degree bound",
        bound,
        "degree",
        highest,
        "trailing difference signs",
        sum(x > 0 for x in differences),
        sum(x < 0 for x in differences),
        sum(x == 0 for x in differences),
        flush=True,
    )
    # Here entry -1-i is the i-th backward difference at the last rank.
    # Constancy of the bound-th difference makes the extrapolation exact.
    for advance in range(1001):
        if all(x >= 0 for x in differences) or all(x <= 0 for x in differences):
            print("no further zero from rank", 4 + bound + advance, flush=True)
            return
        for j in range(1, len(differences)):
            differences[j] += differences[j - 1]
        assert differences[-1]
    raise ArithmeticError("a certificate of common sign was not reached")


if __name__ == "__main__":
    run()
