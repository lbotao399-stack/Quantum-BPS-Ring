"""Check the exact finite rectangles before the long-string limit (18)."""

from hashlib import sha256
from math import prod
from pathlib import Path
import sys

from flint import fmpq as Q

from determinant import Determinant, heights
from operator_moments import shapes

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "parent"))
from pencil import Projection  # noqa: E402


def run():
    q, t = Q(1, 3), Q(1, 5)
    d = Determinant(q, t)
    p = Projection(q, t)
    for dim in (7, 9):
        for width in (2, 4):
            a = t**dim
            z = t ** (dim - 1)
            string = tuple(a * q**j for j in range(width))
            rect = p.stable((width,) * dim)
            digest = sha256()
            count = 0
            for n in range(2, 9, 2):
                for shape in shapes(n):
                    if len(shape) > dim:
                        continue
                    old = tuple(
                        t**h / q ** (i + 1)
                        for i, h in enumerate(heights(shape, n))
                        if h % 2
                    )
                    both = p.stable(
                        tuple(lam + width for lam in shape + (0,) * (dim - len(shape)))
                    )
                    paired = d.split(shape)[0]

                    def factor(x):
                        return prod(
                            ((1 - x * y) / (1 - q * x * y / t) for y in paired),
                            start=Q(1),
                        )

                    pred = (
                        p.stable(shape)
                        * factor(z)
                        / factor(q**width * z)
                        * d.phi(old + string, 0)
                        / d.phi(old, 0)
                        / d.phi(string, 0)
                    )
                    assert both / rect == pred, (dim, width, shape)
                    digest.update(f"{shape} {pred}\n".encode())
                    count += 1
            print(dim, width, count, digest.hexdigest())


if __name__ == "__main__":
    run()
