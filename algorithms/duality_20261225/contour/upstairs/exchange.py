"""Exchange the two separated planes in the rational Pieri convention."""

from itertools import product
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("enable assertions")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cascade import Q, Mat, diagram, name, horizontal, interchange  # noqa: E402


def check():
    high = diagram("HECB")
    shapes = sorted(
        {
            tuple(v for v in t if v)
            for t in product(*(range(h + 1) for h in high))
            if tuple(sorted(t, reverse=True)) == t
        }
    )

    def mids(low, size):
        return [
            s
            for s in shapes
            if sum(s) == size and horizontal(low, s) and horizontal(s, high)
        ]

    killed = {"FECB"}
    for out, live, minor in [
        ("EDCB", ["GDCB"], [[Q(5, 3)]]),
        ("FCCB", ["HCCB"], [[Q(5, 2)]]),
        ("FDCA", ["GECA", "HDCA"], [[Q(5, 12), Q(25, 12)], [Q(8, 9), Q(-8, 9)]]),
        ("GDC", ["HEC"], [[Q(77, 45)]]),
    ]:
        low = diagram(out)
        m = mids(low, 16)
        assert set(map(name, m)) - killed == set(live)
        A = Mat(
            [
                [
                    interchange(low, diagram(t), high, w) - int(diagram(t) == w)
                    for t in live
                ]
                for w in m[: len(live)]
            ]
        )
        assert A == Mat(minor) and A.det()
        print(
            out,
            "from",
            *live,
            "rows",
            *map(name, m[: len(live)]),
            "determinant",
            A.det(),
        )
        killed.update(live)
    low = diagram("FCC")
    assert set(map(name, mids(low, 16))) <= killed
    k = interchange(low, diagram("HCC"), high, diagram("FECB"))
    assert k == Q(275, 72)
    print("FCC from HCC row FECB", k)
    # At the last step the free pair is attached to the first pair.
    low = diagram("FECB")
    assert horizontal(low, diagram("HECB")) and horizontal(
        diagram("HECB"), diagram("HEEB")
    )
    assert horizontal(low, diagram("HEEB"))
    # Contraction with the all-ones projection onto the union strip.
    from cascade import strip

    coefficient = sum(
        a * b
        for a in strip(low, high).values()
        for b in strip(high, diagram("HEEB")).values()
    )
    assert coefficient == 1
    print("free quadratic addition", coefficient)


if __name__ == "__main__":
    check()
