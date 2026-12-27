"""Run the exact proof of the four-box identities."""

from alternating import top
from algebra import double_pole
from residues import topF, linearpart, pairs, checkfinal, regularity

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    top()
    kp, km = double_pole()
    f = topF()
    pp, pm, v = linearpart(f, kp, km)
    regularity(kp, km, pp, pm, f)
    va, vp = pairs(kp, km)
    checkfinal(va, vp, pp, pm, v)
