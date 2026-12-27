# Reproducing the short-product tests

[Contour law](README.md) · [Marked kernels](RELATIONS.md) · [Primitive](PRIMITIVE.md) · [Rank reduction](CASCADE.md) · [Physical products](MIXED.md) · [Coupling test](FOURIER.md)

Use a checkout with the sibling calculations, Python 3.11 or later with assertions enabled, NumPy, python-flint, C++20, patch, zlib and Accelerate on macOS or OpenBLAS on Linux. From this directory run

~~~sh
set -eo pipefail
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -B labels.py | diff -u labels.txt -
python3 -B associativity.py | diff -u associativity.txt -
python3 -B mixed_check.py | diff -u mixed.txt -
python3 -Bu cascade.py | diff -u cascade.txt -
python3 -Bu generate.py | diff -u kernels.txt -
~~~

The two last programs build in fresh temporary directories. The finite-field calculation has the larger disk requirement. Use a volume with several GiB free. In a clean export the checks of the four quadratic maps used the same two [digests](hashmaps.py) in a rational tableau construction and the independent C++ calculation.

| Program | Verification |
|---|---|
| [labels.py](labels.py) | Enumerates alternative labels and computes the required multiplicities from the [three](../RANK3.md) and [four](../level34/CHECKS.md) tables. In [the list](labels.txt) each pair after the colon gives diagonal kernel and marked excess over the diagonal. |
| [generate.py](generate.py) | Computes the [kernel bounds](kernels.txt) in two fields. Each rank row states gauge rank, type and length, universal dimension, diagonal kernel, proposed relation count and generated count. On a change of operation, the number following the equals sign is the rank before adding that operation. The remaining rank-one condition uses [deletion.cpp](../level34/deletion.cpp). |
| [cascade.py](cascade.py) | Rebuilds two, three, four and seven planes over the rationals. Checks [the product and two scalar-contour projections](polarization.py), the old recipes, single- and double-plane restrictions including the constant term, and both quadratic digests. [Output](cascade.txt). |
| [mixed_check.py](mixed_check.py) | Independently checks all odd input types at the first correction, the special vacuum polarization, the two horizontal paths and the alternating map on all $3\cdot6^2=108$ ordered inputs. The latter has rank 24 and the selected coefficient is $-2/3$. [Output](mixed.txt). |
| [associativity.py](associativity.py) | Forms the 15-dimensional kernel in the product of the cubic and quadratic, and adjoins a second commuting quadratic in the **free** scalar algebra. The resulting $210$ by $90$ matrix has [rank 84](associativity.txt). The six missing components have highest weight $(3,3,1)$ as in the [earlier test](../MIXED_LINE_TEST.md). This gives no upper bound on additional relations at finite colour. |

Lower bounds obtained by nonzero minors use the independent parent dimensions and the triangular generation in [the proof](RELATIONS.md#constructing-the-relations). The [packet variations](pair.cpp) and [quadratic lowerings](lower.cpp) into $FFCA$ test possible improvements. The modular rank 83 alone would not exclude another rational column. No numerical calculation checks the physical Ward, weak-limit, spectral or partial-vacuum hypotheses.
