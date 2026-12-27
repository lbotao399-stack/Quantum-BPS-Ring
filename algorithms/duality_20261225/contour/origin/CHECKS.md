# Checking the scalar annihilator in characteristic zero

[Statement](README.md) · [Outputs](bounds.txt) · [Input comparison](../CHECKS.md) · [Two coordinates](../../mixed/line/README.md)

The isolated replay used the [code at 1259fb9](https://github.com/lbotao399-stack/quantum-lifts-results/tree/1259fb9e094b3fa11028a9aeb17867b6163b622f/algorithms/duality_20261225/contour/origin). Use Python 3.11 or later with assertions, NumPy, python-flint, a C++20 compiler, patch, zlib and Accelerate on macOS or OpenBLAS on Linux. Keep the sibling calculations in the same checkout and several GiB free for temporary files. From this directory run

~~~sh
set -eo pipefail
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -Bu verify.py | diff -u bounds.txt -
~~~

The complete stdout has SHA-256 `723c82201ef03e1efa83e61b0bb035349e00092e2e7149c44bab01f15764b136`. The archive replay took 709.02 seconds elapsed on the test machine. It checked 4,465 restriction matrices against 263,974,559 entries at **each** prime. The input hashes refer to the signed permutation path data and to the tensors of the powers and the same-plane triple. The two quadratic hashes agree with the independent [rational calculation](../cascade.txt).

## Independent bounds

Each space is a multiplicity at fixed letter count and Taylor diagram. Here are the steps in [verify.py](verify.py), [extra.inc](extra.inc) and [bounds.cpp](bounds.cpp).

1. Generate the output list by the two strip operations. Take the independent universal dimensions from [the stable character](../../../so11_window_20261220/spectrum.py), with all even trace lengths, all translated hooks and their graded symmetric powers. Compute the scalar products with the permutation characters by rational arithmetic. The eight-plane columns reach these dimensions using scalar multiplication and translations alone. Invert their chosen square minors to put products and contour images into the same recipe coordinates.
2. On the **same** columns compute the full diagonal on three and four planes by [signed permutation paths](../../../so9_sp4_marked_20261221/CURRENT.md#seven-and-four-planes). Through the two earlier cutoffs check the independent diagonal dimensions. For each input with a strict difference between the diagonal kernel and relations, reconstruct the relations of [the earlier comparison](../RELATIONS.md). At $FFCA_{14}$ take the inverse image of the $FDCA_{12}$ relations inside the diagonal kernel. Its codimension one there is fixed by the proved containment, the independent relation dimension and a nonzero minor. At $FECB_{14}$ check that adjoining the two rational axes to the 131 relations gives rank 133. In any intermediate space beyond the cutoffs use **only generated relations**. The independent diagonal bound is then complementary.
3. In a new target take the images of these relations by permitted operations. Count independent columns by elimination, reversing the order of the input blocks at the second prime. On $FEEB$ use distinct last operations. Retain the chosen independent diagonal rows. For the second test restrict and project modulo **all** the lower relations for the selected output. The measurements so obtained are linear forms annihilating the entire actual relation space on the target. The lower quotient projections lift because the exact lower relation dimensions are already known. Measure the increase of row rank by applying these additional rows to a basis of the nullspace of the retained diagonal rows.
4. The output fields before any lower diagram are the type, minimum level, universal dimension, retained diagonal rank and generated relation rank. Each lower diagram reports the additional rank it sees separately. A number after a slash tests the quadratic product of the second coordinate. The `joint` column gives the increase from **stacking** the selected lower rows. The `product` column is the rank modulo generated columns at that prime.

Write $n$ for the free dimension, $a$ for the number of independent generated columns, $b$ for the retained diagonal rank and $c$ for the stacked increase. All nonzero minors lift to characteristic zero. Indeed the path operations use invertible small integer denominators, and all successive coordinate changes, inverses and nullspaces used as inputs have the previously certified ranks or use just the selected independent rows. If $K$ denotes the kernel of the actual marked map on the given input space, then
$$
 a\le\dim K\le n-b-c .
$$
Both primes give $a+b+c=n$ in every target. Thus the generated columns span $K$, and the **joint** tests are injective modulo $K$. There is no need to assume an upper bound on the rational diagonal rank alone in the twenty new spaces. The row counts $b,c$ describe one decomposition of a set of independent measurements. Similarly the intermediate rank 237 at $FEEB$ is a modular observation. The proof uses the final lower bound 238.

For a zero product the full separated and diagonal values vanish by the exact identities in [the proof](README.md#why-the-first-copy-vanishes-in-every-test), or by the complementary diagonal rank on the last two rows. For a nonzero product the indicated nonzero entry in the lower quotient gives a rational lower bound. No inference about a rational zero uses agreement of modular zeros. No numerical test verifies a physical Ward identity or matching prescription.

## Exchange without listing two whole strips

[The deletion routine](strips.cpp) uses the same two terms as [the rational strip calculation](../CASCADE.md#removing-symmetric-singletons). The entire new trace may go to the free plane, or the new step stays on the interacting block and crosses the removed strip. For the latter coefficient suppose the old shapes are $z\subset s\subset t$ and the desired exchange goes through $w$. Write $h=|t|-|s|$. [The recurrence](cross.hpp) chooses the first new box of content $d$ on $s$ with weight
$$
 \frac1h\prod_{\substack{b\ne d\\\text{other contents of }t/s}}
       \left(1+\frac1{b-d}\right).
$$
Move this single box past the old strip by ordinary adjacent exchanges. Resolve its possible first positions on $z$, retaining the horizontal residual strip. Recurse on the remaining $h-1$ boxes and project to $w$. This is an insertion of the identity on intermediate diagrams. The exchanged old strip is still symmetric and the final symmetric projection has all entries one, so no further factor is needed. The recursion terminates when either strip is empty.

For combined size at most five the driver also uses the literal two-strip exchange. In a separate five-channel pilot at 251 the two implementations gave byte-identical files for all 2,693 maps with 75,464,154 redundant entries. On this pilot the respective processor times for literal and recursive exchange including the restriction checks were 161.113 and 3.13468 seconds. This timing concerns the restriction step alone. The full calculation also constructs the universal and finite plane tensors and proves the complementary ranks.
