# Independent checks and replay

[Charge](README.md) · [Forests](BINARY.md) · [Rank algorithm](RANKS.md) · [Exact weak cusp](../interior/POWERS.md) · [Transcript](checks.txt)

## From a clean tree

Use [8503f30](https://github.com/lbotao399-stack/quantum-lifts-results/tree/8503f30da14c5e401f6cf569d2bc052593a55204/algorithms/duality_20261225) with its other folders under $\texttt{algorithms}$. Run in this directory with Python 3.13, python-flint 0.9.0, a C++20 compiler, and Accelerate on macOS or OpenBLAS on Linux. The final test builds and runs in temporary directories. All eight programs exited zero in the archive replay on macOS.

~~~sh
set -e
for file in verify.py moments.py binary.py binary_check.py derivatives.py rank_check.py ../interior/powers.py bands.py
do
    python3 -B "$file"
done > /tmp/connection-replay.txt
shasum -a 256 /tmp/connection-replay.txt
~~~

The concatenated standard output has SHA-256 $\mathtt{b1cdf2fd5a0f08a276da466cf62ed5fcddacaff3e09e701543381adf4b3667e7}$. Timing and peak memory go to standard error. The proofs for arbitrarily many letters, the chiral variation and the physical assumptions require separate review.

## Tests

* [verify.py](verify.py) expands the noncommuting frame and charge equations through power twelve, with 2,048 frame terms and 7,168 charge terms. A resonant inadmissible contact obstructs removal. It tests the Maxwell projectors on 1,248 momenta, the spin bounds, 8,228 removed homotopy components, and 132 colour choices for the one-dot test on the three-dimensional special linear and five-dimensional orthogonal defining spaces.
* [moments.py](moments.py) computes 588 Jacobians directly from the incident edges through order six, and compares 2,880 angular moments. In the normalization there the common means on one through four triangles are $1/2,1/6,1/24,1/120$. Separate angular integrations already fail for two triangles.
* [binary.py](binary.py) gives the exact moments by factorials. [binary_check.py](binary_check.py) compares the signed determinant with a direct circuit solution on 870 forests through order seven. A separate polynomial calculation in the earlier graph coordinates checks 1,080 moments on the triangle, the two second-order trees, the disjoint pair and the fork. [derivatives.py](derivatives.py) determines the least required derivative degree on every single tree through order ten. It also tests a strict lower-bound example at order 21. These are graph amplitudes before any cancellation of colour, signs or exact terms in cohomology.
* [rank_check.py](rank_check.py) compares the [flag sweep](ranks.py) with 14,175 direct rank rectangles, 4,023 ordinary series ranks and 3,373 product ranks after state saturation. For the latter use the [explicit complex](../../relative_division_20261223/REVIEW.md#a-separate-calculation-on-explicit-complexes) where the product has matrix $A$ in the cokernel of $N$. For $h$ powers, lift to $h+M$ powers with $M$ the grade spread bounding every order of $N$. Compute the rank of $[N,\hbar^M A]$ minus the rank of $N$ there. Indeed an input contributes zero just when its value under $A$ belongs to $\operatorname{sat}N$ modulo $\hbar^h$, by the bound on the elementary divisors. This uses no basis of the saturation. Of 755 examples, 381 change their positive orders if saturation is omitted. The test also checks every pivot in 238 Pfaffian arrays.
* [bands.py](bands.py) rebuilds five [actual signed bands](RANKS.md#actual-finite-colour-bands) at both 251 and 239, with the input fingerprints of [the earlier solves](../../so9_sp4_marked_20261221/ideal/receipt.txt). [bands.cpp](bands.cpp) changes no vertex coefficient. The patched factorization in the temporary directory disables early sampling and scans all eligible rows for the least original index. The diagonal counts match the older individual ranks and the off-diagonal counts match the projected first and second tests. CPU seconds for the five factorizations at 251 in replay order were 2.39307, 1.14794, 0.010113, 1.48517, 5.73563. At 239 they were 1.87859, 1.14523, 0.010135, 1.4995, 5.83134. These exclude generation of the matrices. The largest reported process peak over the ten band runs was 624,181,248 bytes.
* [powers.py](../interior/powers.py) uses exact polynomial determinants expanded by permutations to check the two leading exponents of every pivot from successive analytic reductions. The 700 matrices include 180 changes of frame preserving the flags at zero. They give 37,543 minors and 1,800 pivots, 412 with negative coupling powers and 500 above first order in the exponential variable. The Fourier test differentiates 819 exact mode primitives including 54 resonances. These examples test the algebra and differential equations. They give no measured instanton lift.
