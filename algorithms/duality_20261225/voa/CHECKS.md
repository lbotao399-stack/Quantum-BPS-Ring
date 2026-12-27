# Verification of the Schur comparison

[Algebra](README.md) · [Five points](PENTAD.md) · [Lowering current](RADIAL.md) · [Harmonic space](HODGE.md) · [Results](checks.txt)

Use Python 3.13 with python-flint 0.9 and a C++17 compiler. The first script compiles its enumerator in a temporary directory. From this directory run

~~~sh
set -e
out=$(mktemp)
trap 'rm -f "$out"' EXIT
{
  python3 -B pentad.py
  python3 -B matrices.py
  python3 -B hodge.py
} > "$out"
cmp checks.txt "$out"
~~~

The commands passed with Python 3.13.2. No random sampling, truncated colour polynomial or division by a possibly vanishing numerical rank factor is used.

* [pentad.py](pentad.py) enumerates all loopless labelled multigraphs with degree four at each of two through five vertices, by assigning the edge powers in order constrained by remaining degrees. It removes the full orbit under permutations of the vertices each time. [ribbons.cpp](ribbons.cpp) computes a polynomial for each orbit and each of the two matrix projectors. The columns of each graph line are the powers, orbit size, rank-three Wick coefficients on both sides and all coefficients of their difference at arbitrary rank in **increasing powers of twice the rank**. The pentad is formed independently by permutation signs. Its square matches every coefficient, including all 85 graph zeros at five points.
* [matrices.py](matrices.py) builds actual adjoint bases at ranks three and four. The symplectic diagonal blocks are a matrix and its negative transpose. The other two blocks are symmetric. The orthogonal matrices are elementary skew matrices. Each basis is orthogonal for the Frobenius pairing, with squared lengths one or two. Transpose divided by this squared length gives the trace dual. For each symmetric pair use the sum of the three trace orders with the second pair dualized, including a factor two for an off-diagonal pair. Clear the averaging factor three and the two possible factors two in the duals by multiplying by twelve. Traces of powers $v=3,4,5$ count the cycles with doubled edges. Restoring the averaging and the Wick multiplicity gives a factor $(12/12)^v$. The test includes both early zeros and the first nonzero disagreement.
* [hodge.py](hodge.py) constructs the relative splits and join from the three factors of the current. The colour basis for the calculation consists of the real elementary skew matrices. The omitted common factor for the trace-orthonormal Hermitian generators is $\mathrm i/\sqrt2$. Its conjugation restores the minus sign in the adjoint formula. For every pair of jets through order four compare direct double Wick removal against the transpose of the rotated single split, with the full divided-jet norms. The program checks either order of the input and equality of the nonzero supports. The three cases are $SO(6)$ with an adjoint hyper, four full vector hypers and three full vector hypers. The first two are conformal. The third is an anomaly control.
* In each case twelve explicit invariants use $\kappa(b,\partial^j p)$ for $0\le j\le2$, the invariant matter pairing of $X,\partial^jY$ for $1\le j\le3$ and the matter moment map paired with either fermion at orders zero through two. The code uses divided derivatives. It checks the separate squares and the anticommutator of the two splits. In the conformal cases it checks the mixed split and join anticommutator as well. All intermediate operations act on every monomial in each probe, with no projection after a step. In the anomalous case 300 terms remain in the mixed anticommutator. Its reported square sum is an ordinary coefficient check in this basis.

The analytic [radial check](RADIAL.md) derives the lowering current from the odd operator products, then compares its double pole on **all** scalar polynomials with the independent matrix Laplacians. The two [global arguments](GLOBAL.md) and [denominator test](INTEGRABLE.md) use different means of excluding a missing subspace. The finite calculations check signs, normalizations and nontrivial examples. The all-rank assertions require the proofs.

## SHA-256

~~~text
338e11e209f7e68e0787639ffc3e56ea697345985164ee3e8da7d05ab37b16f1  hodge.py
81bbcc912d93cd3750cd262b19c2b4148c42779232eefaee4ed01234937494c4  matrices.py
d7e1a601929a48c992515f789f7e57613f267dc8e9296c22a235480a9c28d6e5  pentad.py
0562ea04ed748a32082d8921964bb3d19649cae1861c6f7fff979b8733522ba6  ribbons.cpp
90354967dc8a5808d63d727313ec6f17ea27956bf0ada25acf6b14abe8cfc862  checks.txt
~~~
