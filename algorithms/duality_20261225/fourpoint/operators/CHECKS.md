# Replay of the integrated matrix

[Matrix](README.md) · [Instanton integrand](POLES.md) · [Fourier support](PAIRS.md) · [Giant operators](GIANT.md)

The [code archive at 3a05998](https://github.com/lbotao399-stack/quantum-lifts-results/tree/3a05998da706f31c57175d2550fe3cd9c8b48fde/algorithms/duality_20261225/fourpoint/operators) was extracted together with its sibling algorithms. The clean replay used Python 3.13.2, python-flint 0.9.0, and one thread. From this directory with the transcripts present run

~~~sh
set -eo pipefail
for name in residues oscillators weights giant
do
    python3 -Bu "$name.py" | diff -u "$name.txt" -
done
~~~

| Calculation | Wall time in seconds on the test host | SHA-256 of standard output |
|---|---:|---|
| [Instanton residues](residues.txt) | 26.00 | `fbee7a8e3e00fc6463c30796a419e96f11fe97cfa076b5733e099da0d76d3a0a` |
| [Gaussian checks](oscillators.txt) | 7.38 | `095495132f38b3564c64af75279d6de0911cfb238742d22125415d04b2658aff` |
| [Matrix examples](weights.txt) | 0.10 | `a9051c82a7aded660f26d855cab006edb449f0f875ceaf0cf7c51b28563506a8` |
| [Spectral overlap](giant.txt) | 14.04 | `fcee10f8990bc017cc655d8fe9ce04eadf0425d0afb3f50b30d72e48807deb32` |

### What the comparisons test

* [residues.py](residues.py) expands the physical second derivative at unequal rotations on 2,618 complete unitary diagram tuples, retaining both the possible simple pole and its product with the first derivative of the chiral insertion. The 22 expressions include all products of positive traces of degrees at least two and total degree through eight. At each total charge their sum agrees with the rectangle calculation. A separate test at generic rotations evaluates the unitary tangent weights or the signed [original grid factors](../rectangles.py) before telescoping, with one change of power sums per site. Subtract the translated discriminant answer, including the calculated constant. The finite differences of order one less than the input degree vanish in 2,416 tests on eleven points per line. These are finite checks of the degree proof. The signed test uses the previously derived [local weights](../STRIP.md).
* [oscillators.py](oscillators.py) evaluates whole alternating determinants on scaled Cartesian inputs and compares all output coordinates in aggregate, at three rational scales. Independently, for each size one through twelve and rank six, it checks self-adjointness in the Gaussian metric and the exact support on every pair. The final three tests integrate the original one-instanton factor $-\prod_i a_i^2/(1+a_i^2)$, with the north polynomial evaluated on the virtual bundle. In $x_i=2\sqrt y\,a_i$ the squared alphabet loses one formal letter of value $-4y$. Expand a Hermite determinant on bare alternants, remove vertical strips by the Schur rule, then integrate two determinants by one-dimensional monomial moments. All 798 coefficients through $y^{-6}$ agree including the vacuum subtraction. Ranks two through four and input degrees through $2r+2$ are included.
* [weights.py](weights.py) gives the coefficient on the output basis vector. For example `matrix("C",4,(2,),(1,1))` gives the empty long dictionary and the eight short coefficients in (6). Keys 1 and 2 are the multipliers of $\tau$. Input and output are descending row lengths. The leading coefficient $2145/4096$ depends on this direction of the matrix. The vanishing of all odd charges is independent of normalization.
* [giant.py](giant.py) compares the pair calculation, the two-variable coefficient, the binomial form of the published density, the centre weights, and the integer split. It uses 3,050 rational spectral arguments including multiplicities for all columns through twelve colours, at more points than the polynomial degree in each case. It checks the integer formula through $m=18$ at colours 3 through 25. The first two terms are compared directly with (12) of Brown–Dorigoni–Wen. The remaining rows check the polynomial degrees and leading coefficients in (15) by finite differences. The proof is valid for arbitrary integers in the stated ranges. In the cubic $SU(3)$ row the independent instanton coefficients in [Paul–Perlmutter–Raj, (3.26),(3.27)](https://arxiv.org/abs/2209.06639) divided by their free prefactor are $-27/16,135/128,-405/512,2835/4096$, respectively.

## Odd generators and the subtraction

A second clean archive at [10fdcad](https://github.com/lbotao399-stack/quantum-lifts-results/tree/10fdcadabf3eb569a6357b40b93273cb3af9b345/algorithms/duality_20261225/fourpoint/operators) gave both exact transcripts, exit status zero. Run with Python 3.13 and python-flint 0.9.0 as above.

~~~sh
set -eo pipefail
for name in contact pfaffian
do
    python3 -Bu "$name.py" | diff -u "$name.txt" -
done
~~~

| Calculation | Seconds | SHA-256 of standard output |
|---|---:|---|
| [Contact integrals](contact.txt) | 3.02 | `1b2e1543c8855cc15f1768bab49a0181c1755a3f9d8146b5d43f8dcc99c8fc67` |
| [Pfaffian prescription](pfaffian.txt) | 12.41 | `6efb354952e2657f97dc6ab2b0873e04dacdb022a2edfc1367fd664d032ebcc9` |

[The contact calculation](CONTACT.md) checks the spinor and Cartesian models against the root orbits, including the full polynomial in the rescaling parameter. [The contour calculation](PFAFFIAN.md) checks the trace pairing, the displaced local integrals and the assembly of the scalar subtraction. The finite checks do not certify the [extension theorem](NASH.md) or select a physical small-instanton measure.
