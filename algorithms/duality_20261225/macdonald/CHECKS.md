# Direct finite integrals for the Macdonald proof

[Prediction](../MACDONALD_TEST.md) · [Theorem](README.md) · [Program](direct.py) · [Exact output](checks.txt)

Run here with Python 3.13 and python-flint 0.9.0, without optimization.

~~~sh
set -eo pipefail
python3 -Bu direct.py | diff -u checks.txt -
~~~

At $q=1/b,\ t=q^k$, the product for a positive root and its negative, with monomial $z$, is a finite Laurent polynomial. After a common scaling its factors for $0\le j<k$ are
$$
 (b^j-z)(b^j-z^{-1})=b^{2j}+1-b^j(z+z^{-1}) .
$$
Multiply them for all positive roots. The constant terms before normalization agree between the two systems. Integrate a monomial symmetric function by enumerating the distinct permutations of the padded powers. A pair of exponents gives their difference on the corresponding torus coordinate. In the orthogonal case leave the exponent on the last entry free, since this eigenvalue is one.

Independently construct $P_\lambda$ by Gram–Schmidt in the full space at each even degree. Use monic monomial symmetric functions in increasing lexicographic order and power-sum squared norms $z_\mu\prod_{j\ {\rm in}\ \mu}(1-q^j)/(1-t^j)$ with repetitions. Convert back by triangular elimination and check the residual. Compare both finite integrals to (8) with Gaussian moments computed by the ordinary moment recursion. Also test all unpaired symplectic zeros and all unpaired coefficients of the exterior-square insertion.

| $q,t$ | Rank | Powers of $u$ | Paired moments at both signs | Unpaired symplectic zeros |
|---|---:|---:|---:|---:|
| $1/2,1/8$ | 3 | 1–7 | 88 | 250 |
| $1/3,1/81$ | 2 | 1–5 | 36 | 64 |
| $1/3,1/81$ | 3 | 1–5 | 36 | 64 |

The first case includes $\nu=(2,2)$ and $(3,3)$. In the virtual proof these require respectively the complementary-pair argument at $i=j=1$ and the empty/full argument at $i=1,j=2$. This check evaluates the final rank formula without virtual specialization. It counts zero moments of shapes longer than the alphabet as well.

At every degree reconstruct the insertion in power sums from the Cauchy expansion. Compare it before integration with direct exponentiation of the adjoint letter by cycles. Integrate the latter independently, comparing the two normalized coefficients and the corresponding moment sums. For each parameter choice the digest records the degree, shape, sign, finite moment and insertion coefficient as exact rationals in program order. The finite checks test normalizations and consequences of the argument. Equations (1)–(8) give the all-rank proof.
