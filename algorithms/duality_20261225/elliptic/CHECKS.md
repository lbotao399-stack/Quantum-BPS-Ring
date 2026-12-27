# Polynomial and Laurent checks

[Quadratic certificate](quadratic/CERTIFICATE.md) · [Determinant and moving-column checks](DETERMINANT_CHECKS.md) · [Result](README.md) · [Equations](WARD.md) · [Polynomial output](checks.txt) · [Finite output](finite.txt)

Use Python 3.13 with python-flint 0.9.0 and assertions enabled. Run in this directory.

~~~sh
set -eo pipefail
( python3 -Bu cycles.py && python3 -Bu cycles.py 8 ) | diff -u checks.txt -
python3 -Bu finite.py | diff -u finite.txt -
~~~

The first command has a degree-five smoke test followed by the proof through degree eight. The larger run took 483.39 seconds and 1,472,217,088 bytes of maximum resident memory on the test machine. The digests use the polynomial printing order of this version of FLINT.

## Polynomial proof through degree eight

[operator_moments.py](operator_moments.py) uses the residue equations at $q,t,T$ independent. For a shape $\lambda$ of size $d$ store the moment multiplied by
$$
 \prod_{k=1}^{\lfloor d/2\rfloor}(1-t^{2k})
 \prod_{\substack{1\le i\le d\\i\ {\rm odd}}}
 \prod_{j=1}^{\left\lfloor(\lambda_1+\cdots+\lambda_{i+\delta})/(i+\delta)\right\rfloor}
 (t^i-q^jT^2),
 \qquad
 \delta=\begin{cases}0,& B_N,\\1,& C_N.\end{cases}
$$
Pad by zero parts. This choice accelerates the calculation. It needs no a priori denominator theorem. At each row the code verifies the following.

* Every nonzero entry away from the diagonal refers to an earlier row in order of size then lexicographic order. The earlier denominator divides the current one by factor inclusion.
* The diagonal is nonzero, and the negative sum of earlier terms after clearing the denominator divides by the diagonal with zero polynomial remainder. Grouping equal missing factor sets before multiplication saves repeated products.
* The initial moment is one. Odd symplectic moments vanish under negation of the torus. For the odd orthogonal group the defining exponent on any one position in a product of exterior-square characters is at most the total cycle size. Thus parts above eight are unnecessary. Closure of the rows used is also checked.

Through size sixteen this takes 795 orthogonal and 526 symplectic rows, including the empty ones. [cycles.py](cycles.py) multiplies monomial functions by a power sum either by using a new position or by merging with one exponent, retaining multiplicities and checking division by two. For each cycle size $d$ use the common denominator above at $(d,d)$ with $\delta=0$. For each polynomial difference check the cubic formula and assemble the exponential by partitions. The cycle digest covers all nonzero differences with these common denominators.

At cutoff $n$ multiply the preceding denominator for $(n,n)$ by $n!\prod_{i=1}^n(1-q^i)$. Every further exact division is checked. Before imposing balance, expand the geometric series in $p$ and test the leading obstruction. For $u^i v^j p^h$ substitute $u^{i+h}v^{j+h}t^h q^{\lfloor n/2\rfloor-h}$, which includes a common power to clear negative exponents. Symmetry allows $i\ge j$. All 21 accumulated entries vanish identically at $n=8$. The remaining three nonconstant representatives have total degree at most two, where the cycle moments already agree.

## Independent test by finite Laurent products

[finite.py](finite.py) evaluates all positive and negative root factors directly for $q=1/b,\ t=q^k$. It uses integer coefficients scaled as in the [Macdonald test](../macdonald/CHECKS.md). At each parameter choice it checks the common normalization and substitutes the directly integrated monomials in 430 unsolved Ward equations through size twelve.

Separately, insert the adjoint as $N$ zero weights and the roots, scaling each root by the cycle part. The resulting 58 moments per case through cycle size six agree with the defining-alphabet reconstruction and give the stated cubic difference. Build the balanced exponential directly using $u\partial_u+v\partial_v$. The 27 nonconstant coefficients through degree six agree, including both orders of the scalar weights.

| $q$ | $t$ | Rank | First discrepancy off balance |
|---|---|---:|---|
| $1/2$ | $1/8$ | 3 | Degree four |
| $1/3$ | $1/81$ | 2 | None, isomorphic root systems |
| $1/3$ | $1/81$ | 3 | Degree four |

The finite test uses neither generic-rank division nor the polynomial denominators. Its digest records the sign flag, partition and normalized direct moment. It tests specializations. The all-rank conclusion rests on the polynomial calculation.
