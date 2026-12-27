# Independent constant terms and exact rank polynomials

[Statement](README.md) · [Balance](BALANCE.md) · [Output](checks.txt)

From this directory with Python 3.13 and python-flint 0.9.0 run without optimization. The first three lines of calculation suffice for the short check. The last calculation recomputes all cycle types through degree eighteen from scratch.

~~~sh
set -eo pipefail
{
  python3 -Bu weyl.py
  python3 -Bu wrap.py
  python3 -Bu balance.py
  python3 -Bu balance.py 18
} | diff -u checks.txt -
~~~

## A separate integral for each component

[weyl.py](weyl.py) evaluates normalized scalar averages by expanding just the positive-root factors $K_{t_\alpha}(z^{-\alpha})$, where $K_t(x)=(1-x)/(1-tx)$. This works on Weyl-invariant inputs by averaging over the Weyl group, as in [the scalar symmetrization](GROUPS.md). The scalar relating the full product and this one cancels in the normalization. In the positive-root cone the constant monomial has coefficient one.

Use $B_N,C_N,D_N$ for the odd, symplectic and positive even torus. The negative component uses $C_{N-1}$ with parameter $t^2$ on the long roots and $t$ on the short roots. Include the fixed eigenvalues of the component. To restore the even orthogonal projections, multiply the two component averages by $1+t^N$ and $1-t^N$, then take the half sum or half difference. All results have the common factor $\phi_N(t^2)$ multiplying the unnormalized integral.

Let $c(\lambda)$ be the constant term after insertion of $z^\lambda$. It is zero outside the positive root cone in the root lattice. For a simple root $\alpha$ and its reflection $s_\alpha$ with $\langle\lambda,\alpha^\vee\rangle>0$,
$$
 c(\lambda)=t_\alpha c(s_\alpha\lambda)
 +t_\alpha c(\lambda-\alpha)-c(s_\alpha\lambda+\alpha).
$$
Indeed, after multiplication by $1-t_\alpha z^{-\alpha}$ the product is $1-z^{-\alpha}$ times a series invariant under the reflection. Applying the reflection therefore introduces the factor $-z^\alpha$. At pairing one this reduces to $c(\lambda)=t_\alpha c(\lambda-\alpha)$. Every nonzero weight left in the cone has a positive simple pairing, and the recursion strictly decreases height.

Compare this construction with the [Hall–Littlewood implementation](moments.py) for every even trace degree through twelve in ranks two, three and four, and eight in rank five. All 2,084 projected moments agree as polynomials.

## Wrapping coefficients

[wrap.py](wrap.py) treats $g_n$ and $\widehat g_n$ independently with weight $n$. There are 139 monomials through weight six including the constant. Write $a_h$ for the rank coefficients of a parent moment after multiplication by $\phi_N(t^2)$ as in [the balance test](BALANCE.md). For the even ordinary group take $h=\lceil\ell/2\rceil$. For the determinant use $h=\ell/2$ and remove $t^{N-h}$ before extracting $a_h$.

By the Euler series in [the length calculation](LENGTH.md), at wrapping $k$ the numerator before division by the stable expectation is
$$
 \sum_{\substack{h\ge0\\\text{rank coefficients}}}
 \frac{a_h}{\phi_h(t^2)}s^{2kh}
$$
with an additional $s^h$ in each determinant term. At $k=0$ any ordinary row gives the common denominator. For the odd orthogonal parent multiply the numerator by $s^k$ to account for the difference between $2Nk$ and $(2N+1)k$ in the prefactor. The remaining $1/\phi_k(s^2)$ is on both sides.

Compute the brane series independently by direct Weyl expansion with the transformed coefficients (2), multiplying by the stable expectation. Clear powers of two, a factorial, scalar denominators and a common Laurent monomial. Parent polynomial reversal implements $t=1/s$ exactly. This verifies all four identities at $k=2,3,4$ in 1,668 polynomial comparisons, including the disconnected component.

## Balance

[balance.py](balance.py) tests the [closed obstruction and physical coefficients](BALANCE.md). The moment digest includes each nonzero difference of rank coefficients before substitution, recording the cycle type, binomial index and integer coefficients in increasing order. It is a check on the intermediate computation even when the answer vanishes. The sums count polynomial entries reached before discarding zeros. The short and extended checks both retain all ranks.

## The first wrapping without a degree cutoff in the theorem

For the [lens identity](LENS.md), run the following short check independently of the degree-eighteen run.

~~~sh
set -eo pipefail
python3 -Bu lens.py | diff -u lens.txt -
~~~

The [receipt](lens.txt) was reproduced from an archive of commit `d6c1de0` with Python 3.13.2 and python-flint 0.9.0. At each of four sets of weights the calculation compares the two separate parent coefficients with the transformed integrals through degree eleven, using all 195 cycle types per group. One specialization uses $s=3$, outside the initial transformed chamber. The three gamma products are also checked by their logarithms, with the endpoint cancellation performed after summing plethystic powers. Doubling only $q$ with the other weights fixed first spoils the identity at degree six in each case. These are checks on the proof and its normalization. No extrapolation in degree is used.
