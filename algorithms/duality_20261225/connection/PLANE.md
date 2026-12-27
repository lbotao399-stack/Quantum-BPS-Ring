# Sharpness with only two differentiated flavours

[Bound](RIGIDITY.md) · [Split test](CLOSURE_TEST.md) · [General construction](SHARP.md) · [Checks](LAST_CHECKS.md)

Let $n=m-1\ge1$. Start with the defining trace of $X^{2n}$. Multiply successively on the right by the defining traces of $Y^{2j}$ for $j=1,\ldots,n$ in that order, translating each of the latter traces in the third odd direction. The scalar directions $X,Y$ are independent. The two-dimensional bound applies. At order $n$ this product has a nonzero classical split in each classical series at sufficiently large rank.

At this order the $n$ common translations and at most $2n$ original incident slots must supply $3n$ derivatives on the odd differences after the cubic integrations. Thus no cubic may be trivalent. Every edge after suppression of the cubics must join different flavours to receive all three different derivatives. The only possibility is a star on the first trace, with one triangle per step. The colour and slot signs are fixed by the [same permutation calculation](SHARP.md#one-contracted-graph). In particular no cancellation arises from using odd traces in the last $n$ factors. Their order is fixed.

## The original coefficient

Use the square-zero first scalar of [the colour calculation](SHARP.md#invariant-colour), or any conjugate or nonzero multiple of it. Write $\chi_j$ for the colour of the zeroth flavour coefficient of $C$ on leg $j$. Removing the indicated nonzero factors, the colour polynomial is
$$
 \prod_{\substack{1\le j\le n\\\text{stages in order}}}
       \kappa([X,Y^{2j-1}],\chi_j).
$$
The scalar part subtracted from a traceless gradient in the unitary series drops from the bracket. We need $n$ independent functionals on colours of common weight one for a Cartan element $T$ commuting with $Y$.

* For $SU(N)$ take $N\ge n+2$. In the defining basis take $X$ to have entries one in row one and columns $2,\ldots,n+1$, zero elsewhere. Choose diagonal $Y,T$ with entries $0,1,2,\ldots,n$ and $0,1,1,\ldots,1$ respectively on the first $n+1$ directions. Use the next entry to cancel the trace. Choose the $n$ colours $E_{k1}$, $2\le k\le n+1$.
* In the signed series take $r\ge\max(3,n+1)$ and use paired labels as before. Set $X$ equal to the sum of $E_{1,-k}-E_{k,-1}$ over those $k$ in the orthogonal series. In the symplectic series use the rank-one upper-right block with all entries one on the first $n+1$ paired directions. These follow by a change of basis on the isotropic subspace and the dual change on its partner. Use diagonal $Y,T$ with entries $0,1,2,\ldots,n$ and $0,-1,-1,\ldots,-1$ on the positive labels, opposite entries on the paired labels. Take $E_{-k,1}-E_{-1,k}$ for orthogonal colours and $E_{-k,1}+E_{-1,k}$ for symplectic colours.

Thus the matrix of the functionals on these colours is, up to nonzero row or column factors, $((k-1)^{2j-1})_{j,k}$. Its determinant is nonzero by the Vandermonde determinant on the squares. One may perturb the diagonal to a regular element. Testing with the same odd linear combination on all legs gives this determinant, including its signs.

Again use total momentum one on $X$ in the plus direction, $Y$ constant, and a linear minus jet of the odd zeroth flavour coefficient. At each step the old spoke has longitudinal fraction $-z_j$ of the old spectator momentum. Write $b_j=1-z_j$, of density $2b_j$ on $(0,1)$, and
$$
 Z_i=\prod_{\substack{j>i\\\text{later stages}}}b_j,\qquad
 \frac1{2^n}\mathbb E\!\left[\prod_{i\ \mathrm{stages}} Z_i\right]
   =\frac1{2^n}\prod_{\substack{1\le j\le n\\\text{stages}}}\frac2{j+1}
   =\frac1{(n+1)!}.
$$
This is the momentum factor at order $n$.

## The split including the surviving test colour

Use the same extra plus jet $\psi T$ and ordering of odd coefficients as in [the three-flavour test](SHARP.md#the-classical-split-is-nonzero). Retain both components of the momentum $p$ of $X$, and $q_i$ for the spectator momentum in the $i$th power of $Y$. Use $\lambda_i$ for its triangle survivor. At step $i$ the determinant is $\langle \lambda_i,L_i\rangle$, where $L_i$ is the full old injection. The contribution $a_i\lambda_i$ to its second argument drops out. Here $a_i$ is independent uniform on $(0,1)$. The spoke ending on the old input carries
$b_i a_i\lambda_i-(1-b_i)L_i$. Consequently
$$
 \begin{aligned}
 L_n&=p+\sum_{\substack{j<n\\\text{earlier stages}}}(q_j+\lambda_j),\\
 L_{i-1}&=b_i(L_i+a_i\lambda_i)-q_{i-1}-\lambda_{i-1}\qquad(i\ge2).
 \end{aligned}
$$
In particular the coefficient of $p$ in $L_i$ is $Z_i$. After division by this coefficient the coefficients of $\lambda_j$ for $j<i$, $\lambda_j$ for $j>i$, and $q_i$ are respectively
$$
 1,\qquad 1-\frac{1-a_j}{Z_j},\qquad 1-\frac1{Z_i} .
$$
These follow by dividing each recursion by $Z_{i-1}=b_iZ_i$. All ratios below multiply the original integrand.

1. Rotation of the first scalar by $T$ gives weight $-1$ on each functional and there are $n$ functionals. Each scalar momentum derivative acts on the total $p$ and contributes $n$ by homogeneity. Thus the contribution is $-n^2$. Rotation of $Y$ by $T$ gives zero.
2. Splitting a ghost with $\psi T$ gives weight one. As in the preceding test omit its own coefficient in its determinant. The contribution is the sum of the first two coefficients above over distinct ordered pairs. The chosen transverse colours commute pairwise, so there is no split into two such colours.
3. If $T$ survives in slot $i$, its functional vanishes unless $Y^{2i-1}$ is rotated by a transverse colour $U$ in that slot. Equivariance and $[T,U]=U$ give
$$
 \kappa([X,[U,Y^{2i-1}]],T)=\kappa([X,Y^{2i-1}],U).
$$
The reversal of determinant orientation cancels the exchange of the test and transverse odd variables. This adds $1-1/Z_i$ for each $i$.

Combining all terms cancels the constant part. The multiplier is
$$
 -\sum_{\substack{1\le i\le n\\\text{stages}}}
       \frac{1+(i-1)(1-a_i)}{Z_i}.
$$
Under the measure weighted by the original integrand $\prod_{i\ \mathrm{stages}} Z_i$, the mean of $1/Z_i$ is $(n+1)/(i+1)$ by the same one-variable moments. The mean numerator is $(i+1)/2$ independently. Thus the signed split coefficient is
$$
 -\frac{n(n+1)}{2(n+1)!}=-\frac1{2(n-1)!}.
$$
In particular the term with a surviving $T$ cannot in general be omitted. At $n=2$ the three contributions in the order above are $-2/3,1/4,-1/12$, with sum $-1/2$.
