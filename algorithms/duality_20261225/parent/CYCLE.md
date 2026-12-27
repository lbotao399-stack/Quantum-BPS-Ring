# Free coefficients at six and more points

[Prediction](CYCLE_TEST.md) · [Schur equality](JACK.md) · [Direct matrices](density.py) · [Spectra](density.txt) · [Six-point polynomials](SIX.md)

In $\mathcal N=4$ Yang–Mills take the last nonconstant characteristic coefficient of the defining matrix at each of three ket and three bra insertions. Put $n=2r$ for its degree, $C_{ij}$ for the independent ket-to-bra propagators and $K_1$ for its two-point coefficient at unit propagator in the respective theory. In the Wick polynomial divided by $K_1^3$ the difference $SO(2r+1)$ minus $USp(2r)$ in the coefficient of
$$
 (C_{11} C_{22} C_{33})^{n-2}(C_{12} C_{23} C_{31})^2
 \quad\text{is}\quad
 \boxed{\frac{4(n-2)(n+2)(n+3)}{n^2(n-1)(n+1)^2}} .
 \tag{1}
$$
In particular the differences at ranks three and four are $32/245$ and $55/756$. They persist for every longer single cycle and every $r\ge 3$. These are differences of the actual free polynomials. Already in Euclidean four-space the nine squared distances between the two triples vary over an open set. Fix three noncollinear kets and move each bra off their plane. The three gradients of its squared distances are independent. Use one null scalar polarization on all kets and a dual polarization on all bras. The result on the Schur locus is instead [identical at every number of insertions](JACK.md). A comparison at inverse couplings outside the protected locus needs dynamical information.

## Cyclic contractions

For a degree-$n$ operator use its unit symmetric coefficient tensor on the elementary one-letter space. For several species take their direct sum with the respective Gaussian forms. Write $R_j$ for the reduced density after tracing out $n-j$ slots of the rank-one projector. In $p$ ket and $p$ bra insertions keep $n-j$ propagators straight per pair and send $j$ cyclically to the next pair. For $p\ge2$ the coefficient after division by $K_1^p$ is
$$
 \binom nj^p \operatorname{Tr}(R_j^p).
 \tag{2}
$$
Indeed each straight contraction performs the partial trace, and the remaining slots are joined into one trace. The multiplicity per ket–bra pair before normalization is $(n!)^2/((n-j)!j!)$. For the symmetric determinant $R_j$ is uniform on the [diagram $(2^j)$](FOUR.md#cutting-a-symmetric-tensor). In particular for $j=2$ its nonzero eigenvalue is $1/d$ with
$$
 d=\frac{n^2(n^2-1)}{12}.
$$

## The odd orthogonal spectrum

Let $m=n+1$ and use unit independent upper skew entries of $A$, a scale which drops out of (2). The polynomial $D$ is the sum of the squared Pfaffians on all size-$n$ principal submatrices. The symmetric square of the two-form space splits under the orthogonal group into four parts. Total alternation gives the four-form. On its kernel the two traces give the scalar and traceless symmetric tensor. The trace-free kernel there has the Weyl curvature symmetries. These are the multiplicity-one traceless orthogonal tensors of shapes $(),(2),(2,2),(1^4)$, respectively, for odd $m\ge5$. The eigenvalues are

| Subspace | Dimension | Eigenvalue of $dR_2$ |
|---|---:|---:|
| Scalar | $1$ | $1$ |
| Traceless symmetric | $m(m+1)/2-1$ | $2(n-2)/(3(n-1))$ |
| Weyl curvature | $m(m+1)(m+2)(m-3)/12$ | $(n-3)/(3(n-1))$ |
| Four-form | $\binom m4$ | $4n/(3(n-1))$ |

To prove this, project two slots onto the square of a fixed unit elementary two-form. Each entry occurs at most twice. Its square coefficient in $D$ is exactly the analogous invariant with both labels omitted. The Gaussian squared norm of a squared Pfaffian of size $n$ is $n!$ by the [even Pfaffian argument](OPE.md#every-power). Distinct omitted labels are orthogonal by multidegree in the colours. Thus $K_1=m n!$ and the indicated diagonal entry of $R_2$ is
$$
 A_0=\frac{2(m-2)(n-2)!}{\binom n2\,m n!}
     =\frac{4}{n^2(n^2-1)}.
$$
Two different elementary squares sharing one label have entry $A_0/(m-2)$, because the only common residual term omits the union of the two pairs. Disjoint pairs give zero. Sign flips on individual axes make this block invariant.

On the space of functions of unordered pairs the adjacency matrix for sharing one label has eigenvalues $2(m-2),m-4,-2$. The constant function, the sums of two entries of a traceless diagonal vector, and the kernel of all one-label sums give these three parts directly. Their tensors are respectively scalar, traceless Ricci and Weyl, with zero total alternation. This gives the first three rows of the table. The fourth follows from trace one. In particular
$$
 \operatorname{Tr}(R_2^2)=\frac1d,\qquad
 \operatorname{Tr}(R_2^3)=
 \frac{16(11n^3-12n^2+n-24)}{n^5(n-1)^4(n+1)^2}.
$$
Subtract $1/d^2$ and multiply by $\binom n2^3$ to get (1). For $p>2$ apply strict Jensen to the eigenvalues of $R_2$ with their own probabilities, using the strictly convex function $x^{p-1}$. Their mean is $1/d$ and the positive eigenvalues are unequal. This proves strict excess in (2) over the symmetric determinant for every such $p$.

The [direct calculation](density.py) expands the Pfaffians in skew entries and builds the Gram matrix of all second partial derivatives with the Gaussian factorials. For ordered slots the dividing factor is $n(n-1)K_1$. In unordered coordinates the columns for two distinct entries carry multiplicity two. The parity of colour labels splits the computation into $16,57,163$ blocks in dimensions $55,231,666$. Factoring the integer characteristic polynomials reproduces the entire table at $m=5,7,9$.

## One exchanged letter in the interacting matter examples

The $\mathcal N=2$ comparisons already differ at $j=1$. If a species occurs $k$ times and its irreducible one-letter space has dimension $M$, then its block of $R_1$ is $k/(n M)$ times the identity. This follows from the fixed species counts and compact symmetry. Its contribution to (2) is $k^p/M^{p-1}$.

For the odd parent of degree $n$ the two blocks have $(k,M)=(n-1,n(n-1)/2),(1,n(n+1)/2)$. At $p=3$ the difference from the determinant is
$$
 \frac{4(n-1)}{n(n+1)^2}.
$$
For a [chain](QUIVERS.md) with $L$ links let $m_i=n+1-2i$. The alternating end gives $(m_L-1,m_L(m_L-1)/2)$ and each link gives $(2,m_i m_{i-1})$. At $p=3$ the difference from the determinant is
$$
 \frac{4(m_L-1)}{m_L^2}
 +\sum_{\substack{1\le i\le L\\\text{links}}}
 \frac{8}{m_i^2m_{i-1}^2}
 -\frac{4n}{(n+1)^2}
 =
 \sum_{\substack{1\le i\le L\\\text{links}}}
 \frac{8(m_i^2-1)}{m_i^2m_{i-1}^2}.
$$
The four-point coefficients agree by [the exchange identity](FOUR.md). The same strict convexity argument applies to every longer cycle for the parent and for $L>0$.
