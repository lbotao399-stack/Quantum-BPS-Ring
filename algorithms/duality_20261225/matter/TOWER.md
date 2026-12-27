# A primary for every pair of nonnegative integers

[Prediction](TOWER_TEST.md) · [Upper bound](BOUNDS.md) · [Nonzero pairing](PAIRING.md)

Use $SU(N)$ with $2N$ full flavours, $N\ge3$. Choose the first $N$ flavours of the positively charged quarks and the last $N$ of the negative ones. They have no mutual poles. Write $A$ for the square matrix from the first set, with rows in the first flavour block, and $D$ for the matrix from the last set, with columns in the second block. Their shared index is a canonical colour pairing. Thus $F=A D$ spans the upper off-diagonal block of the flavour currents, and the two highest baryons are $B_+=\det A,\ B_-=\det D$ with the determinant conventions of (5.36) of [Beem et al.](https://arxiv.org/abs/1312.5344). Use $K$ for the opposite current block. Write $J_n$ for the trace-current modes, with level $k=-2N^2$.

## The divided product

Take $a,b\ge0$ with $p=a+b$. For every size-$a$ subset $S$ of the $p$ points, assign signs $\sigma_i=+1$ on $S$ and $-1$ off it. Use the vacuum $\mathbf1$ and form
$$
 V_S(z)=B_{\sigma_1}(z_1)\cdots B_{\sigma_p}(z_p)\mathbf1,
 \qquad D_S(z)=\prod_{i\in S,\ j\notin S}(z_i-z_j).
$$
For any corresponding family $U_S$ write
$$
 \mathcal L_{a,b} U
 =\left.\left(\sum_{\substack{|S|=a\\\text{assignments}}}
                    \frac{U_S(z)}{D_S(z)}\right)\right|_{z=0}.
$$
Here use families regular in the point variables and equivariant under simultaneous permutation of the points and signs. The sum is regular degree by degree. Multiplication by the full Vandermonde gives an alternating polynomial, hence one divisible by that Vandermonde. Equivalently residues cancel by swapping two opposite signs at coincident points. Only the homogeneous part of degree $ab$ contributes to the displayed value.

Let $\Pi$ be projection to the common kernel of the strictly positive trace modes along negative trace descendants. At finite weight it is the terminating operation
$$
 \Pi=\prod_{m\ge1}\left(
 \sum_{\substack{j\ge0\\\text{oscillator occupations}}}
 \frac{(-1)^j J_{-m}^{\,j}J_m^{\,j}}{j!(km)^j}
 \right).
$$
The oscillator commutator $[J_m,J_{-m}]=km$ proves the projection formula and $\Pi J_{-m}=0$ for $m>0$. Take
$$
 \boxed{v_{a,b}=\Pi\mathcal L_{a,b} V .}
$$
It has charge $N(a-b)$ and weight $h_{a,b}=pN/2+ab$. Under the two diagonal blocks of the flavour group its finite type is the character $\det^a\otimes\det^{-b}$. The nonnegative modes of $F$ kill it since the positive fields have regular products. Thus it is a highest vector of traceless weight $p\omega_N$ if nonzero. The strictly positive modes of the two traceless diagonal blocks annihilate each determinant. The remaining traceless block-scalar current has equal charge on the two determinants, so its mode $n>0$ gives the common factor $\sum_{\substack{1\le i\le p\\\text{points}}}z_i^n$ times a constant, zero after the regular sum and evaluation. The positive trace modes vanish by construction.

## The stress tensor cancellation

Let $L_n$ be the full conformal modes and $L_n^J$ the Sugawara modes for the trace current. The difference is the traceless Sugawara operator by [the quadratic relation](BOUNDS.md#the-allowed-rectangles). It commutes with $\Pi$. For $n>0$ evaluate $\Pi(L_n-L_n^J)V_S$ before taking the divided product. Set
$$
 p_j=\sum_{\substack{1\le i\le p\\\text{points}}}z_i^j,\qquad
 p_j^\sigma=\sum_{\substack{1\le i\le p\\\text{points}}}\sigma_i z_i^j .
$$
The determinants are primaries of weight $N/2$. In $L_n^J$ all terms with a negative mode on the left are removed by $\Pi$. The remaining modes are evaluated on the ordered product by the trace Ward identity, including mode zero. Hence the operator inside the projection on the family is
$$
 \sum_{\substack{1\le i\le p\\\text{points}}} z_i^{n+1}\partial_{z_i}
 +\frac N2(n+1)p_n
 +\frac14\sum_{\substack{j=0,\ldots,n\\\text{current modes}}}
       p_j^\sigma p_{n-j}^\sigma .
$$
The last sign and factor come from $-N^2/(2k)=1/4$. Subtracting the same expression with all signs positive in that last sum gives
$$
 -\sum_{\substack{i\in S,\ j\notin S\\\text{opposite pairs}}}
 \frac{z_i^{n+1}-z_j^{n+1}}{z_i-z_j}
 =-\sum_{\substack{1\le i\le p\\\text{points}}}z_i^{n+1}\partial_{z_i}\log D_S .
$$
This changes the derivative of the numerator divided by $D_S$ into the derivative of the quotient. All other terms are common symmetric polynomials of degree $n>0$ times the regular sum. Therefore
$$
 (L_n-L_n^J)v_{a,b}=0,\qquad n>0 .
$$
At mode zero the traceless Sugawara eigenvalue is exactly the finite Casimir value by the weight and the charge. This argument alone does not show that every positive mode of $K$ vanishes.

## The last block

Suppose $m\ge1$ is maximal with $K_m v_{a,b}\ne0$ as a matrix of states. Such a maximum exists by weight. In the traceless Sugawara equation at mode $m-1$, commute nonnegative modes to the right. Terms with a positive block-diagonal mode acting on the state vanish, as do all terms ending with a nonnegative $F$ mode. The terms at two nonnegative mode numbers with $F$ to the left of $K$ commute to a block-diagonal mode, which kills the state if $m>1$. At $m=1$ the two-zero-mode part is the finite Casimir already subtracted. In the remaining negative and positive pairings maximality leaves only mode $-1$ of $F$ with mode $m$ of $K$. Its coefficient is nonzero, the two orders giving the same trace pairing. Thus
$$
 \operatorname{Tr}(F_{-1}K_m)v_{a,b}=0 .
 \tag{1}
$$

To test the whole matrix use the [localized full-frame calculation](OPEN.md#the-local-calculation) with coordinates given by **both** high blocks $A,D$, an isotropic half of the matter. Invert both determinants. The quotient coordinates on this open set are the invertible matrix $F=A D$ and $B_+=\det A$, also nonzero. Indeed $A$ can be prescribed up to gauge by its determinant, and $D=A^{-1}F$. Under the block-diagonal group with elements $g_1,g_2\in GL(N)$,
$$
 (F,B_+)\longmapsto(g_1 F g_2^{-1},\det(g_1) B_+).
$$
The degree for the filtration is obtained from the block grading with charges $+1$ on the two high sets and $-1$ on their partners. The same localized cohomology and injection apply.

Take the highest momentum symbol of the matrix $K_m v_{a,b}$ on this chart. It is killed by all nonnegative $F$ modes, since their commutator with $K_m$ gives positive diagonal modes, with no central term. As in [the first probe](OPEN.md#global-generators), its symbol is independent of the momentum conjugate to $F$ and all jets of that momentum. All strictly positive block-diagonal modes also kill the matrix by maximality. Their leading action is the cotangent action of the positive block loops. This follows directly on coordinate and momentum letters by a single contraction. The product of $B_+$ with its conjugate cotangent coordinate is invariant under these transformations, including as a whole Taylor series. Use that product instead of the last momentum since $B_+$ is invertible. The positive loops act transitively on the positive jets of $F,B_+$ with constants fixed. Indeed choose a left loop of any prescribed determinant with constant identity, and then solve for the right loop from the desired $F$. Thus the symbol depends only on the constant base point and the jets of this invariant cotangent coordinate.

On constants the two general linear groups act transitively and the stabilizer at $F=1,B_+=1$ is the diagonal $SL(N)$. The finite character $\det^a\otimes\det^{-b}$ restricts trivially there. Under this stabilizer the matrix transforms by conjugation. The symbol at this base point must therefore be a scalar matrix for every value of the invariant jets. The leading symbol of (1) takes its ordinary trace, since mode $-1$ of a coordinate is multiplication to top order. That trace is $N$ times the scalar. It cannot vanish for a nonzero covariant symbol by transitivity. This contradicts (1) and proves annihilation by the entire last block.

The [two-point calculation](PAIRING.md) proves $v_{a,b}\ne0$, including at the empty and one-species ends.
