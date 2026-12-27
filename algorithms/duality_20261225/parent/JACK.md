# Every Schur correlation of the extreme baryon and its dual

[Question](JACK_TEST.md) · [Vector equation](VECTOR.md) · [Endpoints](ENDPOINTS.md) · [Six-point tests](SIX.md) · [Pairings](OPE.md)

Take $p$ insertions of the same [extreme baryon](BARYON.md) and $p$ of its opposite, of degree $n$ in elementary hypers. Use $K_p$ for the pairing of the $p$th power at unit covariance, as in [the moment calculation](OPE.md). Here $p$ counts points of one sign. With $G$ the full Wick polynomial, the following three comparisons agree on the Schur locus after division by $K_p$.

| Theory | Degree $n$ | First operator | Second operator |
|---|---:|---|---|
| $\mathcal N=4$, $SO(2r+1)$ and $USp(2r)$ | $2r$ | sum of the squares of the signed maximal Pfaffians | determinant of the symmetric tensor |
| $\mathcal N=2$ orientifold chains | $2r$ | orthogonal square after [propagating the covector](BARYON.md) | determinant at the unitary end |
| $\mathcal N=2$ odd unitary parent | $2N+1$ | $v S v^{\mathsf t}$ | $\det S$ |

In the first row these are the last nonconstant coefficients of the defining characteristic polynomials, up to the choice of the two forms. For the odd skew matrix expand in principal minors of size $2r$. For the symplectic matrix use its identification with a symmetric tensor by the symplectic form. This gives an explicit common answer for a generating family of correlation functions of the [signed pair](../voa/README.md). The [power norm](OPE.md#every-power) also matches $K_p/K_1^p$, so normalizing a single pair suffices in every row.

## The common series

Write $x_i,y_j$ for the two sets of positions after inversion of the bras, and $C_{ij}=1/(1-x_i y_j)$ for the stripped scalar propagators. Let $P_\lambda$ be the monic Jack polynomial of parameter $1/2$, $b_\lambda$ its reciprocal stable norm, and $\lambda_i$ the row lengths of a partition of length at most $p$. Then
$$
 \boxed{\displaystyle
 \frac{G(C)}{K_p}\prod_{i,j} C_{ij}^{\,2} =
 \sum_{\substack{\lambda\ \mathrm{partitions}\\\ell(\lambda)\le p}}
 b_\lambda P_\lambda(x)P_\lambda(y)
 \prod_{(i,j)\in\lambda}
 \frac{n+2(p-i)+j+1}{2(p-i)+j+1}.}
 \tag{1}
$$
The equality is of convergent expansions near zero, hence fixes the meromorphic function. In particular the pole coefficients of products with all remaining insertions agree. Unequal numbers vanish by charge. Coalescing equal signs and differentiating gives all powers and translations. This does not by itself compare products with arbitrary other operators of the $\mathcal N=2$ theories. The interpretation at nonzero physical coupling uses [Schur protection](../voa/PHYSICAL.md#from-spectra-to-operator-products).

## A common second-order equation

First put $C_{ij}=1/(x_i-w_j)$. Denote the combined positions by $u_i$ with sign $s_i=1$ on $x$ and $-1$ on $w$. Let $\Delta(x)=\prod_{i<j}(x_i-x_j)$. Set
$$
 \Psi=\Delta(x)^2\Delta(w)^2\prod_{i,j} C_{ij}^2\,G(C).
$$
For the Pfaffian constructions [the vector equation](VECTOR.md) and [the two contractions](ENDPOINTS.md) give
$$
 \left(
 \sum_{i\ \mathrm{points}} s_i \partial_{u_i}^2
 -4\sum_{\substack{i<j\\s_i=s_j}}\frac{s_i}{(u_i-u_j)^2}
 \right)\Psi=0 .
 \tag{2}
$$
The symmetric determinant satisfies the same equation, by a matrix integral.

In that integral strip the scale so that the propagator on the symmetric entries is the sum of the two index matchings times $C_{ij}$. Let $H$ be a square quaternion matrix with $p$ rows. Represent its entries by
$$
 H_{ij}=\begin{pmatrix} a & b\\-\bar b & \bar a\end{pmatrix}
$$
with independent circular complex Gaussians $a,b$ of variance $C_{ij}>0$ at that entry. All blocks are independent. Using the ordinary determinant of the complex matrix,
$$
 G(C)=\mathbb E\big[\det_{\mathbb C}(H)^n\big].
 \tag{3}
$$
For a proof represent every determinant by the top Grassmann coefficient of $\exp(\xi S\eta)$, with two sets of $n$ odd variables at each point. Use $\alpha,\beta$ for the bra variables. Contracting a pair of symmetric entries in the exponential gives the quartic
$$
 C_{ij}\big[-(\xi\alpha)(\eta\beta)+(\xi\beta)(\eta\alpha)\big]
$$
with the colour contractions in the displayed order. Reverse the overall sign in the bra bilinear. The resulting quartic is exactly the Gaussian contraction of the cross bilinear with block $H_{ij}$ on these two odd doublets. The top coefficient now separates into one determinant of $H$ per colour. The remaining overall sign is positive, as seen for diagonal covariance where both sides are positive. The one-pair value is $(n+1)!$ by the gamma moment of $|a|^2+|b|^2$.

Write $Z,W$ for quaternion Hermitian matrices with eigenvalues $x,w$, taking $\min x>\max w$. With the real quaternion trace $\operatorname{tr}$ (half the trace of the complex model), the product $\prod C_{ij}^2 G$ is, up to a constant, the integral of
$$
 \det_{\mathbb C}(H)^n
 \exp\big[-\operatorname{tr}(ZHH^*)+\operatorname{tr}(WH^*H)\big]\,dH .
$$
Indeed each Gaussian block has two complex coordinates. The two flat Laplacians for the trace metric act equally, since $\operatorname{tr}((HH^*)^2)=\operatorname{tr}((H^*H)^2)$. The integral is invariant under independent unitary quaternion conjugations of $Z,W$. In eigenvalues the flat Laplacian has radial part
$$
 \sum_{i\ \mathrm{eigenvalues}}\partial_{x_i}^2+
 4\sum_{i<j}\frac{\partial_{x_i}-\partial_{x_j}}{x_i-x_j}.
$$
Each off-diagonal quaternion contributes four powers to the volume $\Delta(x)^4$ by diagonalization. Conjugating by $\Delta(x)^2$ gives the ordinary second derivatives minus $4\sum_{i<j}(x_i-x_j)^{-2}$. The three-index terms cancel by cyclic partial fractions. This proves (2) for the determinant on that open set and hence identically.

## From the rational equation to Jack polynomials

Put $k=n+2$. Every position has degree $n$ in $G$. The extra factors in $\Psi$ give two more units, so
$$
 \sum_{i\ \mathrm{points}}\partial_{u_i}\Psi=0,\qquad
 \sum_{i\ \mathrm{points}}
 (u_i^2\partial_{u_i}+k u_i)\Psi=0 .
$$
Commute the second operator twice with the operator in (2) and divide by twelve. Up to constants that cancel between the equal sets, the result says the following operator on $x$ acts as the same one on $w$,
$$
 \sum_{i\ \mathrm{points\ of\ one\ sign}}
 \big((x_i\partial_{x_i})^2+k x_i\partial_{x_i}\big)
 -4\sum_{i<j}\frac{x_i x_j}{(x_i-x_j)^2}.
$$
In fact the constant per variable in the double commutator is $k(k+1)/6$ and that per pair is $-2/3$. Set $w_j=1/y_j$ and strip $\prod_j y_j^k$ and the common sign. The substitution sends the Euler derivative on that side to $-y_j\partial_{y_j}-k$, preserving the quadratic expression. Denote the left side of (1) by $K(x,y)$. Removing $\Delta(x)^2\Delta(y)^2$ now gives
$$
 \mathcal D_x K=\mathcal D_y K,\qquad
 \mathcal D_x=\sum_i x_i^2\partial_{x_i}^2+
 4\sum_{i<j}\frac{x_i^2\partial_{x_i}-x_j^2\partial_{x_j}}{x_i-x_j}.
 \tag{4}
$$
Here the sums run over the coordinates of the indicated alphabet. Constants and the same multiple of the degree operator cancel, since only equal degrees occur. The translation equation in the original coordinates, after this substitution and the same removals, is
$$
 \sum_{i\ \mathrm{ket}}\partial_{x_i}K
 =\sum_{j\ \mathrm{bra}}\big(y_j^2\partial_{y_j}+(n+2p)y_j\big)K .
 \tag{5}
$$

For completeness, use the Jack triangular eigenbasis, one-box Pieri rule and Cauchy identity of Macdonald, *Symmetric Functions and Hall Polynomials*, VI, section 10 (equivalently the Jack limit of VI, sections 4–6). On $P_\lambda$ the eigenvalue of (4) is
$$
 E(\lambda)=\sum_{\substack{i=1,\ldots,p\\\text{rows}}}\lambda_i(\lambda_i-1+4(p-i)).
$$
For $R(a)=\sum_{j\ \mathrm{bra}}(y_j^2\partial_{y_j}+a y_j)$ one has
$$
 R(a)=\tfrac12[\mathcal D_y,p_1]+(a-2(p-1))p_1,\qquad p_1=\sum_{j\ \mathrm{bra}}y_j .
$$
Thus on adding a box in row $i$ of $\lambda$, the coefficient of $R(n+2p)$ divided by that of $R(2p)$ is
$$
 \frac{\lambda_i+2(p-i)+n+2}{\lambda_i+2(p-i)+2}.
$$
The Jack Cauchy kernel $\prod C_{ij}^2$ satisfies (5) at $n=0$ by differentiation. Its diagonal expansion with coefficients $b_\lambda$ therefore shows the lowering operator on the left removes exactly one box with nonzero coefficient at every corner. Multiplying each diagonal coefficient by the product in (1) gives (5) at the required $n$ and automatically gives (4).

Finally, $K(0,y)=1$ by the definition of $K_p$. In a first nonzero bidegree of a difference with the proposed series, (5) forces annihilation by the lowering operator. At fixed second Jack label, (4) restricts the first labels to a single eigenvalue. Two different labels of that eigenvalue cannot lower to the same diagram. The possible increments $2\lambda_i+4(p-i)$ at its addable boxes are distinct. Every positive diagram can be lowered. Hence the difference vanishes, proving (1) even in degenerate eigenspaces.
