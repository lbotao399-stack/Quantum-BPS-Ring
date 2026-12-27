# Products of the surviving baryons

[Question](OPE_TEST.md) · [Operators and their lifts](BARYON.md) · [Four-point proof](FOUR.md)

Take either pair of [extreme baryons](BARYON.md) and let $n$ be the number of hyper letters in one baryon. In a chain $n=2r$, independently of the length. In the odd unitary theory $n=2N+1$. Write $D$ for whichever baryon is being paired with its dual. The calculations use only the chosen halves of the hypermultiplets on one side and their conjugate halves on the other. There are no same-side contractions. Thus multiplication of same-side operators is ordinary multiplication. At the indicated extreme charges the lowest-weight state is unique.

## Every power

Let $K_k$ be the vacuum coefficient of $D^k$ with its dual at unit propagator, keeping the chosen elementary two-point scales. With $(a)_k=a(a+1)\cdots(a+k-1)$,
$$
 \boxed{\displaystyle
 \frac{K_k}{K_1^k}
 =\prod_{i=1}^n
   \frac{((i+1)/2)_k}{((i+1)/2)^k}.}
 \tag{1}
$$
In particular the squared three-point coefficient for multiplying unit-length powers $a,b$ into their sum is
$$
 \frac{K_{a+b}}{K_a K_b}
 =\prod_{i=1}^n\frac{((i+1)/2)_{a+b}}
 {((i+1)/2)_a((i+1)/2)_b}.
$$
Both formulas are independent of the length of the chain and of elementary normalizations.

For the proof use a circular complex Gaussian on each species. This is a device for the Wick pairing, since only holomorphic to antiholomorphic contractions enter. Every elementary scale appears with the same power in numerator and denominator of (1). Below we record the shape parameters of the squared norms. A gamma variable of shape $c$ has normalized $k$th moment $(c)_k/c^k$, by integrating $x^{c-1}e^{-x}$.

For an $n$ by $n$ complex symmetric tensor with the invariant Gaussian, the squared singular values have density, up to a constant and a common change of radial scale,
$$
 \exp(-\textstyle\sum_{i=1}^n x_i)\prod_{i<j}|x_i-x_j|\prod_{i=1}^n dx_i.
$$
Indeed the off-diagonal variations under unitary congruence give the two factors $\sqrt{x_i}\pm\sqrt{x_j}$. A diagonal phase gives the radial factor $\sqrt{x_i}$ in the singular-value variable, cancelled by changing to its square. Inserting $\prod_i x_i^k$ in the Laguerre integral with Vandermonde power one gives the gamma ratio $\prod_i((i+1)/2)_k$ at this radial scale. Equivalently use the real Wishart integral for an $n$ by $n+1$ real matrix. Orthogonalizing the rows gives independent chi squares in dimensions $n+1,n,\ldots,2$. This proves (1) for the determinant.

For the other operator let $v$ be the signed-Pfaffian covector of an odd alternating matrix of size $m=2s+1$. The squared norm of $v$ has normalized moments of the product of independent gamma variables of shapes
$$
 3,5,\ldots,m .
$$
To verify this, first take the Pfaffian of an even alternating matrix of size $2s$. Rotate the part of its first row off the diagonal to the first coordinate by unitary congruence on the remaining entries. The smaller alternating matrix is independent with unchanged law, and the Pfaffian magnitude acquires the row length. Induction gives shapes $2s-1,2s-3,\ldots,1$ for the squared magnitude. Now the last component of $v$ has exactly that law in magnitude. The direction of $v$ is uniform, independent of its length by unitary invariance. The squared magnitude of a directional component has moments $(1)_k/(m)_k$. Dividing out the direction replaces the factor of shape one by the factor of shape $m$.

Each additional independent rectangular link propagates the covector, multiplying its squared norm by an independent gamma variable of shape equal to the new dimension. Thus immediately before the orthogonal last operation the shapes are $3,5,\ldots,2r-1$. The last Gaussian link takes the vector into dimension $2r+1$. Conditional on the preceding vector the baryon is its squared Hermitian length times a sum of $2r+1$ squares of independent complex Gaussian entries, up to an overall scale. The latter sum has squared-magnitude moments $4^k k!(r+1/2)_k$ at unit entry variance, by expanding $(1-4x)^{-r-1/2}$ with the two exponential factorials restored. Thus the factors in (1) come from
$$
 k!(r+1/2)_k\prod_{j=1}^{r-1}(2j+1)_{2k}.
$$
Use $(c)_{2k}=4^k(c/2)_k((c+1)/2)_k$ and cancel pure scale powers. For the odd unitary parent $v S v^{\mathsf t}$ uses a single scalar Gaussian conditional on $v$. The corresponding factors are $k!\prod_{j=1}^N(2j+1)_{2k}$. Duplication again gives (1).

## Four separate points

Write $C_{ij}$ for the scalar propagator from ket $i$ to bra $j$ after extracting each species' two-point scale, for $i,j=1,2$. Put $x=C_{12}C_{21}/(C_{11}C_{22})$. For all the baryons above the Wick answer is
$$
 \boxed{\displaystyle
 \frac{\langle D_1 D_2 \widetilde D_1\widetilde D_2\rangle}
 {K_1^2(C_{11}C_{22})^n}
 =\sum_{\substack{0\le j\le n\\\text{cross contractions}}}
 \frac{(j+1)(n+1-j)}{n+1}x^j .}
 \tag{2}
$$
At $x=1$ the value is $(n+2)(n+3)/6$, agreeing with (1). The [coefficientwise proof](FOUR.md) uses independent propagators. It does not impose Schur kinematics.

At separated Schur points these expressions give the corresponding products in the relative algebra. The lowest-weight baryons are nonzero by the positive pairings. Their charged sectors at that weight have no neighbouring states for a differential. The use of these coefficients at generic physical couplings takes the [protected product and regularity inputs](../voa/PHYSICAL.md#from-spectra-to-operator-products). Generic four-dimensional correlation functions outside the protected locus require more data.
