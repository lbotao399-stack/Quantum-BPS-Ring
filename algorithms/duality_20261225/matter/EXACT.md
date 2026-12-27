# The whole projected determinant kernel

[Forecast](NORM_TEST.md) · [Products and charges](TOWER.md) · [Independent positivity argument](PAIRING.md) · [Numerical coefficients](norms.txt)

With the same $a,b$, put $p=a+b$. For point lists $z,w$ of equal length define $C_{ij}=(1-z_i w_j)^{-1}$ and let $C^{\circ d}$ mean entrywise power $d$. Use $\Delta(z)=\prod_{i<j}(z_i-z_j)$. After summing the two families in (1) of [the pairing calculation](PAIRING.md) with the respective divisors $D_S(z),D_T(w)$, **before** setting the points to zero, their kernel equals
$$
 \boxed{\displaystyle
 \binom pa (N!)^p
 \frac{\det C^{\circ(N+1)}}{\Delta(z)\Delta(w)}
 \prod_{i,j=1}^{p}(1-z_i w_j)^{1/2}.}
 \tag{1}
$$
The square roots are expanded with constant one. In particular the dependence on the split between the two charges is entirely the binomial factor.

## One species

First take $d$ determinants of the **same** species on each side. Only opposite sides contract, with covariance $C_{ij}$ and the ordinary identity on matrix entries after the choice of dual signs. The Wick value is
$$
 \mathbb E\,|\det Z|^{2N}
     =(N!)^d\frac{\det C^{\circ(N+1)}}{\det C},
 \tag{2}
$$
where $Z$ is a $d$ by $d$ matrix of independent centred complex Gaussian entries with variances $C_{ij}$. We first prove this on a real open set with positive variances.

To see the first equality, use independent Grassmann pairs for each ket and bra determinant. A ket matrix entry couples to $\bar\eta_\alpha\eta_\beta$ and its paired bra entry to $\bar\chi_\beta\chi_\alpha$ with colour positions $\alpha,\beta=1,\ldots,N$. The bar here distinguishes independent Grassmann sources. Reorder their product to $-(\bar\eta_\alpha\chi_\alpha)(\bar\chi_\beta\eta_\beta)$. Thus Wick averaging is reproduced by coupling the two bilinears to $Z_{ij}$ and $-\overline{Z_{ij}}$ respectively and integrating over $Z$. Integration in the opposite order gives the determinant of the block matrix
$$
 \begin{pmatrix}0&Z\\-Z^\dagger&0\end{pmatrix}
$$
once per colour, proving the assertion. This argument uses covariance between the original two sides only. There is no requirement that their point lists agree.

For the second equality first take variances $(x_i-y_j)^{-1}$ with all $x_i>y_j$ and distinct spectra. In the ratio of matrix integrals use the weight
$$
 \exp\!\big(-\operatorname{Tr}(x Z Z^\dagger)+
                    \operatorname{Tr}(y Z^\dagger Z)\big),
$$
where $x,y$ now denote diagonal matrices. Use the squared singular values $s_i$ of $Z$. Their Jacobian is $\Delta(s)^2$ up to a constant. The two Harish-Chandra–Itzykson–Zuber unitary integrals cancel this Vandermonde and leave, up to factors independent of $N$,
$$
 \det(e^{-x_i s_j})\det(e^{y_i s_j})\prod_{j=1}^d s_j^N .
$$
Expanding both determinants and integrating each $s_j$ from zero to infinity gives $d!\det(N!/(x_i-y_j)^{N+1})$. Divide by the same calculation at exponent zero. Substituting $x_i=1/z_i,\ y_j=w_j$ multiplies the desired covariance by a row factor $z_i$. The two sides are homogeneous of degree $N$ in each row of variances, so this factor cancels. Rational continuation gives (2) and the required Taylor identities.

## Opposite charges

Apply (2) to the two point submatrices with indices $S,T$ and $S^c,T^c$. For any equal-size pair of sublists the Cauchy determinant is the two sublist Vandermondes times the product of the entries of that submatrix. The two denominators therefore give reciprocal propagators on pairs of equal sign. The oscillator projection multiplies these by
$$
 \prod_{i,j} C_{ij}^{\sigma_i\sigma'_j/2}.
$$
At equal signs the result is $C_{ij}^{-1/2}$. At opposite signs it is the same. Thus this whole product is independent of the choices of subsets. In the remaining denominator the sublist Vandermondes times $D_S$ give the full Vandermonde times the sign of the permutation listing $S$ first in increasing order, followed by its complement in increasing order. Similarly for $T$. For each $S$ sum over $T$. Laplace expansion gives exactly the determinant of $C^{\circ(N+1)}$. There are $\binom pa$ choices of $S$, proving (1).

## All two-point coefficients

The lowest alternant in the determinant in (1) uses powers $0,\ldots,p-1$ of the two lists once each. The expansion of $(1-z_iw_j)^{-N-1}$ then gives
$$
 \boxed{\displaystyle
 K_{a,b}=\binom{p}{a}(N!)^p\prod_{j=0}^{p-1}\binom{N+j}{j}
 =\binom{a+b}{a}\prod_{j=0}^{N-1}\frac{(a+b+j)!}{j!}.}
$$
At $N=3$ the independently computed $K_{3,3},K_{4,2}$ are $1\,463\,132\,160\,000$ and $1\,097\,349\,120\,000$. Before projection their values are $315\,917\,107\,200$ and $268\,887\,859\,200$. The normalized equality (1) concerns the divided products after projection and does not follow just from equality of weights.
