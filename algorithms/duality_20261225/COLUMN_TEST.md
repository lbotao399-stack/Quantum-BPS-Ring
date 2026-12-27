# Test of the two odd columns

[First normal coefficient](ELLIPTIC_TEST.md) · [Paired moment](macdonald/ZEROS.md) · [General Ward equations](elliptic/WARD.md)

Let $B_\lambda(T)$ be the odd orthogonal average of the monic Macdonald polynomial on the full defining alphabet as in (6)–(7). For $x=T^2$ write $R_\nu(x)$ for the right side of (7) divided formally by the stable factor, i.e. the product alone. Set $\alpha=(\lambda_1,\lambda_3,\ldots)$ and $\nu=(\lambda_2,\lambda_4,\ldots)$. Each odd column of $\lambda$ gives one box $(i,j)$ of $\alpha/\nu$ of content $q^{j-1}t^{2-2i}$.

For two such boxes with contents $a,b$ test
$$
 B_\lambda(T)=B_\lambda(0)R_\nu(x)
 \left(\rho(b/a)\frac{1-a x}{1-(q/t)a x}
 +\rho(a/b)\frac{1-b x}{1-(q/t)b x}\right),
 \qquad
 \rho(y)=\frac{(y-q/t)(y-t)}{(1-q)(y^2-1)} .
$$
The [pole bound](macdonald/POLES.md), zeros (6) and inversion (7.22) of [Rains](https://arxiv.org/abs/math/0112035v4) leave just one undetermined coefficient after clearing the two remaining factors. The two terms above predict that coefficient.

Multiplication by the exterior square at the orthogonal end introduces at most two odd columns by the vertical Pieri rule. If the two added boxes have distinct rows, the proposed terms assign their contribution to the two adjacent paired partitions. Test whether every resulting paired coefficient agrees with the symplectic adjoint insertion separately.

The original data used to choose this formula were finite root products with $t=q^k$ and small shapes. An exploratory regrouping used $q=2/3,\ t=2/7$ through paired size six. These steps are discovery, not verification. Test with independent parameters and seek a proof.
