# The first wrapping determines every two-column test

[All-size evaluation](RESPONSE.md) · [Shape identities](PIERI.md) · [First calculation](columns.py) · [Second calculation](wrapping.py) · [Checks](COLUMNS.md)

## How much of the rank dependence is needed?

Use the notation of [(I)](PIERI.md). The [pole bound](../macdonald/POLES.md) and [zeros](../macdonald/ZEROS.md) apply without any pairing assumption. If $\mu$ has two odd columns, put $x=T^2$. Then
$$
 B_\mu(T)= R_\nu(x)
 \frac{B_\mu+Lx+Mx^2}{(1-(q/t)a x)(1-(q/t)b x)} .
$$
This uses even parity in $T$ and boundedness at infinity. By [Rains (7.22)](https://arxiv.org/abs/math/0112035v4), infinity gives the stable moment at $q^{-1},t^{-1}$. The monic Macdonald polynomial is invariant under simultaneous inversion by orthogonality and homogeneity of the scalar product. The stable Gaussian variance at mode $j$ scales by $(t/q)^j$ and the mean at mode $2j$ by the same factor. Thus
$$
 B_\mu(\infty)=(t/q)^{|\mu|/2}B_\mu,\qquad M=(q/t)ab B_\mu .
$$
The right side of (I) has the same constant term and limit. It suffices to check the first derivative at zero,
$$
 [T^2] B_\mu(T)=(q/t-1)B_\mu
 \left(
 \sum_{\substack{(i,j)\in\nu\\{\rm boxes}}} q^{j-1}t^{2-2i}
 + b - \frac{(t b-q a)(b-t a)}{t(1-q)(a+b)}\right).
 \tag{1}
$$
Equivalently the last two terms are $a\rho(b/a)+b\rho(a/b)$. This argument needs no division by $B_\mu$. For paired partitions omit the two extra terms.

## Direct first wrapping with a polynomial insertion

Write $s=1/t$. For an even homogeneous symmetric polynomial $f$ let $B_f(T)$ be its normalized orthogonal integral. For a pair $Y$ of numbers let $Y_j$ be its $j$th power sum and put
$$
 G_f(Y)=E_{-,\infty} f\big[p_j-s^{j/2}(1-q^j)Y_j\big].
$$
The bracket specifies a replacement for each power sum. Write $K(z)=(1-sqz)/(1-qz)$. For the connected two-dimensional orthogonal component take $Y=(y,y^{-1})$, and for the other component take $Y=(1,-1)$. Then
$$
 \begin{aligned}
 [T^2]B_f(T)={}&
 \frac{(1+t)K(1)}{2(1-s^2)}
 \operatorname{CT}_y K(y^2)K(y^{-2})\big(G_f(y,y^{-1})-B_f(0)\big)\\
 &+\frac{(1-t)K(1)^2 K(-1)}{2(1-s^2)}
 \big(G_f(1,-1)-B_f(0)\big).
 \end{aligned}
 \tag{2}
$$

To derive this, expand first in $q$ with $t$ fixed. Apply [the length formula (5)–(7)](../giant/LENGTH.md) to the scalar measure tilted to the Macdonald one, with $f$ included in the insertion. Its series in $T^2$ before normalization at each order of $q$ is entire after the scalar vacuum factor is removed as in (5). For the normalized ratio the common infinite product cancels. Indeed the length $\ell$ in the odd orthogonal row gives $(T^2 t^{2-2\lfloor\ell/2\rfloor};t^2)_\infty$, a common $(T^2t^2;t^2)_\infty$ times a polynomial. The denominator after removal starts with one. This rational expansion agrees with the virtual moment by evaluation at infinitely many physical ranks, coefficient by coefficient.

For the tilt use $g_j=\widehat g_j=-q^j/(1-q^j)$ in the [Gaussian contraction (8)](../giant/GROUPS.md). Then $R_j=1-q^j$ and $\widehat R_j=1+q^j$ there. The tilted variance is $j(1-q^j)/(1-t^j)$. In the additional polynomial, completing the square and applying the translation in (7) shifts the mean by $-s^{j/2}(1-q^j)Y_j$. In detail the moving shift from the linear Gaussian term is
$$
 \frac{R_j}{1-t^j}\big((1-s^j)Z_j-(1-t^j)g_j V_j\big)-V_j
 =-R_j(s^j Z_j+V_j),
$$
where $Z_j=z^j,\ V_j=z^{-j},\ y=\sqrt{s}\,z$. The fixed pair gives the same formula for its power sums from the changed initial mean. All odd square-root powers disappear in the expectation of an even polynomial.

The exponential in (8) is the symmetric square at weight $q$ with multiplier $1-s^j$. Its product is $K(1)K(y^2)K(y^{-2})$ or $K(1)^2K(-1)$ on the two components. Their coefficients in (6) at $k=1$ are $(1+t)/(2(1-s^2))$ and $(1-t)/(2(1-s^2))$. Finally differentiate the normalized ratio, subtracting the term from the empty insertion. This proves (2). The calculation needs no assumption of duality or of a transformation of the general elliptic integral.

## Evaluating (2)

Use the generating function $F$ in the [Ward equations](WARD.md). The stable expectation of $\prod F$ is the exponential with logarithm
$$
 \sum_{\substack{j\ge1\\\text{Gaussian modes}}}
 \left(\frac{1+q^j}{1+t^j}\ell_{2j}
       +\frac{j(1-q^j)}{2(1-t^j)}\ell_j^2\right),
 \qquad \ell_j=[z^j]\log F(z).
$$
The shift for each $y$ in $Y$ multiplies this series by $F(q\sqrt{s}\,y)/F(\sqrt{s}\,y)$. At total degree $2h$ on the pair this supplies a common $t^{-h}$. In (2) remove the empty term of the product of the two ratios. For nonnegative $j$ the Fourier coefficients are
$$
 t^2(1-q^2)[z^j]K(z)K(z^{-1})=
 \begin{cases}
 t^2(1-q^2)+(t-1)^2q^2,&j=0,\\
 (t-1)(t-q^2)q^j,&j>0 .
 \end{cases}
$$
Negative orders give the same coefficients. The fixed pair instead supplies the sign of the exponent on its second member. These are precisely the operations in [wrapping.py](wrapping.py). For a monomial shape of size $2m$ the code clears $\prod_{i=1}^m(1-t^{2i})$ in the stable moment and an additional $t^{m+1}$ in the derivative.
