# Moving the first column at fixed tail

[Prediction](HEIGHT_TEST.md) · [First experiment](MOVING_COLUMN_TEST.md) · [Changing complete pairs](MORE_COLUMNS_TEST.md) · [Code](height.py) · [Receipt](height.txt)

Prepend a column of height $m\ge\ell(\sigma)$ to a tail of size $d=|\sigma|$, with $m,d$ of the same parity. In this calculation only, $v=t^m$. The complete-pair subtraction in the prediction removes every dependence on an **even** initial height. If $m$ is odd, two unmatched columns give the proposed weighted two-content average. Both conclusions now follow for every tail by [the first rank coefficient](RESPONSE.md).

The proposed denominator degree equal to the number of odd columns of the tail fails. For four unmatched columns the reduced degrees are

| Tail $\sigma$ | Three unmatched contents from the tail | Degree in $v$ |
|---|---|---:|
| $(3)$ | $q,q^2,q^3$ | 2 |
| $(3,1,1)$ | $q/t^2,q^2,q^3$ | 4 |
| $(3,2,2,1,1)$ | $q/t^4,q^2/t^2,q^3$ | 6 |

In fact for an odd first column the degree is at most twice the number of runs of consecutive powers of $q$ among the fixed unmatched contents. In (12) use $x=t/v$ as the moving content. For $2l$ unmatched columns the denominator sum of weights has degree at most $4l-3$ in $x$, the numerator at most $4l-2$. Each adjacent pair $a,qa$ of fixed contents forces both sums to vanish at $ta,qa/t$ by the [pair residue](FUSION.md). For the numerator the factor $\sum_{b\in I} b$ is regular and at fusion splits into the contribution of the forced entry and the sum on the remaining list, leaving the same zeros from $H$. The roots are distinct for generic $q,t$. This leaves the stated bound after substituting $t/v$ and clearing powers. Complete pairs outside the unmatched set make no additional contribution to the reduced quotient.

## An independent moving-column computation

Write $e(z)=\prod_i(1+z X_i)$ for the elementary series and $L$ for the stable average. Put $U(f)=[T^2]B_f(T)$ and
$$
 A(z)=L(e(z))=\frac{(qz^2;t^2)_\infty}{(tz^2;t^2)_\infty}
 =\sum_{i\ge0}a_i z^{2i},\qquad
 a_i=\prod_{j=0}^{i-1}\frac{t-qt^{2j}}{1-t^{2j+2}} .
$$
The equality follows from the Gaussian mean and variance and the binomial theorem for $t^2$. For homogeneous $f$ of degree $d$,
$$
 \frac{L(e(z)f)}{A(z)},\qquad
 (1-z^2/t)\frac{U(e(z)f)}{A(z)}
$$
are polynomials of degrees at most $d,d+2$ respectively. In the first case complete the Gaussian square. Each shift of mode $j$ has degree $j$ in $z$. In the second use [the two component formula](WRAPPING.md#direct-first-wrapping-with-a-polynomial-insertion). At the fixed pair the only new factor is $(1-q^2z^2/t)/(1-z^2/t)$. At the moving pair put $b=z/\sqrt t$. The new factor is
$$
 \frac{(1+qby)(1+qb/y)}{(1+by)(1+b/y)}
 =q+(1-q)\frac{1-qb^2}{1-b^2}
 \sum_{j\in\mathbb Z}(-b)^{|j|}y^j .
$$
The remaining polynomial after translation has monomials $z^k y^\ell$ with $k+|\ell|\le d$. Multiply by $K(y^2)K(y^{-2})$ and take the constant term. In the sum over $j$, for $|j|>|\ell|$ each nonzero tail of the [Fourier series](WRAPPING.md#evaluating-2) is geometric with ratio $qb^2$. Multiplication by $1-qb^2$ leaves degree at most $|\ell|+2$. This proves the two bounds.

## Extension and inversion

The program uses [the wrapping algorithm](wrapping.py) only through size $2d+2$. For $e_h m_\sigma$ choose how many rows of each positive length to increment. Add the remaining increments in new rows. In the final exponent multiset, for each length choose which equal exponents were incremented. The product of binomial coefficients counts the resulting multiplicity. The [top Macdonald operator](COLUMNS.md#extracting-the-monic-polynomial) converts the monomial inputs to $P_\sigma$.

Write $m=2M+e$ with $e=0,1$. Divide both answers by $a_M$. A numerator term at $z^{e+2j}$ in the first polynomial uses
$$
 \frac{a_{M-j}}{a_M}=
 \prod_{i=1}^j\frac{t^2(t^{2i+e-2}-v)}{t^{2i+e+1}-qv}.
$$
For the derivative also multiply by $(t^{2j+e+1}-qv)/(v(t-q))$, since the coefficient from $A(z)/(1-z^2/t)$ differs from the one from $A(z)$ by this factor. For $j>M$ the product vanishes. All operations now take place in $\mathbb Q(q,t,v)$.

In the vertical Pieri rule on $P_\sigma$ the leading term increments every row of $\sigma$ and adds the missing ones to reach height $m$. Its coefficient is one. Every other term leaves $j>0$ old rows unincremented. After removing the first column this shortens those rows by one, with the new first height $m+j$. The products involving the new rows telescope. The program subtracts each such lower-tail value at $v t^j$, including the change of $a_M$. This triangular inversion reaches every tail of size at most eleven. The two moments and reduced responses in [the receipt](height.txt) come from exact polynomial arithmetic. [Reproduction and independent fixed heights](DETERMINANT_CHECKS.md).
