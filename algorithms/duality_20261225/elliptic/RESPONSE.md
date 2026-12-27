# Every power of the first scalar and one of the second

[Mixed index](README.md) · [Finite tests](COLUMNS.md) · [Auxiliary variables](AUXILIARY.md) · [First wrapping](WRAPPING.md)

For the balanced $\mathcal N=4$ index with independent $q,t,u$,
$$
 \boxed{\displaystyle
 [v]\left(I_{SO(2N+1)}-I_{USp(2N)}\right)\big|_{p=tuv/q}=0
 \quad\text{for every }N.}
$$
This is a series identity to **all orders in $u$**. It includes the normalization of the gauge integrals. We prove the stronger first rank coefficient below. The rank variable $T=t^N$ is independent of the charge variable $v$.

## First rank coefficient at every even size

For an even partition size use $h_i=\lambda'_i$, the column heights. The unmatched contents are
$$
 C=\{q^{i-1}t^{1-h_i}:h_i\ \mathrm{odd}\}.
$$
Use the equal-splitting average with [weights $W$](DET_TEST.md), as in [equation (9)](AUXILIARY.md#two-evaluations). Then the normalized odd orthogonal moment satisfies
$$
 \boxed{\displaystyle
 \frac{[T^2]B_\lambda(T)}{q/t-1}
 = B_\lambda\left(
 \sum_{i}\sum_{j=0}^{\lfloor h_i/2\rfloor-1}q^{i-1}t^{-2j}
 +\left\langle\sum_{a\in I}a\right\rangle_C\right).}
 \tag{12}
$$
The bracket term is zero on the empty list. As usual the stable factor multiplying the bracket cancels its denominator, as shown below. The first sum is over all complete pairs from the tops of the columns. No height cutoff or restriction on the number of odd columns enters (12).

For $C=\{a,b\}$ the weights normalized to have sum one are
$$
 \rho(b/a)=\frac{(b-(q/t)a)(b-ta)}{(1-q)(b^2-a^2)},\qquad \rho(a/b).
$$
Thus (12) gives precisely [(1) in the wrapping argument](WRAPPING.md), which proves [(I) at all sizes](PIERI.md#the-two-identities) by rational interpolation in $T^2$. The [Macdonald commutator](COMMUTATOR.md) now gives (II) at all sizes. The [two ordered Pieri paths](PIERI.md#collecting-the-same-paired-partition) therefore give equal adjoint insertions at every $u$ degree. The derivative on the balanced locus multiplies this insertion by $(1-t)(1-u)(1-tu/q)/(1-q)$ on both sides, and the vacuum factor agrees by [the Macdonald identity](../macdonald/README.md). This proves the claimed index statement, including the exchanged statement by $u\leftrightarrow v$.

## Identifying the two components

Use $s=1/t,\ r=q/t,\ D=1-q,\ h=1+s-1/q-r$ and the even padded width $d$ of [the auxiliary calculation](AUXILIARY.md). Write $G_f(y)=G_f(y,y^{-1})$ for the translated Gaussian of [the first wrapping](WRAPPING.md#direct-first-wrapping-with-a-polynomial-insertion). For the fixed pair keep both arguments explicit. Define
$$
 K(v)=\frac{1-rv}{1-qv},\qquad
 M(f)=\operatorname{CT}_y K(y^2)K(y^{-2})G_f(y).
$$
Take the constant term by expanding in $q$ or on the unit circle for $|q|<1$. The three functionals of (10) are
$$
\begin{aligned}
 q^d F(f)&=\frac{1-r^2}{1+s}G_f(1,-1),\\
 q^d S(f)&=\operatorname{CT}_y
 B(y) G_f(y),\\
 q^d O(f)&=-\operatorname{CT}_y \frac{B(y)}{y+y^{-1}}G_f(y),\\
 B(y)&=\frac{q(q-1)(q-t)}{2t}
 \frac{(y+y^{-1})^2}{(1-q y^2)(1-q y^{-2})}.
\end{aligned}
\tag{13}
$$
There is no pole at $y+y^{-1}=0$ in the odd row. The initial values follow from $G_1=1$ and
$$
 \operatorname{CT}_y\frac{(y+y^{-1})^2}{(1-q y^2)(1-q y^{-2})}
 =\frac{2(1+q)}{1-q^2}.
$$

To verify (10), put $w=\sqrt t z$, $P(y)=(1-swy)/(1-wy)$ and $\kappa=P(y)P(1/y)$. In the translated Gaussian, insertion of $g(z)$ gives
$$
 G_{g(z)f}(y)= A(z)\kappa G_{g^\perp(z)f}(y),
 \qquad A(z)=\frac{(tz^2;q)_\infty}{(z^2;q)_\infty}.
$$
Indeed each shifted power sum contributes the exponential of $-(1-t^j)(zy/\sqrt t)^j/j$ for each entry $y$ of the pair. The fixed pair gives $P(1)P(-1)=(1-s^2w^2)/(1-w^2)$, as required. For the middle line of (10) use
$$
 (1+w^2)\kappa-(1+s^2w^2)=(y+y^{-1})w(\kappa-s).
$$
By [the integrated Macdonald current](COMMUTATOR.md#integrating-the-two-modes), $N^+,N^-,N^{\rm in}$ in (10) are the constant terms of the common factor
$$
 A(z) K(y^2) G_{g^\perp(z)f}(y)
$$
times $\kappa,1,P(y)$, respectively. For the last one, move $g^\perp(z)$ through the exponential of $\eta(\sqrt t y)$. Its translation multiplies the exponential by $P(y)$. The remaining equation follows on averaging over $y\leftrightarrow 1/y$ from the following rational equality. Put $Y_1=y+y^{-1}$ and $R(y)=2(1-sw^2)P(y)-(1-w^2)\kappa-(1-s^2w^2)$. Then
$$
 B(y)w(\kappa-s)(Y_1-4/Y_1)
 =-\frac{hq}{2(1-s)}
 \left[K(y^2)R(y)+K(y^{-2})R(1/y)\right].
$$
For instance after division by $w(\kappa-s)$ each side is
$$
 \frac{q(q-1)(q-t)Y_1(Y_1^2-4)}
 {2t(1-qy^2)(1-qy^{-2})}.
$$
Uniqueness in (10) proves (13). Finally the partial fraction identity
$$
 B(y)=\frac{1-q^2}{1-s}K(y^2)K(y^{-2})
 +\frac{(q-1)(q+t)}{t-1}\frac{K(y^2)+K(y^{-2})}{2}
$$
gives
$$
 q^d S=\frac{1-q^2}{1-s}M+\frac{(q-1)(q+t)}{t-1} L\eta_0 .
 \tag{14}
$$

## Cancellation of the even-column term

The coefficients multiplying $M$ and $G(1,-1)$ in [the first wrapping (2)](WRAPPING.md) are
$$
 c_M=\frac{(1+t)K(1)}{2(1-s^2)},\qquad
 c_F=\frac{(1-t)K(1)^2K(-1)}{2(1-s^2)} .
$$
After (13)–(14) the two coefficients of $q^d S$ and $q^d F$ obey
$$
 c_M\frac{1-s}{1-q^2}
 =-c_F\frac{1+s}{1-r^2}
 =\frac{t-q}{2(1-q)^2(1+q)} .
$$
Consequently the contribution of $E_X$ cancels. Write $X,Y,x_*,y_*$ as in [the auxiliary formula](AUXILIARY.md#functionals-at-fixed-width). With $W_0=\sum_{i=1}^d q^{i-d}$, the eigenvalue $q^d+Dq^{d-1}(x_*+y_*)$ and subtraction at the vacuum give the following identity of values on $P_\lambda$.
$$
 \frac{[T^2]B_\lambda(T)}{r-1}
 =q^{d-1}\left[
 \left(\frac{t^2(W_0-x_*)}{t^2-1}
 -\frac{t(q+t^2)y_*}{(q+1)(t^2-1)}\right) B_\lambda
 -\frac{qt}{D^2(q+1)} E_Y(P_\lambda)\right].
$$
Use [the explicit evaluation (9)](AUXILIARY.md#two-evaluations) to rewrite the right side as
$$
 q^{d-1} B_\lambda
 \left(\frac{t^2}{t^2-1}(W_0-x_*-t y_*)
          +t\left\langle\sum_{b\in J} b^{-1}\right\rangle_Y\right).
$$
The first term sums the geometric progressions of the complete pairs. For the second, $C=q^{d-1}t/Y$ entry by entry. Inversion interchanges the halves of the splitting. More explicitly, for $2m$ entries
$$
 W(I^{-1},J^{-1})=W(J,I)\prod_{a\in I\sqcup J}a^{-(4m-3)} .
$$
This follows by transposing the determinant and reversing each cross factor. Common scaling also has splitting-independent degree. Thus the second term is the one in (12), with the denominator cancelled by $\Phi_0(Y)$ in [the stable moment](STABLE.md). This completes the proof.

This calculation concerns a signed trace. It imposes no pairing of individual bosons and fermions and uses no instanton matrix element of the local supercharge.
