# Small superconformal currents on the ordered Cartan

[Free fields](LOCAL.md) · [Global extension](GLOBAL.md) · [Schur algebra](README.md)

Use [He](https://arxiv.org/abs/2610.24594v1), (2.5)–(2.8). Write $U_{(n)}V$ for the coefficient of $(z-w)^{-n-1}$ in the product in that order. Colons on a pair denote $U_{(-1)}V$. In the original theory take the flavour currents and the four odd currents
$$
\begin{aligned}
 e&=\tfrac12\kappa(X,X),& H&=-\kappa(X,Y),& f&=-\tfrac12\kappa(Y,Y),\\
 G_X&=\kappa(X,b),& G_Y&=\kappa(Y,b),\\
 \bar G_X&=\kappa(X,p),& \bar G_Y&=\kappa(Y,p).
\end{aligned}
$$
The bars distinguish the two ghost families. The fields are relative cycles by the same contractions as for the unitary algebra. The stress tensor is $T=\kappa(X,\partial Y)/2-\kappa(\partial X,Y)/2-\kappa(b,p)$. In particular
$$
 f=-\tfrac12(G_Y)_{(1)}\bar G_Y,\quad H=e_{(0)}f,\quad
 T=-(G_X)_{(0)}\bar G_Y-\tfrac12\partial H.
$$
The first identity uses the double fermion pole. The last uses the matter simple pole and the first Taylor coefficient of the double pole.

In the [localized fields](LOCAL.md#the-momentum-correction) a Cartan letter without a test subscript denotes the vector paired with the test by $\kappa$. Use the same convention for $A$. Then
$$
\begin{aligned}
 e&=\tfrac12\kappa(x,x),&
 G_X&=\kappa(x,B),& \bar G_X&=\kappa(x,C),\\
 G_Y&=:\kappa(y,B):+\tfrac12\partial\kappa(A,B),&
 \bar G_Y&=:\kappa(y,C):+\tfrac12\partial\kappa(A,C).
\end{aligned}
$$

## Fixing the derivative

The possible terms for $G_Y$ are severely limited by its ghost number $-1$ and degree $h-m_f=2$, where $h$ is conformal weight and $m_f$ flavour weight. The simple pole on $x_u$ is $-B_u$. Hence the part with a momentum is precisely $:\kappa(y,B):$. All remaining monomials have one $\partial B$, or one $B$ and one $\partial x$, with rational undifferentiated scalar coefficients. There is no three-fermion term in degree two.

In the original variables the product $G_Y(z) C_u(w)$ has third and second pole coefficients
$$
 -A_u,\qquad P_u .
$$
Indeed contracting $b$ against $p$ gives the double pole. Contracting the remaining $Y$ against $h_u$ adds the negative divergence of $h_u$ to the third pole. Use simultaneous ordering, so this divergence is at $w$. In the free algebra a term $\kappa(U,\partial B)$ gives $-2\kappa(U,u)$ in the third pole and $-2\kappa(\partial U,u)$ in the second. Thus $U=A/2$. The momentum term gives $y_u$ to the second pole. Its remaining deficit is
$$
 P_u-y_u+\partial A_u=\tfrac12\partial A_u .
$$
This fixes the last term $\kappa(\partial A,B)/2$. For $\bar G_Y(z) B_u(w)$ both of the original coefficients reverse sign, and so do the free contractions. This proves the two formulae, without choosing a representative for the simple ghost pole.

As checks, $G_X(z)\bar G_Y(w)$ has third coefficient
$$
 \operatorname{rank}\mathfrak g+\kappa(x,A)
 =\operatorname{rank}\mathfrak g+|\Phi|=\dim\mathfrak g
$$
and second coefficient $:\kappa(x,y):+\kappa(A,\partial x)/2$. The central charge is $-3\dim\mathfrak g$. Omitting the derivative in the odd currents would instead give only the Cartan contribution to the third coefficient. The highest momentum term of $f$ is $-\kappa(y,y)/2$. Every other term has at most one momentum. Any term containing a momentum other than the quadratic one has no fermions, by degree and ghost number.

## Comparison

The only root data entering these currents are $A_u$. Replacing any root by a nonzero multiple leaves its contribution unchanged. With the defining trace forms, the two signed Cartans have the same form, namely twice the ordinary coordinate form on the plane eigenvalues. The roots $\pm x_i$ and $\pm2x_i$ give identical contributions, and the mixed roots coincide. Here $i$ labels one of the $r$ planes. The powers $\operatorname{Tr}X^{2k}$ restrict to
$$
 2\sum_{\substack{i=1,\ldots,r\\\text{planes}}}x_i^{2k}
$$
in both groups. The fixed zero eigenvalue of the odd orthogonal matrix contributes zero. The same argument applies under an isometry of reflection arrangements, using pullback of Cartan polynomials. No duality statement was used to obtain the currents.
