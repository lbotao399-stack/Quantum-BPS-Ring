# An independent check of the lowering current

[Cartan currents](CURRENTS.md) · [Extension criterion](INTEGRABLE.md) · [Contractions](CHECKS.md)

Use simultaneous Wick ordering in the free frame. Let $A$ denote the gradient of the logarithm of the discriminant $D$ in the Cartan form, and $D A$ its ordinary derivative, symmetric after pairing by the form. Write $D A(B,C)=\kappa(D_B A,C)$ in that order of fermions. The current is
$$
 -2f=\kappa(y,y)+\kappa(A,\partial y)-D A(B,C).
$$
Here $\partial$ differentiates in the insertion coordinate. For a derivation put $U=\kappa(y,B), V=\kappa(y,C), L=\kappa(A,B), M=\kappa(A,C)$. The second pole in $(U+\partial L/2)(z)(V+\partial M/2)(w)$ is
$$
 U_{(1)}V+\tfrac12\big(\partial(U_{(1)} M)+U_{(0)}M-L_{(0)}V\big)
                 -\tfrac14\partial(L_{(0)}M).
$$
The separate contractions give
$$
\begin{aligned}
 U_{(1)}V&=\kappa(y,y),& U_{(1)}M&=\kappa(y,A),\\
 U_{(0)}M&=\kappa(\partial y,A)-D A(B,C),&
 L_{(0)}M&=\kappa(\partial A,A),\\
 L_{(0)}V&=\kappa(\partial A,y)+D A(B,C)+\tfrac12\partial^2\operatorname{div} A .
\end{aligned}
$$
The last term is the second Taylor coefficient of the moving numerator in the triple contraction pole. The sum leaves a scalar correction
$$
 -\tfrac14\partial^2\big(\operatorname{div} A+\kappa(A,A)/2\big)=0.
$$
Indeed a product of the positive roots is harmonic. Its Laplacian is alternating of strictly lower degree, hence divisible by that product and zero. Taking its logarithmic derivative gives the identity since its square is a constant times $D$.

Let $\Delta_{\mathfrak h}$ and $\Delta_{\mathfrak g}$ denote the flat Laplacians of the respective bilinear forms. Acting on a scalar polynomial $P$ and using $y(z)x(w)$ with negative sign gives
$$
 -2 f_{(1)} P=\Delta_{\mathfrak h} P + D_A P .
$$
In the ambient free variables the same operation is $\Delta_{\mathfrak g}$. Test the identity at the two ends without diagonalizing any momentum.

Take matrix size $N$ and $\epsilon=1$ for orthogonal, $-1$ for symplectic. Write $P_j=\operatorname{Tr}X^j$, including $P_0=N$. Applying the [matrix projector](PENTAD.md#two-matrix-projectors) across the two differentiated slots gives
$$
 \Delta_{\mathfrak g}P_{2m}
 =m\left(\sum_{\substack{j=0,\ldots,2m-2\\\text{cyclic separations}}}
 P_j P_{2m-2-j}-\epsilon P_{2m-2}\right).
$$
In the reversed contraction the sum of the signs $(-1)^j$ is one. At $m=1$ this yields $N(N-\epsilon)$. At $m>1$ the two end terms combine with the reversal to give coefficient $2N-\epsilon=4r+1$ on $P_{2m-2}$ inside the parentheses for both groups.

For a direct Cartan evaluation put $S_j=\sum_{\substack{i=1,\ldots,r\\\text{planes}}}x_i^{2j}$, including $S_0=r$. The metric in these coordinates is twice the coordinate form. The derivative of $\log D$ in the $i$th plane direction is
$$
 \frac{2}{x_i}+4x_i
 \sum_{\substack{j\ne i\\\text{other planes}}}\frac{1}{x_i^2-x_j^2}.
$$
Thus for $m\ge1$,
$$
\begin{aligned}
 (\Delta_{\mathfrak h}+D_A)2S_m
 &=2m(2m+1)S_{m-1}
   +8m\sum_{\substack{i<j\\\text{plane pairs}}}
          \frac{x_i^{2m}-x_j^{2m}}{x_i^2-x_j^2}\\
 &=2mS_{m-1}
   +4m\sum_{\substack{j=0,\ldots,m-1\\\text{powers in the divided difference}}}
          S_jS_{m-1-j}.
\end{aligned}
$$
This is the ambient answer in both cases, including $m=1$. On products the cross terms agree because gradients of scalar invariants at a regular diagonal point lie in the Cartan. Hence the check covers every invariant polynomial of one scalar at every signed rank.
