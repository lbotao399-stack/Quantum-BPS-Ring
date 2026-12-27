# The sign and order of the first stress correction

[Dimension-four spectrum](SINGLET.md) · [Smooth cone calculation](CONE.md) · [Original residues](CLASSICAL.md) · [Exact checks](saturation/classical.txt)

Write $y=\pi\operatorname{Im}\tau$. This section gives an elementary sign proof for the first term of $\tfrac14\Delta_\tau\partial_m^2\log Z$ after removing the charge-one exponential. The weak coefficient at power zero comes from the coefficient of $1/y$ in the averaged mass derivative. This follows by differentiating the exponential as well.

## Unitary

Set $P(z)=\prod_{i=1}^N(z-\mathrm i a_i)$ with traceless real eigenvalues. Write $s$ for their sum of squares. The [one-box response](CLASSICAL.md#unitary-and-symplectic-families) is four times the sum of residues at the roots of $P(z)$ of
$$
 \frac{P(z-1)^2}{P(z)P(z-2)}\,dz .
$$
To second order $P(z)=z^N+s z^{N-2}/2+\cdots$. Enclose all roots by a fixed small circle and expand there, then set $t=(1-z)^2$ with the branch at $z=0$. The differential multiplying $s$ becomes
$$
 -2\frac{t^{N-3/2}(1-3t)}{(t-1)^{N+2}}\,dt .
$$
Since $\langle s\rangle=(N^2-1)/(4y)$, the constant coefficient is
$$
 \frac{N^2-1}{4}\left(4\binom{N-3/2}{N+1}
           +6\binom{N-3/2}{N}\right)
 =-\frac{3(2N-2)!}{4^N(N-1)!(N-2)!},\qquad N\ge3 .
$$

## Orthogonal

For $SO(M)$, let $s$ now be the sum of squares of the independent real eigenvalue coordinates, with long roots $\pm e_i\pm e_j$. Thus $P(z)=z^M+s z^{M-2}+\cdots$ in [the orthogonal measure](CLASSICAL.md). The Gaussian average is $M(M-1)/(8y)$. Before the common factor $-2$ the term multiplying $s$ in the contour is
$$
 \frac{32z^{2M}(1-3z^2)\,dz}{(4z^2-1)^2(z^2-1)^{M+1}} .
$$
Take the moving poles together at $+1$ and retain the negative fixed pole $-1/2$. With $t=z^2$ use the positive square root to define the residues $a_M,b_M$ at $1,1/4$ respectively of
$$
 \frac{16t^{M-1/2}(1-3t)\,dt}{(4t-1)^2(t-1)^{M+1}}.
$$
The negative choice at the fixed pole gives the required coefficient
$$
      -\frac{M(M-1)}4(a_M-b_M).
$$
At the moving point put $x=(t-1)/t$. Direct calculation gives
$$
 a_M=[x^M]\frac{-16(2+x)\sqrt{1-x}}{(3+x)^2},
 \qquad b_M=(-1)^{M+1}\frac{32M-76}{3^{M+2}}.
$$
Move the coefficient contour to the cut, adding the fixed residue on the same branch. Then
$$
 a_M+b_M=\frac{16}{\pi}
    \int_1^\infty\frac{(2+x)\sqrt{x-1}}{(3+x)^2x^{M+1}}\,dx>0 .
$$
For even $M\ge6$ this proves positivity of $a_M-b_M$. For odd $M$ the positive moments on the right have increasing successive ratios with step two by Cauchy–Schwarz. The ratio at seven to five is $4165/6912$, strictly above $148/(84\cdot9)$ for the fixed residues, whose ratios decrease. At five $a_5=b_5$. Thus $a_M-b_M>0$ for every odd $M\ge7$. The zero at five agrees with the symplectic result at rank two.

## Symplectic and exceptional

In $USp(2r)$ the first power is $y^{1-r}$, with coefficient
$$
 -\frac{r(2r+1)}8\,\frac{(2r-1)!}{16^{r-1}(r-1)!}.
$$
It is found **twice**, from [the eight-mode term](SEPARATED.md) and from [localization](CLASSICAL.md). For exceptional types [the ordinary Chern numbers](cone.txt) give positive constant coefficients for $G_2,F_4$ and negative ones for $E_6,E_7,E_8$ by the [curvature identity](CONE.md). No sign choice is made separately for an exceptional group.
