# Electric and magnetic Schur indices with two lines

[Question](../SCHUR_TEST.md) · [Trace and contours](TRACE.md) · [Uniqueness](UNIQUE.md) · [Independent computations](CHECKS.md) · [Sphere observable](../defect/README.md) · [Single adjoint line and the transverse derivative](winding/README.md)

In four-dimensional $\mathcal N=4$ super Yang–Mills, take the Schur grading $s$ and the flavour fugacity $x$. Put $q=s^2,\ u=sx,\ v=s/x$. For $0<|s|<1,\ |s|<|x|<|s|^{-1}$ the **unnormalized** Wilson and magnetic line integrals of [Hatsuda, Lin and Okazaki](https://arxiv.org/abs/2502.18110), equations (3.6), (3.9), (4.133)–(4.134) and (5.53)–(5.54), satisfy
$$
 \left\langle W_\lambda W_{\bar\lambda}\right\rangle^{{}^LG}
 =
 \left\langle T_B T_{-B}\right\rangle^G .
 \tag{1}
$$
Here $B$ is a minuscule cocharacter of the compact gauge group $G$, so each root evaluates on it to $0,\pm1$. It labels the electric highest weight $\lambda$ of the Langlands dual group ${}^LG$. The second electric line is in the conjugate representation. The magnetic line lattice must admit the pure magnetic charges shown. Take the dominant representative of each Weyl orbit.

| Magnetic theory | Charge | Dual electric representation |
|---|---|---|
| $SO(2r+1)_+$ | $(1,0,\ldots,0)$ | Defining of $USp(2r)$ |
| $USp(2r)/\{\pm1\}$ | $(1/2,\ldots,1/2)$ | Spinor of $\operatorname{Spin}(2r+1)$ |
| $PSU(N)$ | Fundamental coweight at node $k$ | $\bigwedge^k$ of the defining $SU(N)$, $1\le k<N$ |
| Adjoint form of $D_r$ | Any minuscule node | Vector or chiral spinor |
| Adjoint form of $E_6,E_7$ | Any minuscule node | $27,\overline{27}$ or $56$ |

The result holds at every rank in these families. It also holds coefficient by coefficient in $s$ with Laurent polynomial coefficients in $x$. There is no screening to a smaller orbit in (1). The trace argument below also computes products in a specified difference-operator algebra. A general identification of its elements with ultraviolet non-minuscule defects requires additional physics.

[Huang, Ren and Wang](https://arxiv.org/abs/2611.34487), theorem 3.1, prove the all-rank flavoured **vacuum** identity for $B_r,C_r$. Their section 6 proposes the defining-line comparison. We use their vacuum theorem only to restore the common overall factor after proving a normalized trace identity. Schur line indices count signed protected junction states. The variable $q$ grades states and is independent of the Yang–Mills coupling.

## The two integrals

Use $(a;q)_\infty=\prod_{j\ge0}(1-aq^j)$ and the single-root weight
$$
 W_{s,x}(Z)=\frac{(Z;q)_\infty(qZ;q)_\infty}
 {(uZ;q)_\infty(vZ;q)_\infty}.
$$
For roots $\Phi$ of rank $r$ set $\Delta_\Phi(z)=\prod_{\alpha\in\Phi}W_{s,x}(z^\alpha)$, where $z^\alpha$ is the character evaluated on the maximal torus. Its measure $dz$ has total mass one. The Cartan factor and Weyl group are
$$
 C=\left[\frac{(q;q)_\infty^2}{(u;q)_\infty(v;q)_\infty}\right]^r,\qquad W_0=W(\Phi).
$$
Let $W_{0,B}$ be the stabilizer of $B$. The two sides of (1), with $\Phi^\vee$ the coroot system, are respectively
$$
 \frac{C}{|W_0|}\int \Delta_{\Phi^\vee}(z)\,
           \chi_\lambda(z)\chi_\lambda(z^{-1})\,dz,\qquad
 \frac{C}{|W_{0,B}|}\int
   \prod_{\alpha\in\Phi}W_{s,x}\big(s^{|\alpha(B)|}z^\alpha\big)\,dz .
 \tag{2}
$$
The second expression already uses one representative of the flux orbit. There is no further multiplicity. The torus integral of a centre-neutral function is unchanged on passing to a finite cover.

## Why the magnetic shift appears

A spherical double affine Hecke algebra element acts by a finite sum of shifts $U_\nu f(z)=f(q^\nu z)$ with $(q^\nu z)^\alpha=q^{\alpha(\nu)}z^\alpha$. Write $[0]$ for the coefficient of the zero shift. The [contour argument](TRACE.md) proves that
$$
 \frac{\int\Delta_\Phi(z)\,[0]A(z)\,dz}{\int\Delta_\Phi(z)\,dz}
 \tag{3}
$$
is a trace. The [uniqueness argument](UNIQUE.md) proves that the standard antiisomorphism interchanging characters and commuting difference operators carries (3) to the corresponding normalized trace on the dual root datum. No electromagnetic duality assumption enters this step.

For a minuscule weight all multiplicities are one on one orbit. Thus the dual of the electric product acts by $D_B D_{-B}$, with the order immaterial. For $\nu\in W_0 B$ choose the positive active roots by $\alpha(\nu)=1$. The minuscule Macdonald formula, [Stokman](https://arxiv.org/abs/1111.6112), corollary 3.18(i), gives
$$
 D_B=\sum_{\substack{\nu\in W_0 B\\\text{distinct weights}}}
 \left[\prod_{\alpha(\nu)=1}
 u^{-1/2}\frac{1-u z^\alpha}{1-z^\alpha}\right] U_\nu .
$$
We label $D_B$ by the **shifts** in this formula. Stokman's translation by $\xi$ acts on functions by $U_{-\xi}$, so this is the operator for the orbit of $-B$ in his $Y$ variables. Reversing every charge only exchanges the two factors in the product.

Only shifts $\nu,-\nu$ can return to zero. For $Z=z^\alpha$ their factor is
$$
 u^{-1}\frac{1-u Z}{1-Z}
 \frac{1-u/(qZ)}{1-1/(qZ)}
 =
 \frac{(1-u Z)(1-v Z)}{(1-Z)(1-q Z)}
 =\frac{W_{s,x}(qZ)}{W_{s,x}(Z)} .
 \tag{4}
$$
The trace thus replaces $W_{s,x}(Z)W_{s,x}(Z^{-1})$ by $W_{s,x}(qZ)W_{s,x}(Z^{-1})$. For positive real $q,u,v$ move the torus to $z=q^{-\nu/2}z'$. On the entire path both arguments have modulus at most one. The resulting pair is
$$
 W_{s,x}(s(z')^\alpha)W_{s,x}(s(z')^{-\alpha}) .
$$
Inactive roots stay fixed. All shifts in the orbit give equal integrals, and $|W_0 B|/|W_0|=1/|W_{0,B}|$. This recovers the magnetic integrand, including its normalization relative to the vacuum. The two vacuum indices agree by the cited theorem for the signed pair and by the same root integral in the simply laced cases. This gives (1). Holomorphy in $u,v$ on their punctured unit disks, with the consistent square root $s$, or directly in $s,x$, extends the identity to the stated chamber. Expanding (2) at $s=0$ gives the coefficient identity.

## Concrete distinction between the two line tests

At rank four the defining-line magnetic centralizer has seven charged positive roots, while the spinor-line centralizer has ten. In (2) the two experiments have different answers. The coefficient of $s^{18}x^0$ is $6034$ for the first pair and $1969$ for the second pair. The [full flavour calculation](lines.txt) checks both electric answers against separate magnetic integrals.
