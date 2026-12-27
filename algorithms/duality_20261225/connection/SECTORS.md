# Which instanton sectors can start a lift?

[Charge](README.md) · [Chirality and contacts](CONTACTS.md) · [Periodic cusp without a sector expansion](../interior/CUSP.md) · [Both leading orders](../interior/POWERS.md)

Use the orientation fixed by the [microscopic unbarred Ward surface](../../instanton_current_20261220/INSERTION.md#physical-inputs-and-chirality). In the following $g=g_{\rm YM}$, $y=\operatorname{Im}\tau$, and
$$
 w=e^{2\pi\mathrm i\tau},\qquad z=e^{-2\pi\mathrm i\bar\tau}.
$$
The self-dual core has weight $w$. Treat the two variables formally, with nonnegative powers and with coefficients Laurent series in $g$ bounded below at each pair of powers, allowing a finite polynomial in $\log g$ at each coefficient. Assume the chiral variation of the full supercharge including the mark, with all contacts, in the same expansion. As in [the perturbative calculation](CONTACTS.md#the-residue-on-the-face), absorb the scalar current term by the left grade. With $B$ the scaled connection,
$$
 \mathcal D Q=Q B-B Q,\qquad
 \mathcal D=\frac{4y}{\mathrm i}\partial_\tau
     =g\partial_g+8\pi y\,w\partial_w .
 \tag{1}
$$
The derivative in $g$ holds the two symbols fixed and differentiates logarithms. In basic units $y=4\pi/g^2$, and for the indicated orthogonal defining trace $y=8\pi/g^2$. In particular $\mathcal D z=0$.

## Every positive self-dual power

Write $B^{(0)}$ for the full connection at $w=0$, including all $z$ powers. Seek an even basis change $T$ with $T|_{w=0}=1$ and
$$
 \mathcal D T=T B^{(0)}-B T .
$$
At power $w^k z^l$ with $k>0$, first use the already known smaller $w$ powers, then the smaller $z$ powers at this $k$. On the unknown matrix $X$ the operator is
$$
 X\longmapsto 8\pi k y X+g\partial_g X+
       B|_{w=z=0}X-XB|_{w=z=0}.
$$
This is invertible. The first term is a nonzero scalar times $g^{-2}$ and the remaining terms do not lower the power since the perturbative connection is regular. After multiplication by $1/(8\pi k y)$ the corrections increase it by two. The geometric inverse is finite at every coefficient. The transformed charge $T^{-1}QT$ has connection $B^{(0)}$. The same triangular calculation on its homogeneous equation forces all positive $w$ powers to vanish, **including mixed sectors**. The change of basis is the identity at $w=0$. This extends the [one-axis calculation](../../instanton_current_20261220/README.md) to the whole quadrant. It does not remove these sectors from a two-point form or from the entries of the original supercharge.

## What remains in the opposite orientation

At $w=0$ first use the ordinary perturbative frame $F$ of [the normal form](README.md). The connection now has constant term in $z$ equal to $B_0=e-(n_++n_-)/2$. Change basis temporarily by $S=g^{-B_0}$. This is a **singular** frame and is used only over Laurent coefficients. Powers differing by half an integer on different magnetic blocks can be accommodated by adjoining $g^{1/2}$. The matrix exponents of the preserved blocks are integral. The transformed connection is zero at $z=0$. The charge there is the constant matrix
$$
 C_0=\frac{1}{4\pi}
  \sum_{\substack{n\ge0\\\mathrm{ordered\ kernels}}}
  \left(-\frac{\mathrm i}{8\pi}\right)^n Q_n .
$$
Indeed a component increasing both dotted counts by $s$ and lowering $e$ by one has $(B_0)_{\rm in}-(B_0)_{\rm out}=1+s$.

Denote the transformed connection by $B_*$. Remove its remaining terms by $g\partial_g U=-B_* U$, $U|_{z=0}=1$. At each positive $z$ power integrate already known coefficients. For a term $g^m P(\ell)$ with $\ell=\log g$ and polynomial $P$ this requires solving $(m+\partial_\ell)R=P$. At $m\ne0$ use the finite inverse by descending polynomial degree. At zero integrate in $\ell$, keeping the new logarithm and fixing the integration constant to zero. Omitting the zero-power terms would make the conclusion false. This produces a charge independent of $g$, a series $C(z)$ with $C(0)=C_0$ and $C(z)^2=0$. Returning only the grading frame gives the complete form
$$
 \boxed{\displaystyle Q_{\rm new}=g^{-B_0} C(z)g^{B_0},\qquad
 (Q_{\rm new})_s=g^{1+s} C(z)_s .}                                   \tag{2}
$$
The full change relative to the original frame is $T F S U S^{-1}$. Its perturbative part is exactly $F$, and higher sectors can contain negative powers and logarithms. The remaining freedom in $C(z)$ includes constant-in-$g$ changes of frames depending on $z$.

For a product satisfying [the homotopy variation](PRODUCTS.md#differentiating-a-sphere-product) in these sectors, in the zero-connection frame its derivative is a homotopy for $C(z)$. Remove each positive $w$ term by the scalar inverse of $\mathcal D$ at that power, which commutes with $C(z)$. On the remaining terms integrate in $\log g$ as above. Up to homotopy the tensor depends only on $z$, with its perturbative value the graded constant form of the marked tensor. In particular a nonzero marked zero can have a different origin from a nonzero state differential.

## Interpretation

On successive surviving charges the first new state map is an induced differential of $C(z)$. It can involve lower coefficients with intermediate solutions. A raw entry of $C(z)$ or of the original anti-instanton current by itself need not survive this test. The equation does not prohibit an arbitrary positive $z$ order. For instance between two successive grades a single arrow $g^{1+s}z^k$ of the indicated shift solves (1) with $B=B_0$ and gives a gap $2g^{2(1+s)}e^{-4\pi k y}$ for unit norms. This is an algebraic control, not a nonzero matrix element in the Yang–Mills theory.

The [analytic argument](../interior/CUSP.md) derives a quantized exponential rate from periodic uniform bounds without any instanton expansion. The [stronger comparison](../interior/POWERS.md) specifies the flags needed to extract the leading powers of $g$ as well. Neither assumes or proves that any additional gap has to occur. Positive Fourier modes in [the integrated four-point functions](../fourpoint/README.md) are a separate physical effect.
