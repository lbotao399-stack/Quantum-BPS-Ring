# Why the Schur integral is cyclic

[Line integrals](README.md) · [Why duality preserves the trace](UNIQUE.md)

## Algebra and signs

Use the **untwisted** double affine Hecke algebra in [Stokman, Macdonald–Koornwinder polynomials](https://arxiv.org/abs/1111.6112v2), sections 2–4. Take the character lattice $\Lambda$ and its paired cocharacter lattice $\Lambda^d$. The finite roots $\Phi$ have coroots $\Phi^\vee$. The choice $\bullet=u$ in that reference means integer affine steps for every root length. Set all multiplicity parameters equal to $\kappa=\sqrt u$, where here $u=sx$. If the lattice permits doubled affine roots, set their parameters to the same $\kappa$. In particular this specialization is preserved by lemma 2.13, including example 2.10 for $B_r,C_r$. One could also use both full weight lattices and restrict the insertions to the allowed line lattice.

For an affine root $a=\alpha+k$ write $X^a=q^k z^\alpha$. The finite Weyl group is $W_0$. A positive affine root has $k>0$ or $k=0$ with $\alpha$ positive. In the basic representation $X^\lambda$ is multiplication by $z^\lambda$, and the Hecke generator for a simple affine reflection $s_i$ at $a_i$ is
$$
 T_i=\kappa+\kappa^{-1}
       \frac{1-uX^{a_i}}{1-X^{a_i}}(s_i-1).
 \tag{5}
$$
Indeed the second factor $1+X^{a_i}$ in the numerator of Stokman's (3.10) cancels the same factor in the denominator. Length-zero elements act by the corresponding extended affine Weyl transformations.

Let $e$ be the finite Hecke idempotent for $T_i=\kappa$ at the finite nodes. Its image on Laurent polynomials consists of $W_0$-invariants, directly by (5). For any element $A$ of the corner $e H e$, restrict to invariant functions by putting each finite Weyl element on the right and then removing it, as in lemma 3.14. This is multiplicative and has the form
$$
 A=\sum_{\substack{\nu\in\Lambda^d\\\text{shift support}}}
 a_\nu(z)U_\nu,\qquad U_\nu f(z)=f(q^\nu z),\qquad
 a_{w\nu}(wz)=a_\nu(z)\quad(w\in W_0).
$$
In particular $[0]A=a_0$. In the full representation the term giving such a shift before restriction has group part $g=\tau(-\nu)w$ with $w\in W_0$. A translation $\tau(\xi)$ acts on functions by $U_{-\xi}$.

## Two divisor conditions

Work at generic parameters with $0<q<u<1$, $v=q/u$. Two properties suffice for arbitrary words in the algebra.

1. The only possible poles of $a_\nu$ are simple poles on $q^k z^\alpha=1$ for integers $k$. The zero coefficient $a_0$ is regular on $z^\alpha=1$.
2. If $m=\alpha(\nu)>0$, then $a_\nu$ vanishes on every divisor
   $$
     u q^k z^\alpha=1,\qquad 0\le k<m .
     \tag{6}
   $$

For the pole statement, (5) gives the possible divisors. To bound multiplicity, first work before restriction. The operator is a finite sum of rational coefficients times group elements and preserves **all** Laurent polynomials. At a generic point of one irreducible component of a pole divisor, a group element can have at most one other group element with the same evaluation point. Indeed a nonidentity extended affine transformation fixing the divisor pointwise must have linear part the reflection normal to it. Its translation is then unique since $q$ is not a root of unity. The two evaluation points separate to first order in a transverse coordinate.

To isolate a coincident pair, take Laurent polynomials with prescribed jets at the finitely many distinct image points, to order higher than every pole order. These exist by the Chinese remainder theorem. Prescribing value one at the pair and zero jets elsewhere bounds the sum of the two coefficients. Prescribing a local coordinate separating the two branches to first order then bounds each pole by one. At an isolated image point prescribing one there proves regularity. This argument works separately on components when a root is divisible in the character lattice. Summing over the right finite group preserves the simple bound. Along $z^\alpha=1$ a coincidence involving a finite group element can only involve another finite group element, as is also seen on the compact torus. The singular parts therefore cancel within $a_0$.

For (6), first take $\alpha>0$. The positive affine root $\beta=\alpha+k$ goes negative under $g^{-1}$, since its affine level becomes $k-m<0$. In the expansion of any word by (5), follow the subword of actual reflections and length-zero transformations giving $g$. The sequence of alcoves from the fundamental alcove to its image under $g$ crosses the wall of $\beta$. On the first crossing the preceding group element carries the chosen simple affine root to $+\beta$. The reflection coefficient in (5) supplies $1-u X^\beta$. The denominators of other factors have no generic pole there. The same argument works with multiplication operators inserted, and $T_i^{-1}=T_i-\kappa+\kappa^{-1}$. Summing over subwords and right finite group elements proves the assertion. For negative $\alpha$ use the displayed finite covariance to make it positive. The endpoint $k=0$ needs this last step.

## Moving the contour

Write $R(Z)=W_{s,x}(Z)W_{s,x}(Z^{-1})$ with the [single-root weight](README.md#the-two-integrals). Equation (4) gives $R(qZ)=R(Z)$. At $Z=q^j$ it has a double zero. Its only poles in $1<|Z|<q^{-m}$, for $m>0$, are at
$$
 Z=(u q^k)^{-1},\qquad Z=(v q^k)^{-1},\qquad 0\le k<m .
$$

Write $b_\nu$ for the coefficients of a second spherical element $B'$. One term in the zero shift of $AB'$ contributes
$$
 \int \Delta_\Phi(z)\,a_\nu(z)\,b_{-\nu}(q^\nu z)\,dz .
 \tag{7}
$$
Move from the compact torus to its translate by $q^{-\nu}$. For each opposite pair choose $\alpha$ with $m=\alpha(\nu)\ge0$. All possible affine-wall poles of the two coefficients cancel against the double zeros. For $m>0$ the first family of intervening poles cancels by (6). The second cancels by (6) for $b_{-\nu}$ and $-\alpha$, since
$$
 1-u q^j (q^\nu z)^{-\alpha}=0
 \quad\Longleftrightarrow\quad
 Z=u q^{j-m}=(v q^{m-1-j})^{-1}.
$$
If $m=0$ no matter pole is encountered. These are cancellations on whole divisors. They extend across intersections by removal of the common local factors. Thus the entire homotopy of tori is free of poles of the product in (7).

Now put $z=q^{-\nu}y$. Ellipticity leaves $\Delta_\Phi$ unchanged. The result is the term with shift $-\nu$ in the integral for $B'A$. This proves cyclicity term by term. The argument uses the finite Hecke projection. The coefficient of the identity before projection need not give a trace on the full algebra on this contour.
