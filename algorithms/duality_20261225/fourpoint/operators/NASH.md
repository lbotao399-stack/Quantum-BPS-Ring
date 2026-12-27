# All invariant polynomials on singular instanton spaces

[Question](NASH_TEST.md) · [Vacuum measure](../GEOMETRY.md) · [Sphere transform](README.md) · [Contact integral](CONTACT.md) · [Oriented contour](PFAFFIAN.md)

For every simple Lie algebra take any two Weyl-invariant polynomials of the same positive degree, including odd generators. In the geometric measure below their connected second mass response is exactly the [operator lattice](README.md#the-complete-lattice) at every instanton number. Its [duality law](README.md#duality-and-scope) uses the common orthogonal identification of the two reflection spaces, with the long and short orbits exchanged. An individual polynomial must be transported by that identification. In particular this applies to the full invariant algebra of type $D$ and to the exceptional algebras.

The result is independent of both the multiplicities of the Uhlenbeck strata and the extension of the polynomial **within the stated class**. It is conditional as a statement about a physical sphere prescription. In particular a proposed insertion can introduce a scalar contact term outside this class, as in [the Pfaffian calculation](PFAFFIAN.md).

## The allowed extension

Use the [vacuum construction](../GEOMETRY.md) at charge $k>0$, with independent rotation characters $E,F$, framing parameter $u$ and adjoint weight $M$. We use the full affine space $X$ including the two translations. For each invariant leaf closure use its Nash modification with the bundle of limiting tangent planes. Use the same coefficients of leaf Euler obstructions as in the vacuum, with coefficient one on the top closure. A further proper birational modification is allowed, with the tangent bundle of limiting planes **pulled back**. Use the fundamental cycle of the modification. The projection formula preserves the vacuum.

For an invariant homogeneous polynomial $f$ of degree $b$ require an equivariant polynomial class of degree $b$ on each such space, of the form
$$
                       f(u)+EF\,A_{b-2}.                         \tag{18}
$$
The class $A_{b-2}$ is regular, with no inverses of rotation, mass or Coulomb characters. A negative degree means zero. On the open bundle space use the characteristic class of the universal fibre at the origin. Choose the modification to be an isomorphism over this open space. There is no need for an extension of the principal bundle itself as a locally free object over every ideal instanton. Use homogeneous pieces separately when subtracting lower Gaussian terms.

Here is existence for all $f$. Take the simply connected group. Characters of representations span the Weyl-invariant group ring of its weight lattice by highest-weight triangularity. Pure powers of linear forms from the lattice span the homogeneous polynomial space by polarization. Weyl averaging then realizes $f$ as a linear combination of homogeneous terms of characters. Equivalently these are linear combinations of traces of powers in representations. This includes the difference of the two half-spin characters for the first Pfaffian.

For a representation $U$ the framed vector bundle on the projective plane has the ordinary equivariant monad. At zero its character equals
$$
  \chi_U(u)-(1-e^{-E})(1-e^{-F})\operatorname{ch} V_U ,
$$
with $V_U$ the index bundle of the negative line twist in the convention of [the two fibres](../TANGENT.md#the-two-fibres). One may also obtain the identity by equivariant pushforward after subtracting the trivial bundle. There are no sections of this twist or of its Serre dual by the framing, so the first cohomology is locally free on the smooth bundle space. In each fixed Chern degree the second term is divisible by $EF$.

For a finite number of such bundles choose equivariant generating spaces of sections over the open set. Indeed the open set is quasi-affine in the affine Uhlenbeck space. Push its sheaf forward by the open immersion and use global module generators on affine opens, retaining finitely many by quasi-compactness and taking their finite-dimensional torus spans. The simultaneous graph closure of the quotient maps to Grassmannians over the Nash modification is projective over it. The universal quotient bundles extend the required indices. This gives (18) on the top cycle. On the other cycles even the choice $f(u)$ suffices. For products a common refinement and the product class work. If necessary average the construction over Weyl translates. No charge-dependent fit is involved.

## A rotation pole bound that survives collisions

Write $\mathcal T$ for the pulled-back Nash bundle. Its two translation lines of weights $E,F$ are everywhere independent on the **full** space, since translating the centre of mass splits the action. They lie in every limiting tangent plane by [the leaf argument](../GEOMETRY.md#why-the-translation-factors-survive-compactification). Evaluate the mass Euler polynomial after dividing by $(M+E)(M+F)$ and setting $M=-F$. The result is the equivariant Euler class of
$$
               (\mathcal T/(\mathbb C_E\oplus\mathbb C_F))
                   \otimes\mathbb C_{-F}.                       \tag{19}
$$
Here $\mathbb C_a$ is a constant line of weight $a$. Multiply (19) by any regular equivariant polynomial class. Push to $X$ and take its localized integral.

**At either rotation prime the pole has order at most one.** Here is the collision argument. At the prime $(w)$, $w=E$ or $F$, concentrate on the fixed set of the connected kernel of $w$, over the coefficient ring localized at that prime. On the base the fixed set consists of unordered point configurations on the $w$-axis, because the whole framing torus is in the subtorus. Denominators in the concentrated fundamental cycle are units at this prime. Concentrate before multiplying by (19). Work on an irreducible invariant cycle in the result. Equivariant Chow groups for a torus are generated over the character ring by invariant subvarieties, as in [Brion, equivariant intersection theory](https://arxiv.org/abs/math/9802063). All steps with the remaining regular classes use the projection formula.

Suppose the cycle has generically $s$ distinct points in its projected configuration. With $x$ the coordinate along the axis, consider the vector fields that move every point in the $F$ direction by the amount $x^j$, $0\le j<s$. These are regular even over collisions. Indeed apply the polynomial displacement simultaneously on the plane before passing to the symmetric product, then differentiate. The derivative in the ambient affine embedding lies in the tangent of the actual diagonal stratum at each configuration and hence in the Nash plane. The maps have source lines of weights $F-jw$. The constant field is the removed translation. After the removal and the twist in (19), the remaining $s-1$ maps have weights $-jw$ and are independent wherever the projected support has $s$ points, by the Vandermonde determinant. This remains true when the moving coordinate is itself the $F$-direction.

Take the closure of their successive span flag on this cycle. The new space is proper and birational over the cycle. Denote the successive line quotients by $L_j$ in increasing order, $1\le j<s$. Each receives a generically nonzero map from $\mathbb C_{-jw}$. Its zero divisor $Z_j$ is disjoint from the locus with at least $j+1$ distinct points. Indeed there the first $j$ spans after the translation already have full rank. Thus
$$
                  c_1(L_j)=-jw+[Z_j].
$$
The Euler class (19) is the product of these first Chern classes and the top Chern class of the quotient.

Expand the product in **descending** order of $j$. If no divisor is taken, the factor $w^{s-1}$ suffices. A regular class over a configuration closure of length $s$ has pole order at most $s$, by the finite ordered cover from $\mathbb A^s$ and proper pushforward. Equivalently pull each cycle up to this cover, divide by its generic degree and push to the affine space of $s$ coordinates of weight $w$. Its Euler denominator is $w^s$. If the first chosen divisor is $Z_j$, each component over it has generically $s'\le j$ distinct points. It still carries every factor $c_1(L_i)$ for $1\le i<s'$, with the same independent sections over its generic stratum. Keep these and regard any surplus factors as regular classes. Induction on the number of distinct points proves the same bound there, starting with one. This proves the simple-pole assertion, including contributions supported entirely on collisions.

## What survives the Gaussian projection

Use the normalization $-2$ times (19), the same as [(25)](../GEOMETRY.md). Subtract $f(u)$ times the entire vacuum answer before comparing residues. By (18) and the simple-pole assertion the difference has **no rotation-only poles**. Indeed the only potential such divisors are $E=0,F=0$, since a subtorus containing the framing has no other nontrivial fixed configurations away from the origin. Consequently at generic fixed $u$ the difference stays bounded as both rotations scale to zero along a regular ray. Its homogeneous degree is $b-2$. Equivalently at fixed rotations it grows at most as the power $b-2$ along generic framing rays.

The [framing-prime calculation](../GEOMETRY.md#residues-without-smoothness-of-the-compactification) is unchanged. Mixed bundle and bubble orbits retain an extra translation of weight $F$, so (19) vanishes there. The top smooth orbit at $k=n_\alpha pq$ gives the only possible residue on $v+pE+qF=0$, with $v=\alpha(u)$ and $n_\alpha$ the long-root to root squared-length ratio. The universal fibre on the orbit gives $f(u+pE\alpha^\vee)$. The resulting expression, writing $s=pE,t=qF,e=(E-F)/2$, is
$$
 -\frac{2}{EF}C_k^\varphi f(u)
 +\sum_{\alpha\in\Delta}
    \sum_{\substack{p,q>0,\ n_\alpha pq=k\\\text{ordered divisors}}}
  \frac{s-t}{e(s+t)}
      \frac{W_\alpha(s)f(u+s\alpha^\vee)}{v+s+t}
 +L_k(u).
$$
Here $C_k^\varphi$ and $W_\alpha$ are as in (25). The explicit root sum has degree at most $b-2$ at generic framing infinity, by pairing $\alpha,-\alpha$. Unshifted poles cancel by reflection. Therefore the remaining $L_k$ is a polynomial in the framing variables of degree at most $b-2$. If the separate terms have singular rotation limits the degree statement holds on each Laurent coefficient before the round limit. Regularity of the original expression follows by the fixed-set criterion above.

This proves precisely the [degree statement](POLES.md#the-polynomial-remainder) used in the Gaussian calculation. The lower polynomial is orthogonal to the opposite normal-ordered insertion. The first term cancels against the vacuum denominator. The exact translation factors give zero values and zero first mass derivatives at the round massless point for positive charges. Thus there are no cross terms joining positive and negative instanton numbers in the second derivative. The [Hermite calculation and lattice](README.md#the-complete-lattice) now apply without any restriction to defining traces. A normalized matrix on one degree is independent of all the admitted choices of extension.
