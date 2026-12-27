# The coefficient at the weak cusp

[Question](../PERTURBATIVE_TEST.md) · [Normal form](README.md) · [Chiral variation](../../instanton_current_20261220/INSERTION.md) · [Independent tests](CHECKS.md)

Use $Q=Q^4_-$ in the [physical operator convention](../../su3_primary_20261220/CHANNEL.md). Keep the geometric gauge potential and the overall $1/g_{\rm YM}^2$ of the action. Write $g=g_{\rm YM}$ in this calculation. The word coordinates use the specified canonical fields, including the factor $4\pi/g$ in the jet dictionary. Use the chiral coefficient $\tau$ for integer local instanton number. For $y=\operatorname{Im}\tau$ and $\mathrm i^2=-1$,
$$
 \tau=\frac{\theta}{2\pi}+\mathrm i y,\qquad
 \partial_\tau g=\frac{\mathrm i g}{4y}.
$$
Here $2\pi y$ is the action of the unit self-dual core without its theta term. In basic long-root units $y=4\pi/g^2$. For the [orthogonal defining trace](../../orthogonal_current_20261220/PHYSICAL.md#charge-one-with-the-microscopic-mark) $y=8\pi/g^2$. The perturbative part of $4y\partial_\tau/\mathrm i$ acts as $g\partial_g$. This identity uses independence of the vacuum perturbation series from the theta angle $\theta$. Work at fixed subtraction scale, without diagonalizing long operators.

## Ward equation and hypotheses

Assume the nonanomalous flat-space superconformal and gauge Ward laws, the local action principle with the chiral marginal insertion, and the [common homogeneous normal products](../../g2_current_20261220/CURRENT.md#connected-terms). Use the [subtraction for one integrated insertion](../../instanton_current_20261220/INSERTION.md#a-common-subtraction) on this same frame. In particular use the Wick expansion at the individual legs of a composite, including the forest subtractions, equations of motion, ghosts and current contacts. Retain the singlet symmetries of the mark. No independent finite rotation depending on the completed trace space is included. The theory is simple and interacting, with a unique supersymmetry current of the specified type up to normalization and improvements. These are physical hypotheses. The argument is coefficientwise in perturbation theory.

Let $A$ be the ket variation at a puncture, including the variation of the local word, and $c$ the scalar current variation, in the notation of [the integrated Ward calculation](../../instanton_current_20261220/INSERTION.md#evaluating-the-sum). For clarity the relevant identity is
$$
 \partial_\tau Q=Q A-A Q+cQ .                                           \tag{1}
$$
The calculation is independent of the colour embedding used there to label a charge-one sector. At separated points the chiral marginal top is killed by every unbarred Poincaré charge. In the collision with its current the undifferentiated delta coefficient of the divergence is therefore zero. Derivatives of delta functions are removed by a current contact. The resulting conserved extension allows the flux to be moved inside the mark. For the two-point form $G$ on the output and the flux matrix $GQ$ the bulk derivatives are then $U$ and $UQ$ with the **same** $U$. On raising the bra they cancel, as does the bra variation. The two ket terms in (1) remain. The integrated difference of the current extensions together with the explicit derivative is conserved on separated states. The unique-current assumption gives $cQ$. This last step is at a generic interacting point or on its interacting formal branch. Counting currents at the free point would not justify it.

The same $A$ applies to each unbarred charge by using the same cap away from their Ward surfaces. The current coefficient is a scalar by internal and Lorentz covariance. Set
$$
 \widehat A=\frac{4y}{\mathrm i} A,\qquad
 \widehat c=\frac{4y}{\mathrm i}c .
$$
Both are regular. The chiral kinetic mark has the factored-out $g^2$ in canonical fields. Canonical rescaling has that factor as well. Applying (1) on a nonzero free supersymmetry action bounds the scalar coefficient the same way. In the following, subscripts on $\widehat A,\widehat c$ denote powers of $g$.

## Free contact

At power zero the scaled mark is quadratic. The only nonvacuum contribution to an endpoint within the same engineering dimension has one input and one output. Two contractions with a word leave no marked field to carry the lost dimension. In a homogeneous prescription no power divergence supplies that dimension. A self-contraction is removed with the vacuum. Thus $\widehat A_0$ adds single-letter weights on a word. On the independent on-shell jets the symmetry type, derivative order, chirality and colour fix each one-letter endomorphism to a scalar. This uses the irreducible symmetric derivatives modulo the free equations, not a basis of diagonalized composite operators.

**Scalars.** In real scalar coordinates let $K$ be the free kinetic operator including its constant metric and the coefficient of the action, so the quadratic action is $\frac12\langle\Phi,K\Phi\rangle$. The scaled derivative of the Boltzmann weight at fixed geometric scalar gives $+\langle\Phi,K\Phi\rangle$. In the chiral top the scalar kinetic term is an equation of motion, as in [Basu, Green and Sethi (2.7)](https://arxiv.org/abs/hep-th/0406231v3). The contraction of $K\Phi$ with a scalar in the word gives the identity from $KK^{-1}$. Differentiating that delta function against the other field returns the same differentiated scalar. The other single contraction leaves an equation of motion. The variation of $4\pi/g$ gives $-1$. Hence each scalar jet has weight $1-1=0$.

There is a check without assigning a total derivative to either endpoint. Take two separated normal products of two equal real scalars in the invariant metric. The tree correlator in the canonical frame is independent of $g$. The separated scaled mark is purely a chiral curvature square modulo free equations of motion. Its free connected correlator with the two scalar words vanishes. The four identical scalar contacts therefore sum to zero. Replacing one scalar in one word by a symmetric traceless derivative gives a nonzero free two-point function for generic separation and polarization, with the same zero bulk derivative. This gives zero weight for that derivative as well.

**Spinors and curvature.** Use the *full* free unbarred action before restricting to the saturated face. For a nonzero free transformation of one field, (1) at order zero gives
$$
 (\widehat A_0)_{\rm out}-(\widehat A_0)_{\rm in}=\widehat c_0 .
$$
One may test these transformations in quadratic singlets, pairing the active colour with a spectator scalar killed by the chosen charge. By [Chang, Feng, Lin and Tao (D.3)–(D.7), (E.9)](https://arxiv.org/abs/2306.04673v2), one unbarred charge takes a scalar to an undotted fermion, another takes that fermion to the undotted curvature by symmetrization, and an unbarred charge takes a dotted fermion to a derivative of a scalar. Symmetric jets obey the same relations. In this order the weights of the undotted fermion, curvature and dotted fermion are
$$
 \widehat c_0,\qquad 2\widehat c_0,\qquad -\widehat c_0 .
$$
Thus the fermionic contact is fixed without discarding the fermionic equations of motion in an integrated insertion.

**First interacting split.** On the face saturating the free bound the free action vanishes. Homogeneous cap terms preserve the face. In the order-one equation there is no free action times a higher contact. Use a nonzero component taking the undotted matter fermion to a commutator of two scalars, with a third scalar spectator. The invariant pairing with that spectator is nonzero since the bracket is nonzero and the colour form is nondegenerate. The action carries one power of $g$. Therefore
$$
 1=(\widehat A_0)_{\rm in}-(\widehat A_0)_{\rm out}+\widehat c_0
   =2\widehat c_0 .
$$
A separate check comes from the [charge on the quadratic singlet](../../g2_current_20261220/CURRENT.md#fixing-the-size-three-input). Its nonzero order-two term takes one scalar and one undotted fermion to two dotted fermions. There is no order-one endpoint of positive power by the leg argument below. Equation (1) gives $2=\widehat c_0+2\widehat c_0+\widehat c_0$.

As a check of the chirality sign, lower the two-form slots with the free Euclidean metric and let $\Pi$ be the projector onto exact two-forms at a fixed nonzero momentum. The Maxwell covariance of the curvature is $\Pi$ times the inverse kinetic coefficient. The Hodge star interchanges the image and kernel of $\Pi$. With $P_+$ the projector onto the chirality in the mark, $P_+\Pi P_+=P_+/2$. The scaled mark is twice the kinetic coefficient times the squared chiral norm, since the squared norms of the two chiralities agree after integration in the free trivial sector. The single contraction into a curvature of this chirality thus contributes $2\cdot2\cdot\frac12=2$ in units of that field. Subtracting the canonical rescaling gives $1=2\widehat c_0$.

## The residue on the face

Let $e=2J_L$ be doubled left spin weight and $n_+,n_-$ the two dotted counts. An undifferentiated dotted fermion already has one dot. For a letter let $I$ be its set of the three possible flavour slots. The four possibilities give

| $\# I$ | Field | $\widehat A_0$ |
|---:|---|---:|
| 0 | Dotted gaugino with its jets | $-1/2$ |
| 1 | Scalar with its jets | 0 |
| 2 | Undotted matter fermion with its jets | $1/2$ |
| 3 | Undotted curvature with its jets | 1 |

The sum of $|I|-1$ over the letters is $e-n_+-n_-$ by the [charge equations](../../su3_primary_20261220/CHANNEL.md#complete-cochains). Since $Q$ lowers $e$ by one, the connection appearing in the homogeneous square-matrix commutator is
$$
 B=\widehat A+e\widehat c,\qquad
 g\partial_g Q=Q B-B Q,\qquad
 B_0=e-\frac{n_++n_-}{2}.                                            \tag{2}
$$
For fixed physical weights and grade the eigenspaces of $B_0$ are precisely the dotted-count spaces. A colour identity acts at fixed letter content.

## Positive orders

For an endpoint component at power $m$ in the **scaled** mark, separate the individual legs of every operator. Write $r,t$ for the numbers of active inputs and outputs. A connected graph obeys
$$
 r+t\le m+2,\qquad r+t\equiv m\pmod 2 .
$$
Indeed the scaled mark starts with a quadratic term at zero. An interaction of power $h$ has at most $h+2$ legs with the same parity. Each joining edge costs two legs and a connected graph with $v$ vertices needs at least $v-1$ such edges. Covariantization, the nonlinear field equations and local counterterms obey the same rule by expanding the subtracted graph first, as in [the current count](../../g2_current_20261220/CURRENT.md#connected-terms). Differentiating a normalization coefficient by $g\partial_g$ leaves its power unchanged. The inverse word conversion is a geometric series of compositions of the positive-order conversions.

At a ket there is just one point for all the input letters. The mark is integrated over a rotation-invariant cap and is a singlet. In the homogeneous part each connected component separately preserves engineering dimension, internal charges and spins. There is no separation vector to transfer to a spectator. This is why the argument does not bound an arbitrary product at two distinct points. In a disjoint forest do the components away from the mark first. They give ordinary normal-product terms with the same bounds. Homogeneity and the additive free bound keep every output on the saturated face. Contributions with no inputs or no outputs are excluded by vacuum division and positive individual energies.

The simultaneous increase $s$ of the two dotted counts in a neutral operation is $r-t$. If $s>0$ and $t=1$, the dotted spin of that output is larger than the sum of the input spins. If $s<0$ and $r=1$ the reverse inequality holds. Neither intertwiner exists. For $s\ne0$, both $r,t$ are therefore at least two. For $s=0$ the parity forces even power. For each nonzero term at $m>0$ this proves
$$
 |s|\le m-2,\qquad m-s\in2\mathbb Z.                                \tag{3}
$$
In a composition the shifts and powers add, so any one positive-power component suffices for (3). The scalar current term has shift zero and even powers by simultaneous sign reversal of the coupling and all canonical fields, or by (1) on a free nonzero transformation. In particular $B_1=0$. The proof uses a local subtraction with these component rules. A freely prescribed finite matrix at a completed composite could spoil (3) in the resulting coordinates.
