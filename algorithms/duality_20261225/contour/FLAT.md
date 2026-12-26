# Matching beyond the trace algebra

[First symbol argument](VACUUM.md) · [Ordered analogue](../../centralizer_20261222/RANK.md) · [Analytic variation in the coupling](../interior/CHIRAL.md)

The following gives a conditional extension of the [marked map](VACUUM.md). The variation used here is in a **scalar vacuum**, with the dimensionless couplings fixed. In contrast, variation of the Yang–Mills coupling is not constrained by negative homogeneity.

Use the matched complex and its anti-scalar Ward equation on $U=\mathbb C^3\setminus\{0\}$. Include all desired closed insertions, products and generators in the comparison. Require the following additional inputs.

* The anti-scalar curvature is a charge commutator on these complexes. Products and symmetry generators are horizontal up to homotopy. For instance commuting changes of the soft-field origin with these properties suffice, since adding a charge commutator to a connection commuting with the charge changes curvature by a charge commutator.
* Background dilations, compact rotations and flavour transformations act on the filtered cohomologies, preserving the holomorphic structure and the filtration. Use ordinary dimensions and representations on the successive quotients. For the dilation action in this step, off-diagonal terms in a smooth frame are allowed. The action of positive dilations is differentiable. The infrared fixed point and the leading identifications on the ordered cover are constant.

By the first-symbol proof the transferred differential vanishes. The induced connection is flat in the anti-scalar directions. Explicitly the curvature of $P\nabla I$ has the projected curvature of $\nabla$ and terms containing the complementary projection $1-IP$. The latter is a charge commutator, and the connection commutes with the charge. Hence all these terms vanish on classes. The action of a horizontal matched product or generator on cohomology is horizontal as well. This uses the same projection identity as in [the coupling argument](../interior/CHIRAL.md#products).

## A canonical frame from scaling

There is a unique holomorphic splitting of the filtration inducing the given identity on each graded quotient and respecting positive dilations. It then respects every commuting compact symmetry. Here is a construction in each finite truncation.

Take the degrees in order. The extensions of trivial holomorphic vector bundles split because $H^1(U,\mathcal O)=0$ for the sheaf $\mathcal O$ of holomorphic functions. To see this use the three Stein patches $v^i\ne0$, with Stein intersections. On an intersection expand in Laurent monomials, with negative exponents allowed only in the inverted coordinates. A one-cocycle term with two negative indices can occur on just one double intersection and hence vanishes by the triple-intersection equation. A term with one negative index is the coboundary of a section on the corresponding patch. Terms without negative indices are ordinary simplex coboundaries. These subseries converge normally on the stated patches, by the iterated Cauchy integrals for Laurent coefficients. Thus there is a global holomorphic splitting with the specified diagonal.

In such a splitting, the infinitesimal scaling equation on coefficient functions has diagonal part the radial derivative plus infrared energy. Work at fixed spin. On a change of frame raising energy by $b>0$, the linear equation for eliminating the first strictly increasing part is therefore
$$
 \left(\left.\frac{d}{d\log t}\right|_{t=1} K(tv)+bK(v)\right)=F(v),
 \qquad K(v)=\int_0^1 t^{b-1}F(tv)\,dt .
$$
Here $F$ includes the sign of the term to be cancelled. It is holomorphic on $U$, hence extends through zero by Hartogs. The integral is holomorphic, and the equation follows by integrating the derivative of $t^b F(tv)$. The homogeneous equation has no nonzero solution since its weight is negative. Eliminate successive increases. Only finitely many enter any truncation. Equivalently each Taylor coefficient of total degree $n$ is divided by $n+b$. The uniqueness makes the choices agree under truncation, and makes the frame equivariant under compact symmetries by conjugation. This proof permits a smooth initial frame with logarithms, provided the dilation action on the filtered holomorphic bundle exists as specified.

A horizontal product in this frame is holomorphic. Its component going from energies $E_1,E_2$ to $E'$ has homogeneity $E_1+E_2-E'$. No increasing component is possible. Exactly the same argument applies to a horizontal generator after including its fixed energy shift. Hence these operations are the infrared ones in the canonical frame.

## Consequences

For a homogeneous ultraviolet class of energy $E$ the matched component at infrared energy $E'$ is a polynomial of degree $E-E'$. Higher components vanish. There are only finitely many terms. Translation, supersymmetry and multiplication agree in these polynomial coordinates. The scalar calculation with the distinguished root in [the marked proof](VACUUM.md#separating-the-scalar-traces) has no higher components in this frame, so the action on every marked expression is the ordinary block expansion. Evaluation at zero background defines a charge-preserving algebra map to the lower theory and the free factor. This is extension of coefficients to zero, not a claim of a physical gap to the extra vector multiplets there.

Sending all free fluctuations to zero gives a map to the interacting block. The coefficient of a positive power of the background on a general class is also well defined. Multiplying an unmarked class by a marked one uses ordinary polynomial multiplication in the two images. A zero Cartan class remains zero on a full subsequent diagonal wherever the diagonal discriminant is a non-zero-divisor. Indeed some power of the scalar discriminant annihilates it by [dressing](CARTAN.md), and its image on the full diagonal including the separated coordinates is a nonzero polynomial times that restriction.

Neither a nonzero image of an arbitrary unmarked class nor surjectivity onto the lower theory follows. Transitivity under two independent rank steps would also require compatibility of the two matchings on the common region. These are additional questions.

## Why the hypotheses are separate

A punctured one-dimensional base permits $1/v$ in the first-symbol equation. Two scalar directions already rule that out. On the punctured two-plane the Laurent class $1/(v^1 v^2)$ on the double intersection cannot be split between the two patches. The global frame argument above uses three directions. Even there, if anti-scalar curvature acts nontrivially on classes, a horizontal frame would force it to vanish and hence cannot exist. The marked proof uses only first symbols and avoids that curvature assumption.
