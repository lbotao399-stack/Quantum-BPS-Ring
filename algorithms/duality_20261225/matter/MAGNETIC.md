# Argyres–Seiberg duality in relative cohomology

[Question](MAGNETIC_TEST.md) · [Electric algebra](OPEN.md) · [Uniqueness](UNIQUENESS.md) · [First lifts](WEIGHT_TWO.md) · [Inverse gauging](INVERSE.md)

At $N=3$ the electric theory uses $SU(3)$ with six full flavours. The other complex takes the simple affine $E_6$ vacuum at level $-3$, one free full gauge doublet and the small ghosts for the diagonal $\mathfrak{sl}_2$. Their quantum relative cohomologies are isomorphic in all ghost numbers and as conformal vertex algebras. All nonzero ghost groups vanish. This answers the completeness question posed in [Beem et al., Section 3.3 and Appendix A.1](https://arxiv.org/abs/1408.6522) for these complexes. Their calculation identifies the low generators and their singular products. The proof here does not insert an equality of indices or a four-dimensional duality. Compare the Higgs-branch calculation of [Gaiotto, Neitzke and Tachikawa](https://arxiv.org/abs/0810.4541) and the trinion identification in [Arakawa, Theorem A.3](https://arxiv.org/abs/1811.01577v2).

## Exceptional currents

Take the root $\mathfrak{sl}_2$ of the highest root. Its centralizer is $\mathfrak{sl}_6$. Both inclusions have index one with long-root length squared two. The adjoint restricts as
$$
 ({\bf35},{\bf1})\oplus({\bf1},{\bf3})\oplus(\Lambda^3{\bf6},{\bf2}).
$$
One can see this from the chain of five simple roots perpendicular to the highest root. The forty other roots have gauge weights $\pm1$, with twenty at each sign forming the middle exterior weight system. The following two identities hold in the simple vacuum.

1. The exceptional stress tensor is the sum of the two affine Sugawara tensors.
2. The symmetrized square of the traceless $\mathfrak{sl}_6$ current matrix has zero traceless part.

Here are direct tests. A quadratic vector at grade two is zero in the simple vacuum if all modes one and two of the exceptional currents kill it, since this tests its pairing with every vacuum descendant there. Use the formulas in [the grade-two calculation](WEIGHT_TWO.md#counting-before-the-differential). Each subalgebra stress tensor has mode-one response equal to the input on its own currents, zero on the other subalgebra. On the remaining currents the summed response is their total conformal weight:
$$
 \frac{21/2}{2(-3+6)}+\frac{3/2}{2(-3+2)}=\frac74-\frac34=1.
$$
Indeed commuting mode one of an orthogonal input through the two negative modes gives the finite Casimir and no central terms. Mode two gives zero for the symmetric expressions. The central charge also checks, $-26=-35+9$.

For the second identity the symmetric tensor in the two currents is an adjoint copy. Inside $\mathfrak{sl}_{2N}$ the mode-one response of a symmetric tensor in an irreducible summand with squared Casimir $C$ is its contraction with the input times
$$
 2k+2h^\vee-C/2 .
$$
This follows by expanding the diagonal Casimir on the two adjoint factors, each of Casimir $2h^\vee$, in the double bracket above. For the adjoint it is $2k+h^\vee=0$ at $k=-N$. The gauge response vanishes. For a doublet input the response tests the same symmetrized traceless square on the middle exterior power. This operator vanishes. For example its highest component of weight the highest root is unique up to scale in the endomorphisms by the exterior-power tensor rule, and the diagonal difference on the highest vector vanishes by [the drop formula](BOUNDS.md#the-allowed-rectangles) at $i=N$. The ordinary Lie action has nonzero diagonal difference there. [Root-based verification](lifts.py) tests all modes on the highest component and on the stress relation. Both fixed expressions have nonzero responses at level $-2$.

## General gauging lemma

For any $N\ge3$ take a conformal matter algebra with a perfect conformal pairing, nonnegative half-integral weights, finite weight spaces and just the vacuum at zero. Require

* commuting $\mathfrak{sl}_{2N},\mathfrak{sl}_2$ currents at levels $-N,-3$ with the two preceding identities,
* an even field multiplet $Q_{(N)}$ of weight $(N-1)/2$ in $(\Lambda^N{\bf 2N},{\bf2})$, primary for the gauge current, with nondegenerate vacuum pairing with a multiplet of this type.

No strong generation hypothesis is made on this matter. At $N=3$ the off-diagonal exceptional currents give the required multiplet, including primarity and its pairing from the basic form. The [four-dimensional inputs for other fixtures](FIXTURE.md) are separate.

Tensor with a free full doublet with fields $X,Y$ in the defining representation and its dual. Gauge the diagonal by the relative residue of [Beem et al.](https://arxiv.org/abs/1312.5344), (3.50)–(3.59). Let $J^E,J^H$ denote the gauge currents of the fixture and the hyper. Their levels add to $-4$. This cancels the ghost anomaly. The transpose of the relative differential for the conformal pairing is its graded negative. Indeed the two matter currents are primary and the cubic ghost trace vanishes, so the residue moves through the two insertions. In small-ghost modes $b,\partial c$ pair at each positive frequency. Zero modes omitted on both sides make no contribution on invariants. Thus the relative cohomology pairing is perfect, by restriction to invariants followed by finite-dimensional duality. The unit survives.

Use the hyper number current of charges $+1,-1$ multiplied by $N$ as the trace current $J$. It has level $-2N^2$. The free stress tensor is the sum of the $\mathfrak{sl}_2$ level $-1$ and number Sugawara tensors. For a direct verification use the two-dimensional space of neutral gauge-singlet quasiprimaries at weight two. The [free count](WEIGHT_TWO.md) in this sector gives two derivatives of pairs and one quartic, then one subtracts the derivative of the number current. The two commuting Sugawaras are quasiprimary here since the currents have weight one and are primary. The two tensors are orthogonal of central charges $-3,1$. The free stress has the same inner products with them by the current Ward identity, so it equals their sum.

Write $(\ ,\ )$ for contractions with the basic form and colons for the vertex normal product. The gauge and ghost stress is exact:
$$
 \{Q_{\rm BRST},:(b,J^E-J^H):\}
  = :(J^E,J^E):-:(J^H,J^H):+2:(b,\partial c): .
$$
In this computation the gauge rotations cancel by invariance, the two cross terms cancel, and the derivative coefficient is the negative of the difference of levels. Multiplication by $-1/2$ gives the sum of the two gauge Sugawaras and the small-ghost stress. Thus in cohomology the conformal tensor is exactly the one required by [uniqueness](UNIQUENESS.md). The traceless null relation is unchanged. The trace charges are in $N\mathbb Z$.

Contract the gauge doublet of $Q_{(N)}$ with $X$ and its paired copy with $Y$ using the invariant doublet forms. The two products are gauge singlets and killed by the positive total gauge modes, hence cycles. They have weight $N/2$ and charges $\pm N$. The vacuum coefficient of the opposite pair is nonzero, since contracting the two doublet pairings gives a nonzero multiple of the dimension two, and the tensor factors are independent. The coefficient survives the differential. These are the two baryons under the isomorphism. Normalize their mutual vacuum coefficient to the electric value. This supplies all hypotheses of [the uniqueness argument](UNIQUENESS.md), so the whole relative algebra, including its pairing, is the electric one. Ghost number and any odd part vanish since the generating fields have ghost number zero and are even.

At $N=3$ the result is unconditional for the two specified complexes. For every $N$ satisfying the matter hypotheses it also identifies every mixed baryon coefficient in [the determinant formula](EXACT.md). The comparison is after gauging. The matter singlet spaces alone already have different dimensions at weight two.
