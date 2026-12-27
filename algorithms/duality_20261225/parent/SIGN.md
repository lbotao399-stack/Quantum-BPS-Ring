# A flavour sign that counts all Schur states

[Question](SIGN_TEST.md) · [Quiver weights](QUIVERS.md) · [Harmonic comparison](../voa/HODGE.md) · [Adjoint sign](../voa/PARITY.md)

Use the relative Schur complex of the indicated conformal $\mathcal N=2$ gaugings, including every ghost number. Fermion parity $(-1)^F$ counts both species of ghosts. At **all weights** one has

| Theory | Action equal to $(-1)^F$ on cohomology |
|---|---|
| Odd $SU(2N+1)$ with one symmetric and one alternating full hyper | Change the sign of both halves of the alternating hyper |
| Each [orientifold chain](QUIVERS.md) | Change the sign of both halves of every hyper |

The statements apply to the quantum relative residue and the single-contraction split. For a chain the sign is $(-1)^{2h}$ at holomorphic weight $h$. This is the two-dimensional relation between parity and conformal spin, here derived on cohomology in a system whose free even fields have half-integral weights.

## Local sign criterion

Write $X$ for the chosen half of the symplectic bosons, $Y$ for its conjugate, $G$ for the connected complex gauge group and $T$ for the generic stabilizer of $X$. Suppose on a nonempty invariant open subset the orbits can locally be written, after an étale cover of the quotient, as
$$
 (G/T)\times\text{slice}
$$
with $T$ a torus. Let a flavour involution preserve this polarization, covering the identity on the slice. Suppose its effect on each representative is compensated by a gauge transformation acting by inversion on $T$. Then that involution is fermion parity on relative cohomology.

To prove this, use the [bounded filtration](../voa/LOCAL.md#classical-calculation-on-the-cover) by the number of momenta plus antighosts, with degree $h$ minus half the total polarization charge. The letters $X,Y,b,\partial c$ have degrees $0,1,1,1$. Translation costs one and functions of $X$ cost zero. Make the localization on a homogeneous open set, with scalar functions kept in degree zero. In the leading calculation the gauge moment imposes the vanishing of the momentum along the orbit. Every such component pairs with a component of $b$. Its matrix on Taylor jets is triangular with invertible diagonal on the orbit directions. The surviving antighosts are the components in the stabilizer. Constant gauge invariance removes the group coordinate, and the positive orbit jets pair with their differentials under the ghost action. Only slice coordinates and their cotangent jets, the stabilizer antighosts and the corresponding positive ghosts remain. This is the same calculation as for a regular adjoint. Equivalently, compute the associated graded first with the Koszul differential, then take the relative cohomology of the positive orbit action. The positive jets of the orbit are affine spaces with a section in the group jets. Their de Rham complexes contract, leaving the positive jets of the abelian stabilizer. The latter differential is zero. An upper bound by this page suffices.

The compensated sign fixes the cotangent of the slice and reverses each of the two surviving ghost families. This statement on jets follows by applying the compensation to the whole scalar series. The induced map on the stabilizer Lie algebra in a fixed frame is the constant $-1$. A change of section gives the same map on the orbit cohomology. Hence the product of the flavour sign with fermion parity acts identically on this page. It acts on cohomology because it anticommutes with the odd differentials. The same identity passes to every further subquotient and to the filtered cohomology, since an involution with only eigenvalue one is the identity in characteristic zero.

The vacuum survives locally. At degree zero there is no possible ghost preimage of the unit. Before localization the [vacuum coefficient pairing](../voa/GLOBAL.md#the-vacuum-pairing) is perfect, by the same free-pair proof for any number of species. Therefore the map from quantum relative cohomology is injective. The local identity is global. Finally the [common harmonic space](../voa/HODGE.md#general-symplectic-matter) transfers it to the split in each filtration degree. The compact flavour sign preserves the harmonic projection. This last step avoids assuming that ordinary commutative restriction of every split class is injective.

## The unitary parent

Fix the determinant of the invertible symmetric tensor $S$, choosing a root locally to make the tensor scalar. Its stabilizer is $SO(2N+1)$. Put the remaining alternating tensor in regular Cartan form with $N$ nonzero two-plane entries and their squares distinct. Its stabilizer is the torus of the planes. The sign of the alternating tensor is compensated by a reflection on each plane, with the last axis used to make the determinant one. This inverts every torus factor. The slice parameters are the determinant and the unordered squared entries. The sign fixes them. In the [pencil coordinates](HIGGS.md) it fixes every $D_j$.

## The odd chain

Start with the fixed symmetric form at the orthogonal end. The link matrix $X_i$ maps the preceding space onto the next one. Require full rank and nondegenerate induced form at each step. If the preceding contravariant form is $S_{i-1}$, the next is $S_i=X_i S_{i-1} X_i^{\mathsf t}$. Each kernel is a nondegenerate two-plane. Frames can be chosen so that each link is a scalar times the projection forgetting that plane, using a root of the determinant of the induced form. At every stage the stabilizer gains a separate $SO(2)$ and the group on the remaining space is odd orthogonal. The last alternating tensor is treated as in the parent. The stabilizer has dimension $L+r_L=r$.

Upon negating the links the compensation $g_{i-1}$ on the retained subspace is $-g_i$ in these frames. Its determinant there is $-1$, because $g_i$ has determinant one in odd dimension. Thus the plane discarded at this step must have determinant $-1$ as well. Choose a reflection. Starting from the final Weyl inversion and working back gives determinant-one compensations at all nodes. This reverses all the discarded rotations as well as the last Cartan.

## The even chain

Now start with the inverse of the upper symmetric tensor as a covariant form $S_0$. The link embeds the next space into the preceding one. Set $S_i=X_i^{\mathsf t} S_{i-1}X_i$ and require nondegenerate restrictions. Choose scalar frames by determinants at the unitary nodes. At the end write $J$ for the symplectic form. The endomorphism $J^{-1}S_L$ is regular semisimple in the symplectic Lie algebra on the chosen open set. The residual torus consists of the $L$ discarded rotations and the last symplectic Cartan.

The simultaneous sign sends **every** $S_i$ to $-S_i$. Their even-dimensional determinants and the final squared eigenvalues are unchanged. At the last node choose a symplectic Weyl representative sending $J^{-1}S_L$ to its negative and inverting the Cartan. It carries the form to its negative. At the previous node extend minus the chosen transformation by $\mathrm i$ times an orthogonal reflection on the discarded plane, in an orthonormal frame. This block carries the form to its negative, has determinant $\mathrm i^2(-1)=1$ and inverts rotations. The retained block also has determinant one in even dimension. Iteration constructs the required compensation. The choices of roots, nonzero minors and orderings of distinct eigenvalues used in all three constructions give the local sections in the criterion. The stabilizers have no extra component, since determinant one is imposed on each retained block and hence on each discarded plane.

## What this proves about lifts

In the ordinary Schur refinement keep $w=pq/t$ fixed while taking $p$ to zero. Write $s^2=w$ and use a flavour monomial $z$ on a chosen half with gauge representation $R$. The hyper letters and the vector per adjoint are
$$
 \frac{s(zR+z^{-1}R^*)}{1-q},\qquad -\frac{q+w}{1-q}.
$$
Specializing $q=w$ gives the usual Schur index. At fixed refinement and flavour charges the parent trace has sign $(-1)^{\text{alternating charge}}$. For the chains it has sign $(-1)^{\text{sum of hyper charges}}$. Thus inserting the indicated flavour sign counts the **entire split cohomology**, summed over ghost numbers. Both signs are preserved by the proposed weight maps. For the parent use $(m-1)k-j\equiv j\bmod 2$ at charges $j,mk-j$. The chains preserve the total charge.

Assume the projected leading split and the complete weak spectral cluster of [the weak-end argument](../voa/PHYSICAL.md#weak-end), with the flavour-refined Schur trace protected. The first interacting kernel supplies an upper bound on states at fixed finite weight. The absolute protected trace reaches it. Thus no further perturbative or exponentially small loss is possible on this weak ray. The generic continuation uses the [analytic cluster assumptions](../interior/CHIRAL.md). An equality of two such refined Schur traces would imply an equality of unsigned dimensions at these gradings. The [fixed vector scalar theorem](QUIVERS.md) alone does not provide that trace equality.
