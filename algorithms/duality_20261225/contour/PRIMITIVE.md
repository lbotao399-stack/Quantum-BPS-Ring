# The first physical primitives have unique zero-Cartan lifts

[Question](POLARIZATION_TEST.md) · [Polynomial restriction](CARTAN.md) · [Two-contour calculation](polarization.py) · [Mixed products](MIXED.md)

Use the finite-coupling short Ward and polynomial restriction assumptions. At either signed end assume the [rank-three](../RANK3.md) or [rank-four](../level34/WEAK.md) multiplicities and the stated containment of the mixed products in the marked subspace. For the latter it suffices to have the indicated lowest multiplicities. No restriction to a partially unbroken group is used in this argument.

Let $P_3$ be a generator of the first unmarked multiplet at rank three, and $P_4$ the corresponding generator at four. We specify their compact flavour polarizations with the fourth power of the determinant suppressed. They have the fundamental and the symmetric cubic polarizations, respectively, at levels 26 and 30. Both have $e=2J_L=2$ and right spin zero. Choose a lowest lift under the Taylor substitutions, using the orthogonal complement of the marked subspace. Reverse substitutions annihilate this lift since its class modulo marked is lowest and the complement is invariant. We can still add marked lowest copies at the same labels.

The [polynomial map](CARTAN.md) on classes intertwines the substitutions. Its value therefore belongs to a lowest polynomial copy. For the two primitives the possible Taylor shapes and lengths are
$$
 \begin{array}{c|ccc}
 &0\ \text{tail pairs}&1\ \text{tail pair}&2\ \text{tail pairs}\\ \hline
 3&EDD_{11}&DCCB_{10}&CBBBB_{9}\\
 4&GDD_{13}&FCCB_{12}&EBBBB_{11}.
 \end{array}
$$
In the transposed rows $A=1,B=2,$ and so on. The right spin requires every row below the third to have length two. The total sign reversal kills all odd lengths on the signed Cartan. Marked inputs have even length as well. On $DCCB_{10}$ all six diagonal multiplicities are attained by six independent marked classes. At $FCCB_{12}$ the corresponding numbers are 122 and 65. In both cases evaluation is injective on the marked copies at this lowest label. Thus at three there is already a unique subtraction of the Cartan value.

## One mixed product leaves two directions

Use $L$ for the defining quadratic scalar. The summand with flavour rows $(3,2)$ of $P_4 L$ lies in the marked image. Indeed the reverse substitutions are contour derivations and kill both factors. The only physical lowest labels here are $GFD_{15}, FECB_{14}, EDBBB_{13}$ and none is left in the quotient. On the marked part only the middle label occurs.

Consider all Cartan values at $FCCB_{12}$. In the [seven- and four-plane construction](../../so9_sp4_marked_20261221/CURRENT.md#seven-and-four-planes), write $A$ for the 77 free recipes evaluated on four planes, $B$ for the full set of redundant output recipes at $FECB_{14}$ on four planes, and $U$ for adjoining the quadratic to any of the 122 diagonal multiplicities and projecting on that output. Use the same plane power $L/2$ in both products. The compact projection is the indicated Taylor horizontal pair, up to a nonzero factor. The two added flavour boxes are in row two and do not change the dotted singlet.

The [exact calculation](cascade.txt) gives
$$
 \operatorname{rank} A=65,\qquad \operatorname{rank} B=189,\qquad
 \operatorname{rank} U=122,\qquad \operatorname{rank}[B\ U]=244 .
$$
The last rank has both a nonzero minor and 26 independent annihilators on 270 rows. Multiplication on all 77 columns of $A$ agrees with the corresponding block of $B$. Consequently
$$
 \dim U^{-1}(\operatorname{im}B)=122-(244-189)=67.
$$
The predicted 246 is false. This test alone cannot put the primitive's Cartan value in the marked span.

## Two overlapping projections of the quadratic contour

Use the unweighted scalar contour of $\operatorname{Tr}X_k^2/2$. On the odd generating field $C$, with $\theta_i$ the odd flavour coordinates, its diagonal action up to the common orientation is
$$
 \theta_i\theta_j\partial_{\theta_k}C,\qquad \{i,j,k\}=\{1,2,3\}.
$$
It removes an alternating pair and inserts one singleton after Taylor transposition. This is the quadratic case of [the short calculation](README.md#quartic-operations). The action on a zero-restriction expression is zero after restriction even when the expression is unmarked. On any possible Cartan value of $P_4$ the output in $FCCA_{12}$ must be marked. In fact its excess is one and its minimum level is 27, where **every** state is marked. One may act on the entire source multiplet and then take the lowest component of the output. If an output component were outside the diagonal marked image, the same would hold for a lowest component by the two substitutions on the polynomial quotient.

Here it is necessary to distinguish the two intermediate diagrams
$$
 FCCB\longrightarrow ECCA\longrightarrow FCCA,\qquad
 FCCB\longrightarrow FCBA\longrightarrow FCCA .
$$
We prove that the contour detects both projected columns independently. The following argument checks a specialization issue when inserted and removed slots overlap.

Let $V$ be the Taylor slot space after transposition, with three even flavours and two odd dotted slots. On the Cartan the linear substitutions generate the changes of slots. The scalar contour and its transforms span the kernel of the contraction
$$
 V\otimes\Lambda^2V^*\longrightarrow V^* .
$$
To see this, take a generic even vector $v$ with exterior parameters on its odd slots. At fixed $v$ the stabilizer of the line supplies the exterior two-forms on $V/\langle v\rangle$. Indeed the orbit starts with the two remaining even duals. Acting by the odd elementary substitutions replaces either or both by arbitrary odd duals, including a repeated odd dual. These are precisely the polarized coefficients on the quotient. A linear function $F(v)$ with values in $\Lambda^2 V$ annihilating all such operations satisfies $v\wedge F(v)=0$. It follows that $F(v)=v\wedge b$ with $b$ constant. For an explicit proof take first the part with fewest odd exterior slots. Wedging by the even coordinates is the cochain Koszul complex on three independent commuting variables, exact below exterior degree three, even with the exterior parameters as coefficients. Subtract a multiple of $v$ in this lowest part and continue in the number of odd slots. The linear degree forces each primitive to have degree zero. This proves the span claim by duality. It avoids dividing by a possibly vanishing superdimension factor.

Write $S_t V$ for the polynomial representation of diagram $t$. In ordinary stable dimension the two operations through $ECCA,FCBA$ are independent even on the contraction kernel. Separate the removed pair, the other slots and the inserted singleton into three disjoint subspaces. The first subspace supplies the alternating pair. Projecting the other slots on either intermediate diagram selects just that path. The two Pieri maps are nonzero on these components, by the multiplicity-one branching for the disjoint subspaces. Contractions of an inserted slot with the removed pair vanish in this test. On the full operation space there is one further map through the contraction, since deleting one box from $FCCB$ to $FCCA$ has multiplicity one.

For specialization move both dual slots to the output by evaluation. The three natural maps are now between
$$
 V\otimes S_{FCCB}V\quad\text{and}\quad
 \Lambda^2 V\otimes S_{FCCA}V .
$$
The common diagrams are $GCCB,FDCB,FCCBA$, each once. The alternative of increasing row four of $FCCB$ to three would require putting both alternating boxes in that row of $FCCA$. All three common diagrams survive specialization to $3|2$. Indeed in the permutation idempotent description the matrices on the multiplicities are unchanged and no common summand is deleted. Hence the three maps remain independent. Contraction onto $V^*$ is surjective, and any map vanishing on its kernel factors through it. The space of such equivariant maps is still one-dimensional by moving the remaining dual slot to the output. This proves independence on the allowed physical operations.

## Removing the two ambiguities

[contractions.hpp](contractions.hpp) takes the pair from one of two double packets or from a triple. The factors in the alternating projector normalization are $2\cdot2=4$ and $-3\cdot2=-6$. The minus sign moves the residual slot past the odd variation. In each case keep the other slots and the same plane index, insert the singleton at the front of the tail, and project onto the output through the chosen intermediate diagram.

At $FCCA_{12}$ the full Cartan multiplicity is 20 and the marked rank is 12. Project both operations modulo these 12 columns. The two resulting matrices have rank eight each and stacked rank sixteen. They kill $A$. On the preceding 67-space they each have rank one. In the elimination basis of [polarization.py](polarization.py), columns 1 and 4 modulo $A$ and the first row of each projection give
$$
 \begin{pmatrix}
 4/70875 & -4/1575\\
 0 & -16/4725
 \end{pmatrix},
 \qquad \det=-64/334884375 .
$$
Thus the common kernel on that space has dimension $67-2=65$. It equals the marked Cartan image. This proves existence and uniqueness of the lowest zero-Cartan lift for $P_4$ as well, once its quotient scale is fixed. The same calculation applies separately to the two groups. An actual identification of the two mixed lines requires more information.
