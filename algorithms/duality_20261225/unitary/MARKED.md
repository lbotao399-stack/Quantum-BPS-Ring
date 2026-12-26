# Physical relations in the unitary trace algebra

[Multiplication](README.md) · [Three colours](three.py) · [Four colours](four.py) · [Numerical record](receipt.txt)

Take the marked traces defined by scalar values on the Cartan. In $SU(N)$ it suffices to use degrees two through $N$, by polarizing Cayley–Hamilton and then acting with the supersymmetries. Use the [short contour equations](../contour/README.md) and [polynomial restriction](../contour/CARTAN.md), with the physical and weak assumptions in the [comparison](README.md#inputs). The relation space in these coordinates is the same as at tree level through $j=35$ for three colours and $j=31$ for four. In particular these are **constant kernels**, including the positions where a trace combination of zero Cartan value can still be a nonzero state.

## Keeping all physical labels

Write $t$ for a transposed Taylor diagram, $Y$ for length and $h$ for the number of boxes below its third row. The minimum level is $2|t|+h$. Keep the lowest labels
$$
 (2t_1+h,\,2t_2+h,\,2t_3+h,\,
       \#\{i>3:t_i=1\},\, |t|-Y,\,(-1)^Y).
$$
These encode the three doubled $R_i+J_L$, twice the right spin, $2J_L$ and charge conjugation on a marked input. In the full state space use the actual sign. Zero rows are implicit. The [Taylor substitution argument](../contour/RELATIONS.md#possible-mixing) extracts total lowest multiplicities at those labels by semisimplicity with the positive auxiliary form and the physical radial adjoints. No conservation of $Y$ by the interacting product is presumed.

The physical kernel of the free marked algebra lies in the kernel of its polynomial Cartan evaluation. At a lowest label where the known total marked dimension equals the polynomial rank this gives the whole kernel. Where they differ, retain *all* diagrams and lengths of that physical label, even if the proposed rank in a particular summand is zero. At four colours it is also necessary to bound the physical marked rank. Use the state count, and retain all labels of excess states over the tree marked image. At every other label the tree marked minor and the state bound already give equal ranks on the weak ray.

| Group | Marked positions with a nonzero tree kernel of restriction on their image | Other inputs at the tested labels | Empty before the last operation | Last-operation tests |
|---|---:|---:|---:|---:|
| $SU(3)$ | 25 | 25 | 4 | 46 |
| $SU(4)$ | 7 | 7 | 1 | 13 |

At three colours the separate [weak product bound](../../quantum_fortuity_20261224/CUSP.md#all-unitary-shifts-through-level-36-in-three-colours) is used. The four empty inputs are $BBBBB_7,BBBBBA_7,BBBBBAA_7,BBBBBAAA_7$. At four the empty input is $BBBBBB_9$. A cubic hook cannot fit in width two and the length is odd.

## Deriving the upper bounds

At a nonbasic position keep the last operation formal. It appends one slot by simultaneous translation or a horizontal strip by multiplication by a scalar trace of degree two, three or four as available. For a translated factor move its translations to the outside by Leibniz, then move all occurrences of the resulting multiplier to the last position. The parents have strictly smaller Taylor degree and their minimum level is strictly lower. An exact relation on a lowest copy holds on all its substitutions, including those needed in a restriction to a subdiagram.

Divide the formal columns by the [universal graded commutators](../../su_quantum_20261221/RELATIONS.md#last-operations). Translations anticommute, multipliers commute, the fully symmetric component of one translation on a scalar trace vanishes, and every iterated commutator of translations with a multiplier is multiplication by its differentiated trace. It therefore graded-commutes with a further multiplier. The computation includes four translations on a factor. With at most three it left
$$
 \begin{array}{rcl}
 CBBBBAAA_7&:&30-11-18=1,\\
 CCBBBAA_7&:&74-35-38=1.
 \end{array}
$$
The fourth commutator gives the twelfth and thirty-sixth identities respectively. This is a new relation in each of those tests. It does not lower the state dimension.

The arithmetic uses the [path and field construction](../../su_quantum_20261221/RELATIONS.md#rational-rank-bounds). A diagonal unit minor reaching the known tree image rank gives a basis over the local ring. At a deficit, independent universal relations reaching the complementary rank give a free quotient with the tree rank. Extend the diagonal rows to an annihilator basis of these relations. Extra basis vectors have zero restriction, so pad only the **diagonal** part of their outgoing matrices with zeros. All formal incoming matrices must be reconstructed at each new deficit. This gives unit minors of rational relation matrices. The exact ranks for lower finite images are those of the [three-colour](../../su3_window_20261221/level35/RANKS.md) and [four-colour](../../su4_window_20261221/level31/RANKS.md) censuses.

All generated relations are universal or follow from the already fixed lower kernels. They consequently hold at the physical coupling. Within each summand they give an upper bound equal to the tree image dimension. The sum of the bounds is attained, by the weak marked count or persistence of the tree minors. Thus there is no further relation mixing summands. On a connected regular set the [two-scalar connection](../contour/SCALAR.md) continues each fixed homogeneous relation. This step works separately on each summand before taking the physical sum.

## A maximal unitary collision inside the signed groups

At $SO(9)$ and $Sp(4)=USp(8)$ let the four planes have a common nonzero scalar eigenvalue. The commuting Lie algebra has a traceless four-colour block and a free centre. Restrict the defining traces to the block and its negative transpose, with the extra zero entry in the orthogonal case. Even scalar traces restrict to **twice** the trace on the block including its centre. The defining form likewise restricts to twice the defining form there. All subsequent operations are taken on this expression, with the same inherited form. This conclusion about marked expressions applies to physical restriction if the [horizontal vacuum matching assumptions](../contour/VACUUM.md) hold for this Levi, including compatibility with the marked descendants. For the ordered comparison use the [corrected map](../../centralizer_20261222/RANK.md).

Consider the two zero-Cartan [signed axes](../mixed/line/README.md) of type $FECB_{14}$. Their excess $|t|-Y$ equals two. Each free singleton consumes one slot and one unit of length. A free higher jet consumes at least two slots, one unit of length, and at least one unit of excess. Hence every interacting type is a subdiagram with excess at most two, including in the term of free degree zero. The centre is retained, with arbitrary scalar background and every free jet. Below level 32 no four-colour marked deficit occurs at these excesses. The only additional diagrams and ranks are

| Diagram | $Y=|t|-2$ | Last columns | Relations | Marked and diagonal rank | Ranks at $Y=|t|-1,|t|$ |
|---|---:|---:|---:|---:|---:|
| $EECB$ | 13 | 279 | 269 | 10 | 0, 0 |
| $FDCB$ | 13 | 597 | 575 | 22 | 0, 0 |
| $FEBB$ | 13 | 500 | 468 | 32 | 0, 0 |
| $FECB$ | 14 | 786 | 762 | 24 | 0, 0 |

Here no upper bound from an uncomputed higher cohomology is used. The last-operation matrices give rational upper bounds, and diagonal minors give the equal lower bounds. Induct up the four rows including the two higher lengths. A zero-Cartan recipe restricts to a polynomial vanishing on the full unitary Cartan together with its centre. The free monomials are independent there, so every interacting coefficient is zero by injectivity on its marked subspace.

Thus **both axes go to zero** at this collision. The [other maximal collision](../contour/CASCADE.md) sees just the second axis. Neither restriction determines the missing ratio at finite coupling.
