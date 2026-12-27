# What fixes the Cartan value of the opposite-sign primary?

[Rank jump](ZERO.md) · [Marked relations](MARKED.md) · [Projection matrices](projected.cpp) · [Return check](projected.py) · [Results](receipt.txt)

In $SU(3)$ take a lowest physical lift of the negative class at $GDD_{10}$. Lowest means annihilated by the substitution and translation lowerings, using the [radial adjoints](../../quantum_fortuity_20261224/CUSP.md#how-to-exclude-arbitrarily-small-additional-product-coefficients). Use the [polynomial restriction](../contour/CARTAN.md) on the complete class. The result is an actual polynomial in the free Cartan jets. It intertwines both sets of operations, using the quadratic moments for the lowerings.

At $(R_i+J_L)=(7,4,4)$, $2J_L=5$ and zero right spin, changing the number of dotted pairs changes the polynomial length. Charge conjugation on diagonal letters is minus the identity. Only $FCCB_9$ survives the sign and diagram tests. Its 178 diagonal copies contain 81 marked copies. A priori this leaves 97 coordinates.

## Six constraints and two predictions

The allowed positions are determined by [the diagrams](products.py), retaining the sign at each position. For the first three rows below remove one Taylor slot by the lowering. For the others append the quadratic row. At all six of the first outputs **every** physical copy at the same lowest labels is marked, with no hidden marked copy. This checks all changes in dot count. At the last two outputs an unmarked copy is present. Do not impose the last two constraints.

| Output | All diagonal | Marked | Rank on all inputs before the marked quotient | Rank into quotient | Additional constraints | Free modulo 81 |
|---|---:|---:|---:|---:|---:|---:|
| $ECCB_9$ | 37 | 24 | 36 | 13 | 13 | 84 |
| $FCBB_9$ | 94 | 58 | 84 | 35 | 32 | 52 |
| $FCCA_9$ | 46 | 31 | 43 | 15 | 9 | 43 |
| $FECB_{11}$ | 128 | 115 | 110 | 13 | 9 | 34 |
| $GDCB_{11}$ | 256 | 197 | 178 | 53 | 28 | 6 |
| $FDCBA_{11}$ | 403 | 327 | 158 | 57 | 5 | 1 |
| $GCCBA_{11}$ | 488 | 337 | 170 | 83 | 1 | — |
| $HCCB_{11}$ | 274 | 173 | 178 | 97 | 1 | — |

The displayed ranks are computations over each of $\mathbb F_{251}$ and $\mathbb F_{239}$. For the upper bound one uses only the joint minor of order $13+32+9+9+28+5=96$. For the last two predictions test each row separately on the space left by the first six. The joint minor has order 97 for **either** choice. The prefix, permutation and Cartan pivots lift as in the [rational rank argument](MARKED.md). Thus the ranks of the partial matrices need not be assumed exact over the rationals.

Here is why these projections are admissible even when the projected output is first reached on a differentiated factor. Use the entire source under the forward substitutions, and all corresponding quadratic slots. Polynomial Taylor powers split by permutation idempotents. The maps into each indicated summand are the nonzero one-box or horizontal-strip Pieri projections on the slot spaces times a map on multiplicities. All displayed diagrams survive at three even and two odd slots in the transposed model. For lowering, move the removed dual slot to the output by evaluation. The resulting map uses only polynomial powers. Restriction of a product of a whole substitution multiplet lies in the restricted cohomology. In the polynomial quotient, each lowest copy has the physical labels of its compact bottom. A nonzero unmarked output would therefore require an unmarked lowest copy at those labels. Equivalently the image of physical restriction modulo marked polynomials is a quotient of the unmarked representation. The same test applies to each of its lowest multiplicities. This uses the symmetry and restriction laws on the full multiplets before truncation. All their tested bottoms and their lowerings are within the cutoff.

## The line is occupied

The [full compact injection](ZERO.md) excludes an entirely marked Cartan value. Indeed if the value were marked, subtract the corresponding $FCCB_9$ lift. The subtraction is lowest under the substitutions. The marked map on each of the three lower outputs is injective on the diagonal, so the subtraction can also be taken lowest under translation. The quadratic product in the $(8,5,4)$ channel is then a marked class of zero diagonal value. The marked compact map there is injective. This contradicts rank 560 on the original 560 inputs.

Consequently the bound
$$
 178-81-96=1
$$
is attained. These operations fix the Cartan value up to a scale and the 81 marked additions. At any two couplings satisfying the rank tests one can scale and add a single marked lowest class to make the two values identical. This uses the injective lower outputs just as above. The two independent tests at $GCCBA$ and $HCCB$ predict nonzero images outside the marked diagonal. Their physical labels are the same as those of $HDDA_{12}$ and $IDD_{12}$ in the opposite sign to the even length. These are two channels of the **same** primitive.

## Checking the contraction

In the [slot convention](../../g2_d2_20261219/FRAMES.md) an alternating packet with $i$ slots has one increasing path with embedding coefficient one. Use the [right contraction](../../su_windows_20261220/PROOF.md#taylor-lowering) times $i-1$. Selecting the final slot after alternation gives $i$ equal contributions, hence $i(i-1)$. A packet with one slot contributes zero. The [implementation](lowering.hpp) selects each equal packet, splits off the last slot by the embedding coefficient of the vertical strip, and moves that slot past the spectator packets before projection. Moving the acting packet to the front and its remainder back gives the two Koszul signs using packet parity $i-1$. For a double, the remaining singleton joins the symmetric prefix via its dual projection.

An independent check uses the operator formed by lowering and then translating back, contracted over all Taylor slots before specialization. On a vertical strip of $r$ boxes added to a lowest diagram at total degree 14 its eigenvalue is
$$
 13r-\binom r2-
 \sum_{\substack{x\ \text{in the added vertical strip}}}
       \operatorname{content}(x).
$$
Here content is column minus row. The [lowering composite](../../su_windows_20261220/PROOF.md#taylor-lowering) subtracts all exchanges between the old and new slots. They are the difference of the total transposition sums after and before addition, minus the internal sum on the exterior power, whose eigenvalue is $-\binom r2$. The [independent diagonal character](../../su3_window_20261221/level36/data/su3-36-cartan.jsonl.gz) gives the following eigenvalues and multiplicities. Both direct characteristic polynomials agree.

| Eigenvalue | 0 | 8 | 13 | 15 | 20 | 22 | 24 | 27 | 30 | 33 | 37 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Multiplicity | 56 | 19 | 35 | 16 | 10 | 3 | 14 | 16 | 1 | 3 | 5 |
