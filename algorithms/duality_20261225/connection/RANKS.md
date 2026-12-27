# All orders from one coefficient matrix

[Question](../RANK_TEST.md) · [Charge](README.md) · [Identity quotient](../../relative_division_20261223/README.md) · [Exact implementation](ranks.py) · [Tests](CHECKS.md)

## State maps

Fix the conserved charges on the complete relative complex. Grade each space by the number of minus dots. Write $D$ for one arrow of $\mathbf Q$. Its block from grade $i$ to grade $j$ is
$$
 D_{ji}(\hbar)=\hbar^{j-i}D_{ji}(1).
$$
Indeed $Q_n$ adds $n$ of each dotted label. Antisymmetry, finite-colour relations, derivatives and changes among multiplicity bases preserve the labels. This evaluates a **finite polynomial** at one over the coefficient field. No series is evaluated. The native coefficients of all kernels have to be included before doing so.

Let $R(i,j)$ be the rank of the submatrix of $D(1)$ on columns of grade at least $i$ and rows of grade at most $j$. Then the multiplicity from $i$ to $j$ at order $j-i$ equals
$$
 \boxed{R(i,j)-R(i+1,j)-R(i,j-1)+R(i+1,j-1).}                         \tag{1}
$$
In particular the entire profile is obtained in one elimination. The calculation is the rank-profile form of filtered column reduction.

Process columns by decreasing input grade. In each column cancel its first nonzero row, in increasing order of output grades, whenever this row is an earlier pivot. Otherwise mark the row and stop after normalizing. Keep all column operations, including those giving zero columns. These operations preserve the decreasing flags (span of grades at least a given value). Replace each pivot vector of the output coordinate basis by the normalized corresponding column. The resulting basis is triangular in increasing row order with diagonal one. In the two new bases the matrix is a partial permutation. On restricting to the source flag and projecting onto the output modulo grades above $j$, both changes of bases induce isomorphisms. Thus $R(i,j)$ counts exactly the pivots in the rectangle. Differencing gives (1).

To lift a change of bases, multiply the part of a new grade-$i$ vector in grade $d$ by $\hbar^{d-i}$. Both bases and inverses lift regularly since $d\ge i$. Lifting respects composition by addition of exponents. Every pivot is now the single monomial $\hbar^{j-i}$. This gives the elementary divisors and the two grades, with all solutions of the earlier equations included. In a complex the incoming image lies in the free kernel spanned by the unmatched input columns, as does its saturation. One may continue on this kernel and on the quotient by the saturated image. Equivalently compute both incident profiles on the original spaces and subtract their matched ends grade by grade. This works since a kernel has the induced flag, a cokernel the quotient flag, and $D^2=0$. The number of unmatched directions of each grade is the number of leading free classes there. At positive order the matched ends give exactly the pairs removed by the corresponding induced differential. For the [undivided physical charge](README.md#physical-consequences) add one to each order.

The proof of (1) works even with negative shifts and arbitrary integer grades, over the Laurent field with the two original lattices specified. Equivalently add a common power to make the matrix regular, then subtract it from every recorded order. This extension is useful at the [weak cusp](../interior/POWERS.md).

## Protected product zeros

Keep the [universal-generation hypotheses and notation](../../relative_division_20261223/README.md#hypotheses). At one, let $S$ consist of the columns of the middle identity space $I$ and all incoming columns. Apply the same output reduction with **no restriction** on the ordering of the spanning columns. Take its nonzero normalized columns with the grades of their pivot rows. This is an adapted basis for the column space with the induced flag. Its homogeneous lift is a basis for
$$
 J=\operatorname{sat}(I+D_{\rm in}C).
$$
Indeed after inverting $\hbar$, rescaling every ambient row by its grade power and every original column by the inverse source power restores the original generating matrix. The lifted basis spans the same Laurent subspace. It is part of a regular basis of the whole ambient space by triangularity and hence generates the intersection with the regular lattice. This proves the saturation assertion. The identity spaces use homogeneous bases, and $D J$ lies in the next identity space, which is itself saturated. Thus the output coordinates can stay in the larger space.

Compute (1) for $D(1)$ on this basis. Equivalently, writing $P_{<i}$ and $P_{\le j}$ for the indicated input and output coordinate projections, use
$$
 R_J(i,j)=
 \operatorname{rank}\begin{pmatrix}P_{<i}S\\ P_{\le j}D(1)S\end{pmatrix}
 -\operatorname{rank}(P_{<i}S).                                      \tag{2}
$$
This subtracts the independent conditions on the coefficients of $S$ needed to lie in the source flag. Redundant spanning columns cancel out. By the [connecting quotient](../../relative_division_20261223/REVIEW.md) the **positive** powers are exactly the finite positive orders of the marked map into torsion-free cohomology. The units of the two matrices need not coincide. The free cokernel of the product map has dimension
$$
 \dim(\operatorname{im}D(1)\cap I_{\rm out})-\operatorname{rank}D(1)S .
$$
A named product still requires its actual representative to determine its own divisibility.

For example let $z_1,z_2$ denote two basis vectors of grades 1 and 3. An incoming column $\hbar z_1+\hbar^3z_2$ and a marked column $\hbar z_1$ give, after state saturation,
$$
 z_1=-\hbar^2 z_2,\qquad \hbar z_1=-\hbar^3 z_2 .
$$
This changes a simple zero into a triple zero. In contrast, an incoming column $\hbar^3 z_1$ on an output of grade three removes a simple zero on that line altogether. The latter example can be taken identical through order two to a problem with no such incoming column.

## A closed profile for the orthogonal Pfaffian pencil

Use the [binomial array](../../orthogonal_descent_20261219/ALL_POWERS.md#two-adjacent-determinants) with $c,d$ positive, $a=\lceil c/2\rceil$ and $m=c+d-1$. Its inputs have grades $-r$ for $a\le r\le 2a-1$ and the outputs grades $-s$ for even $0\le s\le 2a-2$. Its entries are
$$
 \hbar^{r-s}[x^{r-s}](1+2x)^{2r-c}(1+x)^{m-r}.
$$
Every even $r$ pairs with $s=r$. Every odd $r$ pairs with $s=2a-1-r$. Thus the positive orders are precisely
$$
 2a-1,\quad 2a-5,\quad 2a-9,\quad\ldots\quad\text{while positive},
$$
each once, independently of $d$. This is the profile of **these rows**. More identities can lower the orders in the actual theory as [the fourth-order family](../../so_d4_20261220/PROOF.md) demonstrates.

Here is a direct integer proof. Write $\delta=2a-c$. In the coefficient residue the input dependence after the first input is the successive power of
$$
 \frac{(1+2x)^2}{x(1+x)}=4+\frac1{x(1+x)} .
$$
Subtracting the four in the powers is a unit triangular change on every prefix $a\le r\le b$. At one the transformed entries are
$$
 [x^{r-s}](1+2x)^\delta(1+x)^{m-r}.
$$
They count directed paths from $(r,-r)$ to $(m+\delta,-s)$, stepping right with height increment zero or one. In the extra last step when $\delta=1$ an upward move has weight two. All weights are positive. A minor with increasing $r$ and increasing $s$ counts disjoint paths in that order. Exchanging tails at the first intersection cancels the intersecting families. A later start is strictly below every earlier path at its starting abscissa, so a disjoint family has the stated order.

For the output window $s\ge s_0$ with $s_0$ even, drop the zero rows $s>b$. Put $k$ equal to the smaller of the remaining row count and $b-a+1$. Use the last $k$ starts, beginning at $r_0=b+1-k$, and the first $k$ outputs, beginning at $s_0$. For $k>0$ the path numbered $i=0,\ldots,k-1$ can rise for its first $r_0-s_0-i$ steps and then stay level. Indeed the last output is at most $b$, and
$$
 2r_0-s_0\le 2a\le m+\delta .
$$
The first inequality follows from $r_0=a$ if all starts are used, and otherwise $2r_0-s_0$ is $b$ or $b+1$. The paths are disjoint since later starts are lower and use fewer upward steps. This proves rank $k$ in every rectangle. An even new start therefore takes the new output $s=r$. An odd one takes the largest unused even output, which is $2a-1-r$. This also gives a positive-minor proof for both adjacent determinants.

## Actual finite-colour bands

[The code](bands.py) rebuilds the [identity matrices](../../so9_sp4_marked_20261221/REMAINDERS.md#projection-and-exact-rank-tests) on the displayed transposed Taylor types, in order of increasing minus dots. Use the split on each diagonal and the pair between neighbours. The direct second matrix vanishes by the five-slot bound on the input of Taylor excess two. The old computation solved the middle equation in the entire kernel and projected the result against the terminal left kernel. The [new calculation](bands.cpp) instead factors one matrix per band by (1), preserving the original row priority during pivoting.

| Theory | Band | Rows by columns | Diagonal counts | First orders | Second orders |
|---|---|---:|---:|---:|---:|
| $SO(9)$ | EEEA, DDDBA, CCCBBA | $8848\times15950$ | 4043, 2729, 185 | 0, 0 | 1 |
| $SO(9)$ | FEE, EDDB, DCCBB | $7553\times12835$ | 2398, 3108, 407 | 0, 0 | 1 |
| $Sp(4)$ | DCCBB, CBBBBB | $1034\times1639$ | 785, 25 | 0 | |
| $Sp(4)$ | FEE, EDDB | $8150\times14639$ | 2589, 3859 | 1 | |
| $Sp(4)$ | GFC, FEBB | $13920\times22846$ | 6139, 4448 | 1 | |

These are results in **each** of the fields of orders 251 and 239. For the rational ranks, uniqueness of the intermediate projected types and the interpretation as product divisions, use the linked characteristic-zero arguments there. A vanishing finite-field minor alone gives no rational upper bound.

For the first row an uncompressed three-power calculation on the same band would have size $26544\times47850$ at the last truncation. This changes the dense entry count from 1,270,130,400 to 141,125,600. No factor of nine is asserted for elapsed time or for an implementation already exploiting the zero blocks. The [independent series tests](CHECKS.md) include tilted and late incoming columns, zero columns, negative shifts and competing pivots.
