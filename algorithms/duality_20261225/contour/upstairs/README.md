# A test from one rank higher of the fifteen mixed products

[Question](../UPSTAIRS_TEST.md) · [Dimension test](../UPSTAIRS_BOUNDS_TEST.md) · [Rank-four ratio](../FOURIER.md) · [Two successive restrictions](../CASCADE.md) · [Checks](CHECKS.md)

Consider the rank-five signed algebras of $SO(11)$ and $Sp(5)=USp(10)$. Work first in the [ordered relative theory](../../../n4_d2_20261219/WARD.md) over the Laurent field in the loop variable. A marked expression is a polynomial in protected defining traces and their translations. The two [rank-four axes](../../mixed/line/README.md) at $FECB_{14}$ are ordered as in the [basis file](../../mixed/line/basis.txt). Denote their coordinates by $(x,y)$. Here $A=1,B=2,\ldots$ encode transposed Taylor rows and a subscript is the letter count. Use level $j=2(E+J_L)$ with energy $E$ and left spin weight $J_L$. Each of the two axes carries a fifteen-dimensional flavour representation.

Removing four singletons from a marked expression at $HEEB_{18}$ of zero Cartan value at rank five can produce **every** direction $(x,y)$. There is a preimage of $(1,0)$ on which every other component of the restriction vanishes, including the constant term. At the same time the actual level-42 product of the first rank-five primitive with two scalar quadratics has a component which restricts to the nonzero rank-four mixed line. Thus even recording the remaining components of this one-plane map does not impose $609x+940y=0$ on the marked recipes. This distinguishes two possible questions about the weak-coupling [ratio](../FOURIER.md) and the [ten products](../../scalar/QUADRATICS.md) invisible on the two-plane quotient measurement.

## Marked dimensions

The dimensions below are multiplicities in one Taylor type, before expanding flavour weights. The two middle columns of measurements count independent diagonal rows and the rank increase on including the indicated lower projections. The last column uses only generated relations.

| Type | Level | Universal | Diagonal rows | Additional rows | Identities |
|---|---:|---:|---:|---:|---:|
| $HECB_{16}$ | 38 | 1,844 | 1,555 | 2 | 287 |
| $HEEB_{18}$ | 42 | 2,416 | 1,514 | 6 | 892 |

At $HECB$ the bounds meet. The marked multiplicity is 1,557 and precisely two independent copies vanish on the diagonal. At $HEEB$ the marked multiplicity lies in $[1520,1524]$. In particular the prediction of 896 generated identities has **not** been established. We give six explicit, independent zero-Cartan copies, without assuming the rational diagonal rank equals the modular row count. The minima of the two inputs have flavour rows $(5,2)$ and $(5,2,2)$ after removing four determinants. They have dimensions 42 and 10.

For the first row use removal of a free pair to rank four at $FECB_{14}$. The [two integer witnesses](HECB-16.txt) give zero on all 3,063 rational diagonal rows. Modulo 251 their two projected columns are
$$
 \begin{pmatrix}23&70\\0&93\end{pmatrix},
 \qquad \det=131\pmod {251}.
$$
The nonzero determinant proves that over the rationals a linear combination has specified coordinates $(1,0)$. We use that combination below. A zero entry of this residue matrix alone would not identify a rational axis.

For the second row remove a quartet of singletons to $FECB,FEE,HEC,EEEA$, each of length fourteen. The additional ranks are $2,2,1,1$ and their joint rank is six on the [six integer witnesses](HEEB-18.txt) with zero on all 2,359 rational diagonal rows. The two $FECB$ rows already have rank two there. The next argument proves a stronger statement about the entire map.

## A change of only the first coordinate

Take the $HECB$ combination giving $(1,0)$. With positive free length any nonsingleton leaves excess $2J_L$ at most one in the interacting factor. Through the required levels this factor injects on the diagonal. For singletons use the horizontal-strip rule and the [list of lower zero-Cartan types](../labels.txt). After a pair the possible outputs are
$$
 FECB,\ GDCB,\ HCCB,\ GECA,\ HDCA,\ HEC
$$
at length fourteen. After a quartet there is $HCC_{12}$. No other positive degree contributes. All the multiplicities have dimension one except the two coordinates at $FECB$.

Consider further removal of a pair from each length-fourteen result. At $FECB$ the pure first axis vanishes on every such measurement by [the two-stage calculation](../CASCADE.md#what-one-plane-cannot-see). For each of the other five types the following diagram at rank three is an injective test on that one-dimensional multiplicity. The [minors](CHECKS.md) establish nonvanishing of each second map. Exchanging the two free planes must preserve the total answer. In the stated order the independent rows of the exchange minus the identity on the remaining columns are
$$
\begin{array}{c|c|c}
\text{rank three} &\text{remaining intermediate columns}&
  \text{exchange minus identity}\\\hline
 EDCB&GDCB&5/3\\
 FCCB&HCCB&5/2\\
 FDCA&GECA,HDCA&\begin{pmatrix}5/12&25/12\\8/9&-8/9\end{pmatrix}\\
 GDC&HEC&77/45 .
\end{array}
$$
The two-column determinant is $-20/9$. The path coefficients are [computed over the rationals](exchange.py). Each row eliminates the indicated columns after the previous eliminations. For the last quartet to $HCC$ followed by a pair to $FCC$, exchange the pair and quartet. Every intermediate of the other order has zero second step, and the coefficient from $HCC$ to the row through $FECB$ is $275/72$. The second map on $HCC$ is also injective. This kills the last possibility.

The constant term is a zero-Cartan marked expression of type $HECB$ at rank four. All its positive measurements to three vanish. To see this, take the positive degree first, and then the constant term. Only $FECB$ on the first axis could contribute, and its constant restriction also vanishes. The [joint measurement at four](../origin/README.md#two-measurements-with-complementary-ranks) is injective on $HECB$. This proves that the constant term is zero.

Multiply this rank-five combination by the defining quadratic $L/2$ in the plane-power convention. Project on the horizontal strip $HECB\to HEEB$. The interacting quadratic kills the entire first axis by the [scalar annihilator](../origin/README.md). This applies also to its dotted components in the separated map. Indeed the whole marked Taylor product with the scalar pair has zero diagonal, and vanishes under every further separation because the first axis does. The joint tests apply in all relevant channels containing $FECB$ inside $HEEB$, namely $HECB,GEDB,FEEB$ at length sixteen. The free quadratic simply appends another pair to the free pair. Their union from $FECB$ to $HEEB$ is horizontal. Its coefficient is one because the embeddings on each strip sum to one and the projection has all entries one. Hence the required pure first coordinate is attained at $HEEB$, with no other components. A nonzero second coordinate exists independently by the witness test.

## What happens to the primitive itself

Use $P_5$ for the [zero-Cartan primitive](../../support/README.md) at 34. Write $u,v,w$ for the auxiliary flavour slots of the quintic and two scalar quadratics, respectively, suppressing four determinants. The highest vector of the missing $(5,2,2)$ is
$$
 u_1^3\det(u,v,w)^2 .
$$
Keep four scalar slots on the first separated plane at the covector with entries $(1,0,0)$. If both quadratics go to that plane the alternating determinant vanishes. With both interacting the primitive alone leaves level 26 at rank four, where the zero-Cartan coefficient is zero. With one free quadratic the [coefficient of the primitive](../../scalar/FIVE.md#keeping-the-first-separated-plane) gives $cP_4$ on two of its symmetric slots, with $c$ a unit. Any additional zero-Cartan marked term at 30 comes from $HCC_{12}$ and its first row is too long to reach $FECB$ after multiplication.

Set $v$ to the free covector. Neither determinant can supply another first direction. In extracting two of the quintic slots the ratio is $\binom32/\binom52$. The free defining trace contributes two, and exchanging the two quadratics gives an equal contribution. The remaining coefficient is
$$
 2\cdot 2c\,\frac{\binom32}{\binom52}\,
      u_1(u_2 w_3-u_3 w_2)^2
 =\frac{6c}{5}\,u_1(u_2 w_3-u_3 w_2)^2 .
$$
This is a nonzero polarization of the rank-four $(3,2)$ product, on the [ordered line](../../mixed/RIGID.md) $(940,-609)$. Irreducibility proves that all ten products are independent as states. [The two-gaugino argument](../../scalar/TWO_DOTS.md#five-planes-and-above) independently proves the stronger independence of all 441 quadratic products. Neither test decides whether the ten survive modulo the marked span at rank five.

## Physical scope

For a physical interpretation of the marked test require the [short Ward identities](../README.md), [scalar and marked restriction](../VACUUM.md) through the indicated weights, and the lower [physical relation spaces](../RELATIONS.md) and [annihilator hypotheses](../origin/README.md#hypotheses-and-scope). For the primitive calculation additionally require its existence with nonzero descent and the [full matching hypotheses](../FLAT.md). The ambiguity exhibited here is a linear ambiguity of this measurement. It does not construct a different physical multiplication, determine a Fourier coefficient or provide an instanton lift.
