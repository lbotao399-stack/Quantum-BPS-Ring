# The full perturbative charge from its maximal dotted shifts

[Question](../PERTURBATIVE_TEST.md) · [Cap calculation](CONTACTS.md) · [Physical product](PRODUCTS.md) · [All cubic trees](BINARY.md) · [Sharp degree](RIGIDITY.md) · [Fixed rank](FIXED.md) · [State and product orders](RANKS.md) · [Instanton sectors](SECTORS.md) · [Tests](CHECKS.md)

In undeformed four-dimensional $\mathcal N=4$ super Yang–Mills take the physical supercharge $Q=Q^4_-$ on the complete face saturating the free bound. Its coefficient with **maximal** increase of the two dotted counts was identified by [the jet current calculation](../../n4_current_20261221/README.md). The issue here is whether a smaller increase, possibly negative, can give an additional perturbative differential.

Under the [local Ward and subtraction hypotheses](CONTACTS.md#ward-equation-and-hypotheses) and the hypotheses of that current calculation, there is a single regular matrix of basis columns $F$ in each charge block with $F(0)=1$ and vanishing linear term such that
$$
 \boxed{\displaystyle
 F^{-1}QF=\frac{g_{\rm YM}}{4\pi}
 \sum_{\substack{n\ge0\\\text{ordered kernels}}}
 \left(-\frac{\mathrm i g_{\rm YM}}{8\pi}\right)^n Q_n .}
 \tag{1}
$$
Here $\mathrm i^2=-1$, $Q_0$ is the bracket split and $Q_n$ are the [native ordered actions](../../n4_d2_20261219/WARD.md#the-ordered-integral) with the invariant form of the given algebra. The result applies to simple $SU(N)$ for $N\ge3$, $SO(2r+1)$ and $Sp(r)=USp(2r)$ for $r\ge2$, and to the other simple algebras covered by the [quadratic colour test](../../n4_current_20261221/PAIR.md) with the same current inputs. Each sum in (1) is finite at fixed charges. The change of coordinates can be an infinite **formal** series. The radial metric must transform with it.

Use the compact metric throughout (1). When reading the older orthogonal path tables with twice the skew projector, insert the [factor $1/2$ per edge](../../orthogonal_current_20261220/PHYSICAL.md#operator-comparison) before using the coefficient. In particular their first action has physical multiplier $-\mathrm i/(64\pi^2)$ at second power. The order of a nonzero differential is unchanged by this conversion.

## Why the equation has no obstruction

Write $g=g_{\rm YM}$. Let $e=2J_L$, with $J_L$ the left spin weight, and $n_+,n_-$ the total dotted counts of the [jet frame](../../su3_primary_20261220/CHANNEL.md#complete-cochains). Call their common change $s$ for an operation preserving the dotted magnetic weight. The [cap calculation](CONTACTS.md#the-residue-on-the-face) gives
$$
 g\partial_g Q=QB-BQ,\qquad
 B_0=e-(n_++n_-)/2,\qquad
 [g^m,s] B=0\quad(m>0,\ |s|>m-2).
 \tag{2}
$$
The bracket on the last term extracts a coefficient and a shift. The scalar current connection is included in $B$. On a grade-preserving matrix of shift $s$, right multiplication by $B_0$ minus left multiplication is $s$ times the matrix. For a charge lowering $e$ by one the difference is $1+s$.

Seek $g\partial_g F=F B_0-BF$ with $F_0=1$, using subscripts for coefficients here. This gives
$$
 (m-s)F_{m,s}=
 -\sum_{\substack{1\le k\le m\\\text{connection orders}}}
 [B_k F_{m-k}]_s .
 \tag{3}
$$
Inductively the right side is supported on $|s|\le m-2$. Shifts add, and every summand contains at least one positive-order factor. Set $F_{m,m}=0$. Everywhere else divide by the nonzero integer $m-s$. In particular the denominator on the support is at least two. This gives the unique solution with the stated vanishing resonant entries. Its inverse obeys the same support bound by the geometric series. Colour identities are homogeneous in letter content and thus in dotted counts. All operations in (3) descend to the quotient by those identities. The calculation takes place on cochains before passing to kernels, images or products.

Let $Q'=F^{-1}QF$. Differentiating with the order of the factors unchanged gives $g\partial_g Q'=Q'B_0-B_0Q'$. Hence
$$
 (m-1-s)[g^m,s]Q'=0.
$$
The physical jet count gives $s\le m-1$ in $Q$ itself. Every positive-order contribution of either frame factor falls short of its own power by at least two. Thus
$$
 [g^m,m-1]Q'=[g^m,m-1]Q .
$$
The current theorem now gives (1). This excludes lower shifts as independent obstructions at **every** order where the inputs hold. It does not set them to zero in the original physical frame.

For example $B_2$ preserves dotted counts and $F_2=-B_2/2$. At order three the coefficient of shift zero in the original charge is
$$
 [g^3,0]Q=\frac{Q_0B_2-B_2Q_0}{8\pi}.
$$
Indeed conjugation adds its negative. The coefficient at shift two is untouched and equals $-Q_2/(256\pi^3)$. At the next order write $D=Q_0/(4\pi)$ and $L=-\mathrm i Q_1/(32\pi^2)$. For $s=-1,1$ the discarded part of the **original** charge is
$$
 [g^4,s]Q=\frac{D B_{3,s}-B_{3,s} D+
 \mathbf 1_{s=1}(L B_2-B_2 L)}{3-s}.
$$
No inverse of $Q_0$ or of an anomalous dimension appears.

## Physical consequences

For the divided charge $(4\pi/g)Q$ use the regular power series parameter $\hbar=-\mathrm i g/(8\pi)$ of (1). Conjugation is filtered and induces the identity at order zero. It therefore identifies the successive obstruction maps including all homogeneous freedom in earlier lifts. In particular for $Q_0 X=-Q_1 U$ on a first survivor $U$, the original-frame lift through the first correction can be taken to be $F(U+\hbar X)$. The coefficient of $g^3$ in its undivided charge is
$$
 -\frac{Q_2U+Q_1X}{256\pi^3}.
$$
Changing $X$ by a classical cycle adds a first image. Dropping $Q_2$ can leave a noncycle, as in [the three-trace example](../../n4_d2_20261219/README.md#direct-action).

On the [three-colour undotted sources](../diagonal/README.md), the following are consequently **perturbative** dimensions for the specified leading weights. The first three entries of a weight are the flavour counts, the next two the dotted counts and the subscript the letter count. The sign is charge conjugation by minus transpose. The level is $j=2(E+J_L)$ for energy $E$ on the bound.

| $j$ | Source | Signs | Classical | After first | After second, final |
|---:|---|---|---:|---:|---:|
| 62 | $(15,8,8;0,0)_{18}$ | $-$ | 97 | 63 | 63 |
| 64 | $(16,8,8;0,0)_{19}$ | $+$ | 113 | 79 | 78 |
| 66 | $(17,8,8;0,0)_{20}$ | $-$ | 121 | 87 | 86 |
| 68 | $(18,8,8;0,0)_{21}$ | Both | 716 | 682 | 681 |
| 70 | $(19,8,8;0,0)_{22}$ | Both | 844 | 810 | 809 |

These are projections to undotted leading terms, with corrections in the full face. The [independent second images](../diagonal/EARLIER.md#flavour-counts) give at least $45,55,270,330,396,468,546$ pairs respectively at levels $64,66,68,70,72,74,76$ before additional translations.

A pair of order $r$ for the divided charge has order $r+1$ for the physical charge. At a fixed conserved weight take the matrix on the corresponding survivor page, with the positive form induced by orthogonal reduction of the free form. A nonzero singular value $\sigma$ of the induced $d_r$ in native normalization gives a leading positive eigenvalue of the radial operator $2\{Q,Q^\dagger\}$ with coefficient
$$
 [g^{2r+2}]\,2\{Q,Q^\dagger\}\big|_{\rm pair}
 =\frac{2\sigma^2}{(4\pi)^2(8\pi)^{2r}}\,1_{\rm pair}
$$
in its leading singular basis. Here $Q^\dagger$ is the physical radial adjoint. Split off the positive eigenspace of the leading anticommutator, restrict to its invariant complementary graph and divide the restricted charge by one power of $g$. Repeat as in [the finite mixing equations](../../su3_primary_20261220/WARD.md#the-finite-mixing-equations). At each step the graph lifts implement the cochain equations with zero residual through the preceding power. Orthogonal projection removes images and identifies the limiting form. This proves the formula and explains why a regular change equal to one at the origin suffices. It does not determine higher corrections to the metric.

In particular the indicated $SU(3)$ pairs leave the bound at sixth power. Under the corresponding full-face inputs any further nonzero $d_r$ in the ordered theory gives a physical perturbative pair by the same rule. There is an unbounded family. Apply the [two-plane comparison](../../higher_direct_20261224/PLANES.md#unbounded-orders-without-a-minimality-assumption-on-1) and [shortened input](../../higher_direct_20261224/SHORTER.md#consequences) with all their algebraic assumptions. For every integer $a\ge3$ some $1\le k\le a$ gives
$$
 SO(4a+3+2k),\quad a\le r\le2a-1,\quad j\le32a+4,
 \qquad [g^{2r+2}]\,2\{Q,Q^\dagger\}\big|_{\rm pair}>0
$$
with zero lower coefficients on the pair. Indeed $a+1$ target first-hit orders are increasing weakly in $k$ and belong to the $a$ integers from $a$ through $2a-1$. An equality of neighbours lets the free-plane detector prove a nonzero induced map on the dressed source. Its direct kernel is required for closure in the ordered coordinates. Equation (1) transports the **order** to the physical perturbative charge. Thus first positive energy orders are unbounded, even with only odd orthogonal groups. No assertion is made that every integer $r$ occurs. The distinction from an [arbitrarily high order of a protected product](PRODUCTS.md) is essential. The argument does not use electric–magnetic duality or exclude a splitting invisible to the whole power series.
