# An unbounded family of primitive Pfaffian operators

[Question](../PFAFFIAN_TEST.md) · [Both reflection signs](README.md) · [Physical multiplication](RADIAL.md) · [Eight-colour control](../../so8_window_20261222/README.md)

Take $SO(2r)$, $r\ge4$. Use the component changing sign under a single orthogonal reflection. In the terminal ring, a *primitive* here is a class modulo products of two positive-level classes. We also remove the basic polarized trace and Pfaffian multiplets. This tests multiplication, without quotienting by actions of higher contour currents. Left weights on the bound are nonnegative and additive. Consequently a product contributing at $2J_L=0$ has both factors terminal. Total holomorphic derivatives cannot contribute there.

## Two scalar flavours suffice

Take $k\ge1,\ r\ge4k$. There is a primitive of scalar highest weight
$$
 (r-k,3k,0),\qquad E=r+2k,\quad J_L=J_R=0,\qquad j=2(r+2k).
$$
It occurs once in the negative sector. Its scalar multiplet has dimension
$$
 \frac{(r-4k+1)(3k+1)(r-k+2)}2 .
$$
Here the three entries give the physical scalar charges at the highest weight. In particular there are primitive operators of unbounded excess over the degree $r$ of the basic Pfaffian. The first weights at $r=4,5,6,7,8$ with $k=1$ are $(3,3,0),(4,3,0),(5,3,0),(6,3,0),(7,3,0)$. At $r=8,k=2$ one obtains $(6,6,0)$ as well.

For explicit polynomials let $X,Y$ be the two scalar matrices. Use auxiliary commuting variables $s,t,u,v$. Use an oriented orthonormal defining frame for the symmetric form and take the coefficient
$$
 F(s,t,u,v)=[z^k]\operatorname{Pf}\big(sX+tY+z(uX+vY)^3\big).
$$
Both matrices in the argument are skew. The generating polynomial has degrees $r-k,3k$ in the two pairs of markers. Put $h=3k$. A highest vector is
$$
 \left.
 \partial_s^{\,r-4k}
 (\partial_s\partial_v-\partial_t\partial_u)^h
 F(s,t,u,v)\right|_{s=t=u=v=0}.                                      \tag{1}
$$
Indeed $X\partial_Y$ on the fields acts as $t\partial_s+v\partial_u$ on the generating polynomial. This commutes with the alternating differential and $\partial_s$, then vanishes at zero. Replacing the third scalar also kills (1). On the Cartan the factors are $sX_i+tY_i$ on $r-k$ planes and $(uX_i+vY_i)^3$ on the remaining $k$ planes. Take the monomial with $X_i$ on the first $r-k$ planes and $Y_i^3$ on the others. Its coefficient is $(r-k)!(3k)!$ times the fixed nonzero Pfaffian orientation factor. No negative term contributes to it. The total scalar weight leaves no dotted slot of either sign at the highest weight, since $R_3=0$. Thus a product with an initially higher word length cannot conceal a quantum correction into this component.

## Complete multiplicities at the smallest first row

Use the [diagonal algebra](README.md). The three even and two odd letters on one plane form the alphabet $V$. Denote the graded symmetric power by $S^n$, so odd letters within a power occur at most once. A negative orbit contains a positive odd-length word on each of the $r$ planes. At length $r+2k$ at least $r-k$ words have length one. In the covariant Taylor decomposition in the transposed, letter convention, a factor $S^a V$ requires first row at least $a$ by the horizontal-strip rule. Equality at first row $r-k$ is therefore possible only with $r-k$ single words and $k$ cubes. For $1\le k<r$ the relevant space is
$$
 S^{r-k}V\otimes S^k(S^3 V).                                         \tag{2}
$$
For $k\ge r$ the row constraint in question is nonpositive and gives no diagram. For first row exactly $r-k$ every column receives a box in the horizontal strip of length $r-k$. Removing this strip leaves exactly the tail $\mu$ of the diagram. Its multiplicity on (2) is the multiplicity of $\mu$ in $S^k(S^3 V)$, provided $\mu_1\le r-k$ and the full diagram fits the three-even two-odd hook. The calculation uses graded permutation of tensor slots, or ordinary polarization followed by the hook projection in characteristic zero. For $\mu=(3k)$ that multiplicity is one, realized by (1).

A product of total negative sign has exactly one negative factor after grouping the other factors into a positive invariant. A positive factor of positive degree has length at least two. Hence the negative factor at the given total length has at least $r-k+1$ singles. Tensor multiplication cannot reduce its first row. All the multiplicities just found survive modulo every proper product. At $k=1$ the only tail is $(3)$. In fact it gives the *entire* extra negative primitive at length $r+2$. The other three two-row shapes in $S^{r-1}V\otimes S^3V$ come from multiplying the polarized Pfaffian by the quadratic. To see injectivity on the product space, use marker variables for a pair of symmetric rows of lengths $r,2$. The map transfers one entry from the first row to the second, with full symmetrization, once per possible plane. This is the lowering operator in the two row labels. Its initial weight $r-2$ is positive, so it is injective by the ordinary finite-dimensional $\mathfrak{sl}_2$ string rule. The statement survives graded projection.

## Quantum and physical scope

The terminal multiplication after removal of torsion is ordinary multiplication of diagonal polynomials by [the contraction proof](WICK.md#values-products-and-regularity). The product subspace there is graded by **actual diagonal word length**. Thus even Laurent combinations of longer words cannot remove a vector of (2) surviving the proper-product test. The diagonal classes also lift regularly, and the entire negative sector has zero state torsion. This proves primitivity in the regular and divided problems. The [physical identification](RADIAL.md#both-reflection-signs) gives the same statement at sufficiently weak coupling under its inputs. It uses both signs, with no assumption that a general Pfaffian is already a product of half-BPS gravitons.

There is a separate sense in which these classes are generated. Start with the polarized Pfaffian in a single scalar direction. The [nonlinear shears](SHEARS.md#a-nonlinear-operation-on-the-actual-equations) produce the leading substitutions $X\mapsto X+tY^3$. Extracting $t^k$ and varying the independent scalar directions produces (1) by polarization. Thus the ordinary product test and closure under nonlinear operations answer different questions. The negative sign also distinguishes this family from the positive non-Cartan powers that receive a quantum differential.
