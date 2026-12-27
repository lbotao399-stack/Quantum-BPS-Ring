# How many dotted derivatives does a tree require?

[Kernel](BINARY.md) · [Test](../BINARY_TEST.md) · [Exact algorithm](derivatives.py) · [Checks](CHECKS.md)

Consider the scalar marked kernel of one rooted binary tree with $n$ internal vertices, both types of leaf below each. Count **only** derivatives on contracted input spokes. Leave the single survivor momentum $\lambda$ and the total spectator momentum $L$ at the first insertion free. These are two independent dotted covectors. The least total degree of input derivatives with a nonzero kernel is denoted by $d$. An individual quantum product must in addition satisfy the colour, field, exterior and spectator tests. This derivative count does not imply a state lift.

Call a split balanced when its two children have proportional pairs of leaf counts, equivalently $A_l B_r=A_r B_l$ in [the tree notation](BINARY.md#the-formula). Let $b$ count the balanced splits **with no balanced descendant**. Let $c$ count all vertices at which both children are internal. Then
$$
 b\le d\le c\le\lfloor(n-1)/2\rfloor .
 \tag{1}
$$
The lower bound is sometimes strict. For every $k\ge1$ there is a tree with $n=4k-1$ and $d=k$. In particular one cannot truncate the differentiated part of the product at any fixed total spoke order, even excluding trees whose undifferentiated kernel is nonzero.

## A necessary and sufficient moment test

Use independent components in the basis $\lambda,L$ and strip $\langle\lambda,L\rangle^n/(n!(n+1)!)$. Write $a$ for the fraction of the unit source going to $A$. At leaf $j$ let $\rho$ be the corresponding conditional masses $\alpha$ or $\beta$ and put
$$
 h_j=\sum_{\substack{v\\\mathrm{ancestors\ of\ }j}} z_v\,\rho_j/\rho_v .
$$
For an $A$ leaf the two components of its current are $a(\rho_j-h_j),-h_j$. For a $B$ leaf they are $(1-a)\rho_j+a h_j,h_j$. Subtract the second component from the first at a $B$ leaf. This yields $(1-a)(\rho_j-h_j)$. The factor involving $a$ now separates in every monomial and integrates to a strictly positive beta moment. In each prescribed set of leaf degrees the remaining polynomials in $\rho_j-h_j,h_j$ span exactly those in $\rho_j,h_j$. Thus vanishing of all coefficients of those degrees is equivalent to vanishing of every signed moment
$$
 \mathbb E\left[
  \prod_{\substack{v\\\mathrm{internal}}}D_v
  \prod_{\substack{j\\\mathrm{leaves}}}\rho_j^{p_j} h_j^{q_j}\right],
 \tag{2}
$$
with $p_j+q_j$ equal to the prescribed degree at $j$. The integrals include the signed difference $D_v$, not its absolute value. The common simplex coordinates $z_v$ in (2) can be replaced by independent variables of density $e^{-z}dz$ on the positive half-line. This multiplies (2) by the same nonzero factor $(n+2)_{\sum_{j\,\mathrm{leaves}}q_j}$ for every term of its expansion by the simplex moments.

## Bounds and sharp examples

If a balanced split has no derivative below it, its signed difference is independent of all other factors in (2) and has mean zero. The $b$ lowest such subtrees are disjoint. This proves the lower bound.

For the upper bound set every $q_j=0$ and allow added powers only on $A$ leaves. By the beta identity a monomial gives a nonzero integral if and only if every split becomes unbalanced upon replacing each $A$ leaf mass count $1$ by $1+p_j$. A split with a terminal child is always unbalanced. At a split with two internal children the numerator of its new difference is the nonzero affine linear polynomial
$$
 \left(A_l+\sum_{\substack{j\ \mathrm{below}\ l\\A\ \mathrm{leaves}}}p_j\right)B_r
 -\left(A_r+\sum_{\substack{j\ \mathrm{below}\ r\\A\ \mathrm{leaves}}}p_j\right)B_l .
$$
Both $B_l,B_r$ are positive. The product of these polynomials is nonzero of degree $c$. A nonzero polynomial of degree $c$ cannot vanish on all nonnegative integer vectors of total at most $c$. Indeed expand it in products of binomial polynomials and solve for the coefficients from these values in increasing total degree. This gives $d\le c$. The tree of internal vertices has $n-1$ edges, with two used at each of the $c$ branching vertices. This proves (1).

Take $k$ copies of the fork $((AB)(AB))$, joining them successively as a left-associated binary tree. At least one derivative per fork is necessary. For sufficiency put one added count on an $A$ leaf of the first fork and one on a $B$ leaf of every other fork, using only the $\rho$ powers of (2). Every fork separates into children with unequal new ratios. At each further join one side contains the first fork with counts $(3,2)$ and possibly several with counts $(2,3)$. Its ratio is strictly greater than $2/3$, the ratio of the other side. Thus all tests are nonzero and $d=k$.

## A strict lower bound example

Start at a fork, then attach as right siblings in succession combs of counts
$$
 (3,2),\qquad (1,1),\qquad (6,5).
$$
Here a comb starts with $(AB)$ and adds individual leaves at the root, the additional $A$ leaves first. The full tree has 22 leaves. Its only balanced splits are the initial fork and the final root. A single derivative must lie below the initial fork. Each term in (2) with that one derivative changes the corresponding leaf count along the path up to an ancestor, because the expansion of $h_j$ uses the fractions only on that interval. To affect the final balanced root this interval must be the whole path. Adding one $A$ count gives $(3,2)$ at the first fork, equal to the first sibling. Adding one $B$ count gives $(5,5)$ after the first join, proportional to the second sibling. Thus every linear term vanishes. Two $A$ powers on the first leaf of the left fork give successive differences $1/4,1/14,3/40,1/14$ at the four branching vertices. All other differences are nonzero. This proves $b=1,d=2$.

## Computing the exact least degree

[The recursion](derivatives.py) keeps linear spans of the input tests. For the moment with the independent exponential variables, let $x,y$ be the inherited offsets of the $h$ variables for leaves of type $A,B$. At each subtree also keep the total numbers $i,j$ of $\rho$ powers of the two types. At an $A$ leaf with degree $r$ take all $(i,0,x^{r-i})$ for $0\le i\le r$. For $B$ take $(0,j,y^{r-j})$. The last entry denotes the polynomial retained with the specified counts.

At an internal vertex choose any two child entries and add their counts. For a monomial $x^k y^l$ on the left and $x^p y^q$ on the right multiply by the signed beta average of $D_v$ with additional branch powers
$$
 i_l+k,\quad i_r+p,\quad j_l+l,\quad j_r+q .
$$
Here $i_l,j_l,i_r,j_r$ are the two child counts. This is the update of the inherited offsets. The left offsets are the two left conditional fractions times $x+z,y+z$ respectively, and the right offsets use the complementary fractions. Integrating the new independent exponential variable $z$ therefore leaves
$$
 \sum_{\substack{0\le m\le k+p,\ 0\le h\le l+q\\\mathrm{binomial\ expansion}}}
 \binom{k+p}{m}\binom{l+q}{h}
 (k+p+l+q-m-h)!\ x^m y^h .
$$
The transition is bilinear so one can keep just a basis of each span at fixed degree and counts. At the root take the constant coefficient. The first degree with a nonzero result is $d$ by (2). The earlier lower bound allows omitting many empty spaces. This criterion tests for some nonzero dotted component. For prescribed components [the full kernel](binary.py) retains the common simplex, all sources and the divided Taylor factors.
