# The complete terminal algebra of the classical groups

[Question](../TERMINAL_TEST.md) · [Root formula](WICK.md) · [Orthogonal pencil](PENCIL.md) · [Higher words and uniform bound](SHEARS.md) · [Pfaffian generators](PFAFFIAN.md) · [Physical theory](RADIAL.md) · [Verification](CHECKS.md)

Use the [ordered relative complex](../../n4_d2_20261219/WARD.md) of four-dimensional $\mathcal N=4$ Yang–Mills. At $e=2J_L=0$, with $J_L$ the left spin weight on the BPS bound, **every charge and every right spin** can be treated together. The only jets are the three scalar first jets $x_1,x_2,x_3$ and the two odd first jets $L=\lambda_+,M=\lambda_-$. There is no outgoing map. The incoming map on this entire space is exactly $Q_0+\hbar Q_1$, with $Q_0$ the split and $Q_1$ the ordered pair. Repeated use of this two-term matrix gives obstructions of unbounded order as the rank grows.

Let $\mathfrak h$ be the Cartan of the gauge algebra and $W$ its Weyl group. Let $\mathcal A$ be the $W$-invariant polynomials on three even and two odd copies of $\mathfrak h$. Odd coordinates anticommute, also between copies and between different eigenlines. For terminal cohomology $H$ over the regular ring $\mathbb C[[\hbar]]$ the [explicit corrected restriction](WICK.md#the-finite-formula) is a surjective algebra map
$$
 \mathcal R:H\longrightarrow \mathcal A[[\hbar]] .
$$
All assertions on power series are at fixed charges. Use ordinary multiplication of first jets. It descends by the equations, and equals the ordered marked product here. Indeed [the positive product forests](../../centralizer_20261222/CHAIN.md#marked-multiplication) have only $2n$ edges at order $n>0$. They cannot use the $3n$ scalar slots needed from the insertions, since each first jet supplies at most one and each edge touches at most one input letter at an insertion unless it directly joins the two insertions. In the forest rule each tree has an interaction vertex and the unmarked physical edges run through those vertices. Equivalently the two insertions are already joined by the auxiliary mark and the graph has no parallel edge.

| Gauge group | Classical diagonal restriction | Regular kernel of $\mathcal R$ |
|---|---|---|
| $SU(N),\ N\ge3$ | Isomorphism | Zero |
| $Sp(r)=USp(2r),\ r\ge2$ | Isomorphism | Zero |
| $SO(2r+1),\ r\ge2$ | Surjective | Killed by $\hbar^{\max(0,2\lceil(r-2)/2\rceil-1)}$ |
| $SO(2r),\ r\ge4$, reflection even | Surjective onto reflection-even polynomials | Killed by $\hbar^{2\lceil(r-3)/2\rceil-1}$ |
| $SO(2r),\ r\ge4$, reflection odd | Isomorphism onto reflection-odd polynomials | Zero |

The two signs of the last group describe the components of one algebra under an orthogonal reflection. The negative component is a module over the positive one. Its square is positive. In particular in **all four families**
$$
 H/\{\text{classes killed by powers of }\hbar\}
    \simeq\mathcal A[[\hbar]],\qquad H[\hbar^{-1}]\simeq\mathcal A((\hbar)).
$$
A signed plane carries a pair of eigenlines of opposite entries. Both $SO(2r+1)$ and $Sp(r)$ use the same signed permutation group on the $r$ planes. A defining symmetrized even trace on either side goes to twice the sum of its monomial over the planes. Thus the two terminal algebras, **including multiplication and the kernel of all marked expressions**, agree after removal of state torsion. No division of a vanishing product is needed to supply a new direction here. The quantum fortuitous quotient is zero at both ends. This also holds for $SU(N)$. The [even orthogonal case](PFAFFIAN.md) has extra generators beyond the protected single traces and elementary Pfaffian.

## The classical quotients

Every equation incident to this sector is accounted for by [the single-second-jet calculation](WICK.md#all-equations-ending-at-left-weight-zero). Classically they impose the graded commutators of the five matrices. In characteristic zero invariants are exact in each finite polynomial degree. The usual invariant tensor theorems apply before and after taking the quotient, by polarizing the slots and imposing exterior signs when projecting back.

**Signed trace sector.** Invariants are spanned by trace products. For $SO(2r+1)$ a single volume tensor cannot occur since every matrix has two ends. In even dimension take first the reflection-even sector, where pairs of volume tensors reduce to metric pairings. Within each trace the letters supercommute. Reversing a trace by form transpose gives the sign of the number of letters after the odd exchanges. Only positive even lengths remain apart from constants. An odd letter may occur at most once per trace for each species.

Use [the elementary plane expressions](PENCIL.md#plane-assignments) $E_p(f)$. Products of traces span the same vector space as polarized assignments to distinct planes. Indeed expand the product of plane sums by the equality partition of its plane indices. The singleton partition gives the distinct assignment and every other term uses fewer planes, with its Koszul sign. The same triangular transformation is valid formally before imposing a number of planes. Assignments of at most $r$ nonconstant labels form an independent set on the Cartan, using one ordered representative per multiset, excluding repetitions of odd labels. They have disjoint orbits of ordinary monomials with nonzero coefficients. Every invariant is spanned since the sign flips require even total length on each plane. Thus the classical kernel is spanned by the images of the assignments to $p>r$ planes. The stable description does not assume these images are already zero.

**Symplectic case.** Let $J$ be the defining alternating form. For a positive even-length polynomial $f$ as above, restoring even statistics with markers, its matrix value is self-adjoint for $J$ modulo the classical equations. Hence
$$
 \frac{\operatorname{Pf}(J(1+zf))}{\operatorname{Pf}J}
   =\exp\!\left(\tfrac12\operatorname{Tr}_{2r}\log(1+zf)\right).
$$
Square both sides and use the constant term one. The left side has degree at most $r$. Therefore all assignments with more than $r$ labels vanish classically, including those with odd coefficients. The classical diagonal map is an isomorphism.

**Unitary case.** For full matrices use arbitrary positive lengths and replace the Pfaffian by $\det(1+zf)$. Use the full defining trace in the exponential, since each eigenline now occurs once. The same argument gives exactly the multisymmetric algebra of $N$ lines. Split off the scalar matrix in each of the five copies by its trace divided by $N$. These coordinates are free, two exterior and three ordinary, since all graded commutators ignore the centre. Setting them to zero on both sides gives the traceless result. Conjugation invariants are unchanged on passing from the general to the special linear group.

**Even orthogonal negative sign.** One volume tensor suffices. Its $2r$ ends join into $r$ paths of matrix letters, along with any closed traces. Only the skew part of each path survives. After the exchanges each path has positive odd length. To remove a closed trace $\operatorname{Tr}T$ use the infinitesimal determinant identity on the volume tensor. Its multiplication by that trace is the sum of the insertions of $T$ on the separate ends. This follows by differentiating the action of $1+tT$ on the volume, with odd coefficients restored by markers. Thus the space is spanned by the polarizations of Pfaffians with $r$ odd-length paths and no closed spectator. On diagonal planes these are the symmetrized assignments of the $r$ words, one to each plane. The colour antisymmetry gives the Pfaffian sign inside a plane and moving two whole plane pairs has even sign. The remaining signs are exactly the Koszul signs of the words. Their nonzero orbit sums are independent and exhaust the negative sector, since invariance under **even** sign flips and oddness under one flip require odd length on every plane. This proves classical injectivity also in this sector.

## From classical classes to all orders

The [root contraction](WICK.md) yields the diagonal value at order zero and kills all incoming equations exactly. Hence it is onto on classes by successive subtraction of lifts, and its kernel is zero on every classically injective sector. Indeed remove a full boundary with the same leading term as a proposed kernel element and divide the cochain remainder by $\hbar$. Iterate. The orthogonal positive kernel is killed by the exponent in the table by [the full length induction](SHEARS.md#closing-the-length-induction). Conversely a map to a torsion-free space kills every torsion class. This proves both algebra statements. The first jets of the symmetric single traces have zero correction under (2) of the root calculation. Higher powers reduce to the usual basic degrees by polarizing Newton identities on the diagonal. This proves the assertions on marked inputs with either all defining traces or just the basic ones.

## How high a differential is needed?

For each fixed orthogonal rank the exponent in the table bounds the **last possible incoming order to any terminal charge**. Indeed the positive orders of a matrix over a one-variable power series ring are the exponents of its nonunit elementary divisors, equivalently the annihilator exponents in the torsion of its cokernel. The proof includes all first-jet identities and every choice in the predecessor. It does not assume that a particular list of relations generates the whole space of primitives at its first possible grade.

For $S=\operatorname{Tr}_N(LM)$ and $N=2r+1,2r$ take $p=r+1$. When $p<N-2$ the classical class is nonzero. The [full path count](../../orthogonal_descent_20261219/RELATIONS.md#the-path-filtration) gives for its first incoming order $k$
$$
 \left\lceil\frac{N-r-3}{2}\right\rceil
 \le k\le 2\left\lceil\frac{N-r-3}{2}\right\rceil-1,\qquad
 j=6(r+1).
$$
Indeed each order-$i$ predecessor leaves errors among first-jet identities with $3i$ scalar and $2(p-i)$ dotted slots. Modulo one-second-jet identities the maximal number of open paths is $p+2i+3$, while a finite determinant needs at least $N+1$. Below this bound the [stable equations](../../orthogonal_descent_20261219/RELATIONS.md#passing-to-stable-equations) are free on ordered traces. Their independence also follows here by (2) on products of symmetric traces at arbitrarily large ranks, then polynomial continuation of the reductions in the empty trace. Thus no smaller incoming order suffices. At $p\ge N-2$ the [classical vanishing](../../orthogonal_descent_20261219/ALL_POWERS.md) applies. The level $j=2(E+J_L)$ uses radial energy $E$.

In particular unbounded orders are necessary as the rank grows even though **no direct kernel beyond the pair enters the terminal calculation**. At fixed rank the upper bound may exceed the actual maximum. The argument does not put a uniform bound on the other left spins. For the [different issue of a necessary direct kernel](../../higher_direct_20261224/README.md) one must dress the primitive and work above the terminal space.
