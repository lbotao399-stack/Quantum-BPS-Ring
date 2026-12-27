# Physical terminal states and operator multiplication

[Question](../RADIAL_TEST.md) · [Ordered result](README.md) · [Connection](../connection/README.md) · [Interior](../interior/README.md)

At each fixed finite level range in four-dimensional $\mathcal N=4$ Yang–Mills, the full $J_L=0$ BPS algebra is, under the inputs below, the Weyl-invariant diagonal algebra at **each sufficiently small nonzero coupling** on a weak ray. This includes both signs for even orthogonal groups. In particular no extra pairing arriving here, even one smaller than every perturbative power, is required or possible in this range. The weak neighbourhood may depend on the range.

## Inputs and upper bound

Use the [finite radial graphs](../../su3_primary_20261220/WARD.md#the-finite-mixing-equations) with the physical unitary inner product, no additional weak branches, and the [connected current count and pair comparison](../../n4_current_20261221/README.md#counting-legs) on the undivided charge $Q=Q^4_-$. Use asymptotics of its matrix in the homogeneous jet frame on this cluster through the stated orders. A common conjugation by an invertible change of basis is immaterial. Use the weak limits of the protected scalar multiplets, the physical sphere product, separated matrix elements and the descent contours of [Kibe, van Leuven and Mathieson](https://arxiv.org/abs/2612.11948), Sections 2.4 and 3.4, with their usual Ward identities. The lower bound below uses bounded weak limits on the finite clusters **before** projecting away small nonzero pairs. Use the assumptions also at the finite auxiliary levels reached by the specified contours and products. To identify multiplication in trace coordinates use their statement (3.44) on exact multi-gravitons and the ordinary protected scalar-ring dictionary. For $SO(2r)$ use the nonanomalous reflection symmetry and include the protected elementary Pfaffian in the scalar-ring input. Equation (3.44) is needed only for traces.

For a matrix entry let $i,j$ count minus dots in the input and output. The shift of each dotted count is $s=j-i$. At coupling order $m$ the bound is $s\le m-1$. A maximal term of positive shift $s$ has two outputs with at least $s$ dots on **each**. Every terminal letter has at most one. Thus maximal shifts beyond one vanish just by the connected leg and spin count. Even that general exclusion is unnecessary in this particular rectangle. A first-jet input has at most one flavour and the single second jet has at most two. An increase by $s$ requires removal of $3s$ flavours. This is impossible at $m=s+1$ for $s>1$. The nonzero maximal terms are the split and [the single pair](../../n4_current_20261221/PAIR.md).

For $g=g_{\rm YM}>0$ multiply a row by $g^{-j}$, a column by $g^i$ and the entire matrix by $4\pi/g$. Its entries tend to the entries of
$$
 Q_0-\frac{\mathrm i}{8\pi}Q_1 ,
$$
where $\mathrm i^2=-1$ and the pair uses the compact metric. When using the orthogonal path tables first divide their pair by two. These singular row and column scalings are **only a rank test at nonzero coupling**. The limit has exactly the Laurent rank of the terminal polynomial, since every term of order $s$ in the divided polynomial has shift $s$, and a nonzero constant parameter can be absorbed by diagonal factors. Pick any nonzero full-rank minor of this limit. The same minor remains nonzero at small coupling. Since there is no outgoing differential, the dimension is at most the diagonal dimension. This argument only needs expansions through $1+j-i$ in the entries with $j\ge i$ and vanishing of the free charge for the remaining entries. It requires neither a chiral connection nor the existence of a full power series.

Under the extra [cap and homogeneous contact hypotheses](../connection/CONTACTS.md#ward-equation-and-hypotheses), the [regular conjugation](../connection/README.md#why-the-equation-has-no-obstruction) gives more. The orders in [the terminal table](README.md) then bound the individual orders in the divided physical matrix. It suffices to use the charge expansion through one plus the stated bound. After the regular frame and elementary-divisor reduction, divide each selected column by its own leading power before testing independence. A pair of order $k$ then first leaves the bound at power $2k+2$ in the radial energy. The singular rescaling alone does not identify these orders.

## Lower bound from separated contours

Here is one way of proving the required lower bound without extending a trace-only reconstruction to Pfaffians. Project terminal cochains into the finite cluster commuting with $Q$. Their free limits are the full terminal cochains. A weight with $e=-1$ on the free bound is absent, so the projected columns are closed. A charge-exact column has zero pairing against any protected scalar bra after any sequence of separated descent contours commuting with $Q$ in the graded sense. This remains true if its primitive diverges at weak coupling. Only the columns and the bounded tests on them are taken to the limit.

Use $X=x_1$ as the selected scalar. At zero coupling the four types of contours act on terminal words by replacing $Y=x_2,Z=x_3,L,M$ respectively by powers of $X$. The powers in the signed families are
$$
 X,\ X^3,\ldots,X^{2r-1},
$$
and for $SU(N)$ they are the traceless projections of $X,\ldots,X^{N-1}$. To verify this, take a trace of degree one higher than the power, polarized along $X$. For a scalar slot use the single translated component containing the complementary matter fermion times this power, and constant weight on the contour. For $L,M$ take the twice translated component containing the undotted field strength times the same power and a linear holomorphic weight selecting the desired dot. These are the [free pairings (3.51)–(3.53)](https://arxiv.org/abs/2612.11948). The elementary scalar-fermion contraction evaluates the weight at zero. The field-strength contraction with a dotted fermion differentiates it. At linear weight its value at zero kills derivatives on the spectator powers and kills all scalar-fermion terms in this second contour. A single contraction exhausts the transformed field, and all other separated propagators of the untransformed bound letters vanish. This gives the stated substitutions with a nonzero factor for each contour. Trace projection uses the supplied metric. The powers are skew for either signed form. No contour acts on the selected scalar. The single translated scalar contour here uses the fermion paired with a flavour different from $X$, obtained by translating $X$ in the third direction.

On the Cartan these are the derivatives in the four species along the indicated vectors of powers. At generic entries $X_i$ the determinant in the signed case is
$$
 \left(\prod_{\text{planes }i} X_i\right)
 \prod_{\substack{i<j\\\mathrm{plane\ pairs}}}(X_j^2-X_i^2).
$$
For traceless diagonal entries adjoin the constant vector before removing the centre, giving the ordinary Vandermonde. Thus the directions span over the rational functions of the selected entries. Every nonzero diagonal polynomial has a nonzero coefficient in the other four species. Select the corresponding derivatives with the exterior order retained. At least one actual list of contours gives a nonzero pure scalar component. This follows because the rational coefficients of the inverse matrix commute with these derivatives. One does not need rational functions as physical insertions.

For a superposition at a fixed physical weight, a term having different slot counts either has too few entries of some selected species, or leaves a positive number of other letters and has zero free pairing with a pure $X$ bra. The conserved charges also show this directly. If the dotted counts both increase by one then all three scalar counts decrease by one. A complete test of one component thus separates these alternatives. At the last step take the invariant scalar bra dual to the nonzero polynomial under the free positive form, using the elementary Pfaffian too when applicable. Homogeneous pure scalar components are protected. Nonzero evaluation on the Cartan guarantees a nonzero polynomial on matrices. This construction commutes with diagonal substitution at the free end even on noncommuting words because each replacement uses a power of the same scalar.

Choose lifts of a diagonal basis. The family of tests just described has trivial common kernel on that basis, hence contains an invertible finite minor. Its entries are finite separated amplitudes with limits. The minor stays invertible for sufficiently small coupling. As the tests vanish on all exact columns, the diagonal lower bound follows. Combined with the upper bound it excludes **any** further loss. In particular no assumption of a convergent weak-coupling series, or of the existence of a nonzero anti-instanton matrix element, enters this exclusion.

## Trace multiplication

For each group, on the trace sector every diagonal polynomial is a polynomial in the diagonal single gravitons by [the orbit argument](README.md#the-classical-quotients) and Newton identities. Use the corresponding **physical** protected product expressions, with descendants normalized by the same Ward actions as in the scalar dictionary. An exact linear combination has zero diagonal polynomial by (3.44). The product rank is consequently at least the dimension of the diagonal space. By the upper bound equality holds, all states in this sector are products, and the physical product kernel equals the diagonal kernel. The map is an algebra identification because the diagonal assignment is multiplicative on the free list of trace recipes. This argument does not assert equality of chosen cochain representatives.

For example with $S=\operatorname{Tr}(LM)$ interpreted as the terminal member of the quadratic multiplet, in either signed trace ring and with the same factor order,
$$
 S^r=2^r r!\prod_{\text{planes }i} L_iM_i\ne0,\qquad S^{r+1}=0 .
$$
In the traceless unitary theory the trace pairing on the $N-1$ independent Cartan entries is nondegenerate. Its top exterior coefficient is $(N-1)!$ times the nonzero determinant of that pairing, so the nilpotence index is $N$. In the odd orthogonal classical quotient it was $2r-1$ for $r\ge3$. These are sharp changes of **state** cohomology. No new independent product appears on dividing a zero in this sector.

## Both reflection signs

For $SO(2r)$ let $P_X,P_Y$ be the two physical elementary Pfaffians in independent scalar directions and $p_X,p_Y$ their diagonal polynomials. In the identified even ring $P_X^2,P_Y^2$ map to $p_X^2,p_Y^2$ by the scalar dictionary. The mixed product $P_X P_Y$ therefore maps to $p_Xp_Y$. To see the sign and the absence of nilpotent changes, apply the same square identity with a second variable direction. Modulo the exterior ideal this is an identity in a polynomial domain. Coincident directions give the plus sign. A square root with that body is unique because the sum of two such roots has a nonzero polynomial body and is a non-zero-divisor. This argument can also be performed on the polarized coefficients of the two directions.

Multiplication by $P_X$ on negative classes is injective in a finite weak range. Use the negative basis in the contour test. Its products with $P_X$ have independent diagonal values at the free end since multiplication by $p_X$ is injective. The same tests give an invertible minor on these products. For a negative class $A$ let $f_X,f_Y$ be the even images of $P_X A,P_Y A$. Associativity gives
$$
 p_Y^2 f_X=p_Xp_Y f_Y,\qquad p_Y f_X=p_X f_Y.
$$
The coordinate products $p_X,p_Y$ are coprime in the even polynomial ring before taking invariants. On each exterior coefficient the second equality implies divisibility by $p_X$. Consequently $A$ has a polynomial image $f_X/p_X=f_Y/p_Y$ of negative sign. This is injective and the dimensions already agree, so it is onto. Products of two negative classes are respected by multiplying both by $P_X$ and cancelling $p_X^2$. The argument works at a fixed cutoff by including the finitely many additional levels needed for the products. It extends the ring statement to both signs without assuming a dressed reconstruction for the odd sector.

## Interpretation

The comparison is charge by charge. In particular for $SO(2r+1)$ and $Sp(r)$ it tests an infinite family of unsigned BPS spaces and structure constants at the two weak ends. It does not calculate a norm-preserving map between vacua at inverse couplings. For a continuation of the generic dimensions under additional interior hypotheses see [the chiral comparison](../interior/README.md). Higher left weights, enhanced loci and other observables are separate tests.
