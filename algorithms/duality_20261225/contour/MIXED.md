# The first mixed products at finite coupling

[Short contours](README.md) · [Marked relations](RELATIONS.md) · [Primitive representatives](PRIMITIVE.md) · [Plane matrices](CASCADE.md) · [Coupling variation](SCALAR.md)

In undeformed $\mathcal N=4$ super Yang–Mills compare $SO(7)$ and $Sp(3)=USp(6)$ on $Q=Q^4_-$ cohomology. Mark the defining scalar traces and their short descendants. Write $j=2(E+J_L)$ in terms of radial energy and left spin weight, and $e=2J_L$. Use charge-preserving multiplication truncated by $j$. Denote by $P_3,P_4$ the [lowest primitive multiplets](PRIMITIVE.md) at ranks three and four with zero Cartan restriction, and by $L$ the defining quadratic scalar.

**Under the inputs below the entire physical algebras through level 30 agree at generic inverse couplings, fixing the marked expressions.** In the [specified rank-three coordinates](../../so7_sp3_mixed_20261223/README.md#coordinates-for-the-18-products), the two components of $P_3 L$ are
$$
 \begin{array}{c|c|c}
  &\text{flavour dimension}&\text{last two coordinates}\\ \hline
 EDCB_{12}&8&c(8,3)\\
 FCCB_{12}&10&c(8,3)
 \end{array}
 \qquad c\ne0 .
$$
All other coordinates vanish. The scalar $c$ is common to both channels and depends on the choice of scale of $P_3$. At rank four the method fixes the marked algebra through 34 and detects only one projection of the fifteen mixed products there. It does not identify their physical line.

## Inputs

Start at each sufficiently weak end separately. Use the [weak rank-three](../RANK3.md) and [rank-four](../level34/WEAK.md) state, product, first divided and continuity inputs, together with the [rank-two inputs](CASCADE.md#coordinates). Use the [short Ward identities](README.md), [discriminant dressing](CARTAN.md) and physical adjoints, with the protected scalar vacuum identification. This includes the product derivation laws, the classical and first charge comparisons specified in the weak calculations and their hypotheses on the absence of extra branches. Use the common leading scalar units when passing to regular weak coordinates. Within a homogeneous recipe space this changes every column by the same factor.

Use the [partial Coulomb vacuum conditions 1–3](VACUUM.md#what-is-required-of-low-energy-matching) from four to three and from three to two with the inherited couplings. Include the marked relations used here, **also the rank-three associativity identities at level 34**, with all their free abelian singletons. From four to three include horizontal matching of $P_4$ and compatibility with its products. Use a complete filtered associative graded-commutative matched cohomology algebra, with the tensor product of the interacting cohomology and the free abelian jet algebra as associated graded. The latter follows from the [vanishing transferred differential](VACUUM.md#the-first-nonzero-coefficient) and the assumed leading products. No flat frame for unmarked insertions is required. Use a common weak interval with these inputs for the consecutive ranks within **each** family.

For the final continuation use the chiral variation and spectral assumptions of [the interior comparison](../interior/CHIRAL.md) and [the two-scalar argument](SCALAR.md) on the connected coupling domains. No S-duality of the theories, prior matching of the primitives between ranks or instanton expansion is an input.

## The second coordinate at four survives

By the weak-end results the projection with flavour rows $(3,2)$ of $P_4 L$ is marked. Both factors are killed by reverse Taylor substitutions, which are contour derivations. In the notation $A=1,B=2,\ldots$ for transposed rows, the only even-length lowest marked input with these labels is $FECB_{14}$. The subscript counts letters. The [zero-Cartan lift](PRIMITIVE.md) therefore gives a column on the [two axes](../mixed/line/README.md). Write these coordinates as $(x,y)$ up to scale. At rank three the same argument puts both products in the last two coordinates of the displayed table.

We first prove $y\ne0$ for the actual product near each weak end. Work modulo the products of **all** changes of lowest marked lift. Their 65 independent columns remain independent on the leading diagonal by the [injective quadratic projection](PRIMITIVE.md#one-mixed-product-leaves-two-directions). The quotient is therefore regular at the weak limit. One can use any continuous lowest lift with the required limiting primitive. For instance take continuous bases by the nonsingular minors of the reverse maps at the limit, and subtract marked lowest copies. The compact ranks of these maps are fixed by the full multiplets and the adjoint decomposition. The argument does not require continuity of subtraction by the physical Cartan map.

At the orthogonal end one marked line in this plane vanishes at order zero and divides once. A [closed classical trace identity](../finite/line/ORDERS.md#which-marked-direction-vanishes) gives a nonzero vector on it over the rationals. Evaluate that same identity on the smaller classical algebra and one abelian plane. Its $EDCB_{12}$ coefficient at scalar degree two must vanish in classical rank-three cohomology. In the rank-three chart the line $(8,3)$ is the **symplectic** vanishing line by the column $\hbar LX_C$ of the [rational calculation](../../so7_sp3_mixed_20261223/README.md#coordinates-for-the-18-products), where $\hbar$ is the ordered loop variable and $X_C$ the regular symplectic input. The two classical vanishing lines at rank three are distinct. Indeed each homogeneous ideal image has dimension 56, the joint image 57 and the common relations dimension 55 by the [independent comparison](../../so7_sp3_mixed_20261223/REVIEW.md#independent-finite-field-calculation). The nonzero joint minor suffices to prove distinctness. Thus $(8,3)$ has nonzero orthogonal reduction. The [exact deletion](CASCADE.md#matrices-and-exchange)
$$
 (x,y)\longmapsto -\frac{2560}{29}\,y(8,3)
$$
forces the orthogonal vanishing line at four to be precisely the first axis.

In the orthogonal calculation the product of the regular primitive on this channel has order zero on $(940,-609)$ by [the ideal comparison](../mixed/orthogonal/PRIMITIVE.md#the-product-in-the-ideal) and [the transverse minor](../finite/line/ORDERS.md#which-marked-direction-vanishes). Its leading value survives modulo the 65 changes, which are independent on the diagonal. The divided first axis has independent odd reduction by the physical first-coefficient calculation. These two reductions remain independent nearby, hence the physical product cannot lie on the first axis.

At the symplectic end both marked axes divide once and yield independent odd reductions. The first divided coefficients are fixed modulo leading products by the [current on universal identities](../level34/WEAK.md). The class of the leading primitive product is given by the [connecting equation](../mixed/symplectic/README.md#a-test-on-the-connecting-image) on these two reductions. Its coordinates are a nonzero multiple of $(940,-609)$. Again the second is nonzero and this persists. The argument at both ends uses independence of a **finite list of limiting columns**. It makes no assertion that $x/y$ has its formal value at finite coupling.

## A background with no free contribution from the quadratic

Separate the fourth signed plane at a nonzero ordered scalar background $v\in\mathbb C^3$. We can set the fluctuations of the free factor to zero **before** taking the first symbol. Indeed the [distinguished scalar root](VACUUM.md#separating-the-scalar-traces) minus its vacuum value and its descendants lift the individual free jets. Choose a homogeneous basis of the interacting cohomology and arbitrary filtered lifts. Products of these lifts with ordered monomials in the lifted free generators are a filtered basis. They give a basis in every associated grade, so one can subtract the first symbols and proceed degree by degree in the completion. With the exterior generators used at most once, the closed ideal they all generate consists exactly of the terms of positive free degree. The quotient has associated graded the interacting cohomology. This argument uses graded commutativity even for the lifted odd generators. A marked expression in the recovered block traces and their descendants has its ordinary interacting symbol there, and an interacting relation vanishes exactly by [the marked restriction proof](VACUUM.md#restricting-every-marked-relation).

Consider the first nonzero symbol of the match of $P_4$ before this quotient. It is polynomial in $v$ by [the first-symbol argument](VACUUM.md#the-first-nonzero-coefficient). Its further complete diagonal vanishes. In fact a power of the scalar discriminant kills $P_4$ by [dressing](CARTAN.md). For a polarization nonzero on $v$, the first discriminant symbol is a nonzero numerical multiple of the smaller discriminant, by factoring the roots connecting the separated plane to the smaller block. It acts injectively after diagonal evaluation with the free fluctuations retained. This proves the assertion, including each free-jet coefficient.

Below $j=26$ at $e\le2$ the only possible zero-Cartan interacting symbols are from $FCC_{10}$ starting at 24. A free letter costs at least two levels. At 24 a degree-three background would be required since $P_4$ has level 30 and spin is fixed. The conserved flavour triple $(6,3,3)$ cannot go to $(7,4,4)$ by a horizontal triple, as the two boxes of column four would coincide. At 25 the required degree $5/2$ is impossible for a holomorphic polynomial. Thus the expansion starts at 26 or above.

The symbol at 26, possibly zero, is quadratic in $v$. In the interacting quotient its only unmarked part is a multiple of $P_3$ with two symmetrized cubic slots evaluated on $v$. This is Pieri multiplicity one. The zero-Cartan marked terms at this level come from $FCC_{10}$ descendants. They do not contribute to $EDCB_{12}$ on multiplying by $L$, since the first row of $FCC$ is too long. These are all possibilities by the [lowest-label list](labels.txt).

Use background $(1,0,0)$ and denote the cubic and quadratic polarization slots by $x_i,y_i$, respectively, suppressing the fourth power of the flavour determinant. In the $(3,2)$ summand take
$$
 x_1(x_1y_2-x_2y_1)(x_2y_3-x_3y_2).
$$
It is a product of two alternating pairs with one remaining cubic slot. Equivalently it is killed by changing one $y$ to an $x$, the defining highest condition for two such pairs. **There is no $y_1^2$ term.** In the quotient just constructed the numerical part of $L$ therefore vanishes term by term. The remaining $L$ starts at level four with the interacting quadratic. At level 30 the left side can only use the symbol of $P_4$ at 26. In particular an unknown level-30 term of $P_4$ cannot enter.

The coefficient of $x_1^2$ gives
$$
 y_2(x_2 y_3-x_3 y_2),
$$
a nonzero pure $(2,1)$ polarization. The same $EDCB$ projection of the marked right side is nonzero. Indeed the degree-two deletion $FECB\to EDCB$ leaves the two tail dots on the lower block. Its compact part is the unique horizontal-pair projection $(3,2)\to(2,1)\otimes(2)$ with common determinants suppressed. It is nonzero by Pieri, or by commuting the two dot slots past the two deleted flavour boxes in distinct columns and rows. The displayed coefficient realizes a nonzero such intertwiner. On the right, lower-degree symbols that vanish at the chosen background contribute nothing later, since the recovered marked recipes lift the homogeneous interacting relations exactly.

The multiplicity column of the right side is consequently a nonzero multiple of $y(8,3)$ with $y$ the second rank-four coordinate. Comparison forces **both** a nonzero coefficient on $P_3$ and the line $(8,3)$ for its $EDCB$ product. We did not assume a nonzero physical rank reduction on the primitive.

## Associativity fixes the relative coefficient

Use the level-34 identity at rank three for two scalar quadratics $L_i,L_j$,
$$
 (P_3 L_i)L_j=(P_3 L_j)L_i .
$$
Both sides are marked expressions after the first multiplication. Apply the marked restriction to rank two. Retain $DCC_8$ without dots on the interacting block and exactly the pair of distinct free dotted singletons and four free scalar singletons. This has level $20+6+8=34$. If the last $L$ were interacting, the preceding interacting term would have level 16 and zero Cartan restriction at excess two. There is none. Therefore the last multiplication is by the free quadratic alone.

Let $a,b$ be the two multiplicity columns after the degree-four deletion for $FCCB,EDCB$ respectively, with the compact projectors of the [rank-three calculation](../../so7_sp3_mixed_20261223/README.md#coordinates-for-the-18-products). They use the same conversion factor. Here is a way to check it without fixing a norm on either flavour representation. First embed the auxiliary input $DCCB$ through $DCC$ with a free symmetric pair. On its lowest component retain both free dots. The other factor is the undotted $DCC$ and the map is nonzero, since the fourth row consists of precisely the two dotted boxes. Append a free scalar pair through $EDCB$ or $FCCB$. The entire four-box difference from $DCC$ is horizontal in each case. Projecting the two successive horizontal embeddings onto the symmetric four-strip gives coefficient one in both cases. The embedding coefficients on each strip sum to one and the final projection is the row of ones. Thus on compact inputs this construction is just multiplication of the same free dotted pair by the same free scalar pair, decomposed by the two complementary projectors. It calibrates the relative factors without requiring an actual marked auxiliary input with this restriction. The conversion of $L/2$ to $L$ is also common.

Suppress the free dots and the determinant. The resulting map on a fundamental tensored with a symmetric pair is
$$
 b\,1+(a-b)\operatorname{Sym},
 \qquad \operatorname{Sym}=\tfrac13(1+(12)+(13)).
$$
For a flavour basis $e_1,e_2,e_3$, take input $e_1$ and successive pairs $e_1^2,e_2^2$. In the difference of the two orders the coefficient of $e_2\otimes e_1^3 e_2$ is $-2(a-b)/3$. Therefore $a=b$. Both [deletion matrices](CASCADE.md#matrices-and-exchange) are the same invertible matrix. This proves the asserted equality of the two nonzero columns before deletion.

## Algebra and range

Rescale one primitive to match the single scalar $c$. Identify all marked expressions and match arbitrary bases of the remaining complements at the same physical charges. The first positive level is four with exactly the six scalar quadratics, and the first unmarked level is 26 with just this fundamental. Thus the eighteen components accounted for above exhaust all additional products through 30. The inverse uses the reciprocal scalar and the reverse basis changes.

The [coupling argument](SCALAR.md) continues the homogeneous marked relations and this simultaneous product identity modulo changes of lift. It also continues the nonvanishing off isolated points. This gives the same conclusion at $\tau,-1/(2\tau)$ in the basic coupling, outside the union of the exceptional sets pulled back to one half-plane. The argument compares truncated graded algebras. It neither compares two-point forms nor supplies an isomorphism at a jump in the spectrum.
