# Keep the two free gauginos

[Predictions](TWO_DOTS_TEST.md) · [Split pair](SPLIT_TEST.md) · [Scalar action on states](STATES.md) · [Slot calculation](states.py) · [Checks](five.txt)

Work with the ordered relative complex of $SO(2r+1)$ or $Sp(r)=USp(2r)$ over the Laurent field of the loop variable $\hbar$. Write $j=2(E+J_L)$ for the level of a state of energy $E$ and left spin weight $J_L$, and $e=2J_L$ for the excess. A marked expression is a product of protected defining traces and their simultaneous translations, or a linear combination of such products. Here we count **states**, including nonzero marked products.

For $r\ge3$ take the [homogeneous zero-Cartan lift](../support/README.md) of the first primitive multiplet $P_r$ in the [growing window](../window/README.md). It has level $4r+14$, excess two, right spin zero and conserved flavour highest weight $(2r-1,4,4)$. Suppressing the common fourth determinant power gives $S^{2r-5}V$, where $V$ is the space of three scalar polarizations. Use $P_r(v^{2r-5})$ for the pure polarization along $v\in V$. This choice of lift matters before taking the quotient.

The restriction retaining **two** interacting signed planes and the other $r-2$ free planes detects a nonzero class at every rank. It gives a lower bound on the support of the scalar module of actual products, namely the entire locus with at least two vanishing scalar triples. In the [earlier test](README.md#a-coefficient-that-detects-products-at-every-rank) three planes had to be retained to see a quotient class.

## The lowest interacting term

Use [corrected restriction](../../centralizer_20261222/RANK.md) to the signed rank-two block and $s=r-2$ free centres. Write $x_i\in V^*$ for the scalar triple of plane $i$. Retain precisely two singleton letters on each free plane. Singletons are the three undifferentiated scalar letters of level two and the two odd dotted first jets of level three. Each is of excess zero. If $n$ dotted singletons are free, the interacting level is
$$
 4r+14-4(r-2)-n=22-n .
$$
Each interacting coefficient has zero Cartan value, by transitivity and independence of the free monomials. Use letters $A=1,B=2,\ldots$ for the rows of a transposed Taylor diagram, with a subscript for its length in letters. Through level 26 at excess at most two the [rank-two calculation](../contour/CASCADE.md#coordinates) gives only the two zero-Cartan multiplicities of $DCC_8$ and their Taylor components. The lowest level is 20, so $n\le2$. At $n=2$ the interacting term is undotted, with flavour rows $(4,3,3)$, and the two free dots form the right singlet. Either they are both on one plane, or one is on each of a pair of planes. In the latter case keep a fixed order of the two odd variables.

After removing the determinant powers, the interacting space is the fundamental $V$ in each multiplicity. The total symmetric degree $2r-5$ is the highest possible in the product of this fundamental with the remaining scalar slots. It occurs once for each specified placement. Testing the fundamental by $\ell\in V^*$ gives, up to a constant two-component multiplicity column for each pattern,
$$
\begin{aligned}
 &\ell(v)\prod_{\substack{1\le k\le s,\ k\ne i\\\text{scalar planes}}}x_k(v)^2
 &&\text{both dots on plane }i,\\
 &\ell(v)x_i(v)x_j(v)
 \prod_{\substack{1\le k\le s,\ k\ne i,j\\\text{scalar planes}}}x_k(v)^2
 &&\text{one dot on each of }i,j.
\end{aligned}
$$
All relabellings of a nonzero pattern occur. The formulas also follow directly in bare slot counts. The two free dots account for the difference of the determinant powers in the conserved weights.

A scalar trace of degree $2k$ in a direction $w$ acts on this coefficient by
$$
 2\sum_{\substack{1\le i\le s\\\text{free planes}}}x_i(w)^{2k}.
$$
Indeed any positive interacting factor would require a zero-Cartan input below level 20. At interacting level 20 retain the entire polynomial in free scalars after multiplication. The free letters of the primitive have total degree $2s$ counting the two dots. An unused plane could be separated **last**, leaving an intermediate rank-three zero-Cartan class at level 20. There is none below 24. Independent sign changes require even length on each plane, so only the allocation two on each can contribute. These arguments apply also to polarized traces.

## Why one of the patterns must occur

First retain all possible free dotted counts. Extract $r-3$ pairs of the first scalar, leaving rank three at level 26. Use the first polarization of the primitive. By [adjacent descent](../descent/README.md) the rank-three coefficient is a nonzero multiple of $P_3$ plus a zero-Cartan marked term. Any marked correction here is a Taylor component of $FCC_{10}$ by the [lower labels](../contour/labels.txt). Multiply the resulting rank-three class by a defining quadratic $L$. The result is marked. The $EDCB_{12}$ component is nonzero for an appropriate polarization of $L$. The first row of $FCC$ is too long to contribute to it. The [rank-three line](../../so7_sp3_mixed_20261223/README.md#coordinates-for-the-18-products) and [four-singleton removal](../contour/CASCADE.md#matrices-and-exchange) give the column, up to a nonzero common factor,
$$
 \begin{pmatrix}0&1/12\\1&0\end{pmatrix}
 \begin{pmatrix}8\\3\end{pmatrix}
 =\begin{pmatrix}1/4\\8\end{pmatrix}.
$$
The compact component with the two tail dots free is nonzero. The two tail boxes are removed together with two flavour boxes in distinct columns. Equivalently use the horizontal-strip projection of the [mixed comparison](../contour/MIXED.md#associativity-fixes-the-relative-coefficient).

At fixed free singleton number the restriction on marked expressions commutes with the total linear Taylor substitutions. Thus if the entire four-singleton coefficient were zero its $EDCB$ projection would be zero too. In the unprojected coefficient an interacting $L$ would require level at most 18 before multiplication. So the free pair in the last plane was already present before multiplying. This proves nonvanishing for some number of free dots, allowing all marked changes in the intermediate rank-three coefficient.

The reverse Taylor operations replace a dot by a scalar flavour at leading order. They annihilate the chosen primitive. In fact they kill the lowest native reduction, and any first higher discrepancy would have zero diagonal in the [injective lower spaces](../support/README.md#vanishing-at-every-order). The operations [commute with restriction](../descent/CURRENT.md) **on all factors together**. They act linearly on the free jets, preserving singleton number on each plane. Take the largest free dotted count present in the nonzero coefficient. The reverse substitutions on the interacting block must annihilate that part separately, since cancellation from the free block would need one more free dot. The only lowest vectors in these two marked Taylor multiplets at rank two are at level 20. Thus $22-n=20$, proving $n=2$.

For any scalar relation annihilating the entire multiplet the corresponding polynomial on $s$ free triples must vanish. A nonzero coefficient above is a nonzero polynomial times a fixed exterior monomial, and cannot be annihilated by a nonzero polynomial in the scalars. The even power sums generate the signed invariant ring by polarization and induction on the number of occupied planes. This proves the support inclusion.

## Both patterns at four

On the flavour $(3,2)$ summand of $P_4 L$ the actual product is the [marked line](../mixed/RIGID.md) $(940,-609)$ of type $FECB_{14}$ up to scale. Remove a quartet of free singletons, then a pair on the other plane, retaining $DCC_8$. By the [two-step matrices](../contour/CASCADE.md#matrices-and-exchange) only $FCC_{10}$ contributes in this order. The column is the second coordinate times
$$
 \frac{375}{29}\begin{pmatrix}8/45\\256/45\end{pmatrix}.
$$
Write the embeddings in the reverse order, first appending the pair, then the quartet. To check which compact components survive, retain paths with the two final boxes in row four, so the preceding slots are ordinary scalar slots. In the rational strip convention the row sequence $(1,1,2,2,4,4)$ has coefficient $1/15$. It places both dots in the quartet. For a split pair move the second appended slot to the end by four adjacent transpositions. The remaining paths ending in $(4,4)$ have first four rows and coefficients
$$
\begin{array}{c|rrr}
 &(1,1,2,2)&(1,2,1,2)&(1,2,2,1)\\\hline
 &-1/360&-1/180&-1/60 .
\end{array}
$$
Projection on the three symmetric scalar slots of the quartet gives $-1/40$. These numbers are path coefficients before choosing component normalizations. Row four is graded symmetric, so on the two odd labels its ordinary tensor is alternating. Both components survive. The last scalar quadratic cannot supply either dot, and an interacting quadratic would again require level 16. This proves both nonvanishings on the primitive. [states.py](states.py) verifies the rational paths and each transposition squared.

## Five planes and above

At rank five hold fixed the symmetric form $q=x_1^2+x_2^2+x_3^2$, where a square denotes the symmetric tensor square. The six trace values are the entries of $2q$. For either nonzero pattern the corresponding test polynomials span all 21 quintics for a generic form. Take $q$ to be the identity. On each of the first eight rational orthogonal frames of [fibres.py](fibres.py) use all three coordinate linear forms as $\ell$. Clear the common frame denominator in each row. The [integer determinants](five.txt) on independent rows are nonzero separately for scalar allocations $(2,2,0)$ and $(1,1,2)$. Congruence gives the same conclusion on the open set of positive definite real forms. This set is Zariski dense. Thus every polynomial coefficient of a relation in the six traces vanishes. The argument applies coefficientwise over the loop field.

At $r\ge6$ the [quotient measurement](README.md#free-polynomial-actions) already proves freeness, so it also proves freeness on states. These tests make no assumption that every zero-Cartan state at the original rank is detected by such a restriction.
