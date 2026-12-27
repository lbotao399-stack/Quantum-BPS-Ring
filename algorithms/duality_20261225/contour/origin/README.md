# A fifteen-dimensional marked space killed by every positive scalar trace

[Question](../ORIGIN_TEST.md) · [Quartic test](../CURRENT_TEST.md) · [Coordinates](../../mixed/line/README.md) · [Exact checks](CHECKS.md) · [Physical ratio](../FOURIER.md)

Consider $SO(9)$ and $Sp(4)=USp(8)$ in undeformed $\mathcal N=4$ Yang–Mills. Use $j=2(E+J_L)$ for the level, with energy $E$ and left spin weight $J_L$. The marked space consists of products of protected defining traces and their translated short multiplets. At $j=34$ there are two marked copies with zero Cartan value in the lowest type $FECB_{14}$. Letters $A=1,B=2,\ldots$ give the transposed Taylor rows and the subscript counts letters. Suppress the fourth determinant power in the conserved flavour weights. Both copies have flavour rows $(3,2)$ and dimension 15. Use the two [specified recipe columns](../../mixed/line/basis.txt), in their given order. The first is the kernel of [separating one plane](../CASCADE.md#what-one-plane-cannot-see).

**The whole first copy is killed by every positive-degree scalar trace.** It is a nonzero subspace of the scalar socle, meaning the elements annihilated by the positive-degree scalar ideal. The other copy gives exactly 81 independent products with one scalar quadratic. This is the same answer for **any** linear combination with nonzero second coefficient.

| Flavour rows after removing four determinants | Taylor output | Dimension | First copy times the quadratic | Second copy times the quadratic |
|---|---|---:|---:|---:|
| $(5,2)$ | $HECB$ | 42 | 0 | 42 |
| $(4,3)$ | $GFCB$ | 24 | 0 | 24 |
| $(4,2,1)$ | $GEDB$ | 15 | 0 | 15 |
| $(3,3,1)$ | $FFDB$ | 6 | 0 | 0 |
| $(3,2,2)$ | $FEEB$ | 3 | 0 | 0 |

The 90 inputs are the product of one fifteen-dimensional copy with the six polarizations of the defining quadratic $L$. For the actual fifteen mixed products of the first unmarked multiplet $P_4$, the repeated multiplication thus has rank $81$ at $j=38$. In particular, the [six-dimensional associativity constraint](../associativity.py) vanishes identically on the **entire** marked plane of multiplicities. Three further components vanish for a finite-colour reason. Neither operation fixes the ratio of the two marked coefficients.

## Hypotheses and scope

For the ordered relative theory allow Laurent series in the loop variable after removing state torsion. Use the [constant relations through 34](../../level34/MARKED.md), [through 30 at rank three](../../../so7_sp3_mixed_20261223/README.md), the [ordered contour identity](../ORDERED.md) and [corrected block restriction](../../../centralizer_20261222/RANK.md). No lower bound on the full state dimensions at levels 37 or 38 is needed.

For the physical conclusion use the [short Ward and scalar hypotheses](../README.md), [polynomial restriction](../CARTAN.md), and [marked dimensions and relations](../RELATIONS.md) at the two lower cutoffs. Use the [partial-vacuum assumptions 1–3](../VACUUM.md#what-is-required-of-low-energy-matching) from rank four to three on marked expressions through level 38, including the coefficients with dotted singletons. As usual, include complete short multiplets when testing a projection. Use the same hypotheses on any further scalar operations invoked. For the statement about $P_4$ take the [nonzero second coordinate](../MIXED.md#the-second-coordinate-at-four-survives), proved near each weak end under the inputs there. These results do not require S-duality. They compare the indicated operators in the two theories separately.

## Two measurements with complementary ranks

Let $C$ be the odd generating field and $\theta_k$ an odd flavour coordinate. Consider the once-translated quartic action $\theta_h(\partial_{\theta_k}C)^3$ for $h\ne k$. On marked expressions it replaces one Taylor slot by three symmetric slots after transposition. Its action on the first copy has 16 letters, excess $2J_L=2$ and two dots, hence level 38. The twenty possible Taylor diagrams of size 18 have at most two boxes below row three. They are precisely the [list in the replay](bounds.txt) obtained by removing one corner of $FECB$ and adding a horizontal triple. The possible intermediate diagrams are $EECB,FDCB,FEBB,FECA$. This includes channels whose **lowest** level is 37. The five quadratic outputs are among these twenty.

Work separately in each universal multiplicity space. The diagonal test places all letters on the four signed eigenplanes. For a second measurement separate one plane and keep its free singletons, meaning scalars or dotted first jets. Project the other three planes to the interacting marked algebra. Keep the following free lengths and lower transposed diagrams.
$$
\begin{array}{c|c|c}
\text{free letters}&\text{interacting letters}&\text{lower diagrams}\\ \hline
4&12&EDCB,\ FCCB,\ FDCA,\ GCCA,\ GDC,\ HCC\\
6&10&FCC
\end{array}
$$
At each lower diagram divide out all its [known relations](../RELATIONS.md). The measurements on universal expressions kill actual relations. Take their joint rank, including the diagonal. For a lower bound on relations, propagate only relations already known, by taking products, translations and allowed quartic contours. The two bounds meet in each of the twenty spaces. Counting independent measurements in that order gives
$$
 22\,988=\underbrace{12\,945}_{\text{relations}}
          +\underbrace{10\,005}_{\text{retained diagonal}}
          +\underbrace{38}_{\text{additional measurements}} .
$$
These are sums of multiplicities at fixed input types. They do not count physical charge positions. On the five product rows the narrower calculation reads
$$
\begin{array}{c|rrrr}
 &\text{universal}&\text{relations}&\text{diagonal}&\text{additional}\\ \hline
 HECB&1844&1092&746&6\\
 GFCB&1204&744&456&4\\
 GEDB&1137&756&377&4\\
 FFDB&456&319&137&0\\
 FEEB&339&238&101&0
\end{array}
$$
The [matrix argument](CHECKS.md) explains why nonzero modular minors on the two sides prove a characteristic-zero result. In particular we never turn a modular zero on a product into a vanishing assertion.

## The last relation

At $FEEB$ the two finite-field calculations reach 237 relations before the last substitution, with a kernel of dimension 238 on the diagonal. In one calculation use the quartic replacement
$$
 FECAA_{14}\ \longrightarrow\ FECA\ \longrightarrow\ FEEB_{16}.
$$
In the other use $GECA_{14}$ through the same intermediate diagram. Neither source is contained in $FEEB$. In each case only the indicated removal can give an admissible triple. The missing contraction in the span of the off-diagonal currents would merely add a horizontal pair, impossible from either source.

Here is a check of this argument for the actual Taylor slot space with three even and two odd directions after transposition. By [polarization](../../../so9_sp4_marked_20261221/CURRENT.md#tree-action), the allowable cubic and dual tensors span the kernel of contraction to a symmetric pair. On moving the dual to the output, a map between covariant tensors decomposes over the common diagrams obtained by adding a horizontal triple to the source and one box to the target. For the two choices the respective common diagrams are $FEEBA$ and $GEEB$, each occurring once. Both are admissible, so the nonzero path in unrestricted dimension remains nonzero. Indeed the multiplicity maps are matrices of permutation idempotents and specialization only deletes forbidden diagrams. Contraction is onto, and a map vanishing on its kernel factors through the absent two-box summand. Thus this path is realized by allowed operations on the original relation multiplet. Either calculation raises the rank to 238. This removes a spurious signal in a test using only products and translations.

## Why the first copy vanishes in every test

Both copies vanish on the full diagonal. The first vanishes after separating one plane with **all** free jets retained, including the term independent of the free fields. Multiplying it by the quadratic still has zero restriction. The quartic variation on the marked recipes commutes with this separation. In fact it is a derivation and on each defining trace the blockwise result is the sum of the two variations, since the cube of a block-diagonal matrix is block diagonal. This calculation can be made on the free recipe algebra using the [exact short rule](../README.md#quartic-operations) or its [ordered version](../ORDERED.md). Use the inherited form, or remove the common nonzero normalization in the variation. The variations preserve the respective relation ideals. Consequently the full quartic output also vanishes on all tests.

The coefficient maps commute with Taylor substitutions on the two sides together. The covariant Taylor summands at fixed size split by the permutation idempotents, so projecting to any of the twenty types preserves the vanishing of the full restriction. Equivalently decompose the complete kernel of the restriction into the simple covariant tensor modules. An identity first seen on the lowest copy extends to its translates under the linear substitutions. Thus the matched rank bounds kill the quadratic products and the whole quartic variation of the first copy.

For the second column, on $HECB,GFCB,GEDB$ the free length-four projection to $FDCA_{12}$ alone already gives a nonzero minor modulo the lower relations. The compact product is precisely the horizontal pair on each of the five lowest diagrams up to a nonzero Clebsch–Gordan factor. Indeed all three diagrams of a multiplication path have the two tail dots on the input side and no change of the tail, so the minimum-level component is the ordinary three-flavour Pieri map with both boxes added above the tail. It is nonzero by projecting the symmetric pair at that minimum level. Thus each detected map acts on the whole irreducible flavour copy. The remaining two rows have zero diagonal and zero rank beyond the diagonal. This proves the five product ranks.

## Every higher scalar degree

Fix an element of the first copy. Choose two different scalar directions $X,Y$ and let the quartic act by substituting $Y\mapsto X^3$, killing $X$, with the common nonzero factor removed. The preceding argument shows that it kills the fixed element as well. If every trace of degree $2k$ annihilates this element, apply the derivation to its product with $\operatorname{Tr}(YX^{2k-1})$. The result is precisely its product with $\operatorname{Tr}X^{2k+2}$. Start with the quadratic, use flavour rotation and polarize at each step. This proves annihilation by the whole positive scalar ideal. It suffices at rank four to reach degrees four, six and eight. Higher even powers reduce by Newton identities in the four squared eigenvalues of a single scalar and then by polarization.

If $(x,y)$ are the two coefficients of the fifteen mixed products, **all further positive scalar multiplications depend only on $y$**, at every degree. The first copy itself is a genuine nonzero marked space obtained by one division. Its scalar annihilator does not turn it into a new quantum fortuitous generator. In particular a variation of $x/y$ hidden at the origin could be missed by every such scalar test.
