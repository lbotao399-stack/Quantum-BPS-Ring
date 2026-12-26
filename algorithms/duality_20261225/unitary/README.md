# Multiplication at inverse couplings in the unitary theories

[Question](TEST.md) · [Rank jump](ZERO.md) · [Cartan line](LINE.md) · [Marked relations](MARKED.md) · [Reproduction](CHECKS.md)

Consider the local $Q^4_-$ cohomology of four-dimensional $\mathcal N=4$ Yang–Mills. Mark the polarized defining scalar power sums of degrees two through $N$, all their short descendants and their products. Use $j=2(E+J_L)$ for radial energy $E$ and left spin component $J_L$. Keep the multiplication for every pair whose levels add to at most the cutoff. Equivalently, divide by the ideal of higher levels.

**Under the inputs below the entire truncated local algebras at generic $\tau$ and $-1/\tau$ are isomorphic, fixing the marked expressions.** The proof works between any two generic points of the connected domain. The counts include the identity.

| Lie algebra | Through $j$ | Physical components | Marked | Outside |
|---|---:|---:|---:|---:|
| $\mathfrak{su}(3)$ | 35 | 158,642,489 | 158,635,297 | 7,192 |
| $\mathfrak{su}(4)$ | 31 | 87,038,125 | 87,037,646 | 479 |

This compares complex charge-preserving multiplication. It leaves the two-point metric, a canonical operator transport and extended operators open. For a change of global form use the usual local identification on the sphere without line insertions. Bundles on $S^4$ lift across the central quotient because $H^2(S^4,\mathbb Z_N)=0$. The calculation uses no assumed duality map between distinct gauge couplings.

At three colours there is a [new simple product zero](ZERO.md). One projection of the level-30 class times the quadratic gives a twenty-four-dimensional representation inside the marked space. Its rank on multiplicities is $559$ at tree level and $560$ on the weak ray. This fixes the normalization freedom relevant to comparing the products. At four colours all mixed products start at or above $28+4=32$, so the result through 31 follows already from the [marked kernels](MARKED.md) and equal dimensions. There is a separate [collision test](MARKED.md#a-maximal-unitary-collision-inside-the-signed-groups) for the signed theories.

## Inputs

* Use the [finite weak graphs, state and product hypotheses](../../quantum_fortuity_20261224/CUSP.md#physical-inputs) for three colours through 35. At four apply the same state hypotheses, including the separated scalar tests, through [level 31](../../su4_window_20261221/level31/README.md#complete-counts). Use the full compact and magnetic spectra of [three](../../su3_window_20261221/level35/README.md) and [four](../../su4_window_20261221/level31/README.md) colours on that weak ray. The weak argument uses the indicated gaps, no new branches, the finite limiting operations, the current inputs and the hypotheses of the partner exclusions. At three include the [first-order separated product and current comparison](ZERO.md#physical-inference). No all-orders equality of physical and ordered products is required.
* Use the physical [short contour identities](../contour/README.md), including the half-BPS and two-scalar input, [polynomial restriction](../contour/CARTAN.md) and the unitary centralizer action by derivations with its radial adjoints. These assumptions apply on the physical domain in use. They specify the scalar coordinates and the normalization of short descendants.
* For continuation use the [chiral cluster equations](../interior/CHIRAL.md#products) on a connected domain, including the product homotopy, current variations and [two-scalar connection](../contour/SCALAR.md). Preserve the compact rotations and charge conjugation. Generic excludes the locally finite exceptional loci of the finite tests and their inverse-coupling preimages. The local weak conclusions do not require continuation.

## Which mixed products matter?

Write $A=1,B=2,\ldots$ for the row lengths of a transposed Taylor diagram and put the input length in the subscript. These label weak copies. The conserved quantities are the [physical labels](MARKED.md#keeping-all-physical-labels). After removing every translation and substitution descendant, there are sixteen unmarked lowest copies through 35 at three colours. Only two start before 32.

| Input | $j$ | $2J_L$ | Sign | Polynomial Cartan multiplicities at its lowest labels |
|---|---:|---:|---:|---|
| $BBBBB_7$, the singlet $X_7$ | 24 | 3 | $-$ | $1$ at $BBBBB_7$ and $0$ at $DDD_9$ |
| $GDD_{10}$, R-007 | 30 | 5 | $-$ | $178$ at $FCCB_9$, of which 81 are marked |

Take lowest lifts of the two copies. At both couplings the [physical scalar dressing](../../quantum_fortuity_20261224/CUSP.md#the-scalar-test-on-the-physical-singlet) of $X_7$ stays nonzero. More precisely, projecting the product with the quadratic to the $(2,0)$ flavour representation gives a marked class with injective restriction at its lowest labels. It is nonzero on the weak ray by [the classical diagonal](../../quantum_fortuity_20261224/CARTAN.md). Its nonzero value modulo products of changes of lift continues by the compact minor argument, as explained below. Normalize the single Cartan coordinate to agree. For R-007 the [six constraints and one nonzero minor](LINE.md) align the polynomial values by one scale and one marked change. The other unmarked lowest generators first occur at 32 or later and cannot multiply another positive class inside the cutoff.

It suffices to multiply descendants of $X_7$ or R-007 by a **single** short trace. For two or more short factors use associativity. Every intermediate product with a remaining positive factor is at level at most 31. Inputs involving two unmarked factors are above the cutoff.

## All distributions of derivatives

Let $s$ be the unmarked lowest diagram. On the tensor product with the degree-$m$ trace, divide by simultaneous translations in the Taylor model. The unmarked copy has the full exterior family of translations by the [nonrow lowering calculation](../../su_windows_20261220/PROOF.md#taylor-lowering). Move translations to the other factor by Leibniz. This quotient has exactly the character of $s$ times the short hook $(m,1^k)$ for each number $k$ of remaining translations. Indeed changing from the translations on the first factor to diagonal translations is triangular with identity on the diagonal by exterior degree on the first factor. Thus the tensor is free for these simultaneous translations. This argument treats independent distributions of Poincaré and spacetime derivatives.

Decompose the resulting tensor by Littlewood–Richardson and retain all diagrams in the $3|2$ hook at their minimum levels. The quotient by total raisings is isomorphic to the kernel of all lowerings by the positive form. The same lowest labels generate the same representations, including any null descendants, since commuting the adjoints to the right fixes the Gram matrices on raising words. One can do this counting on weak Taylor characters and use the physical labels at both points. [products.py](products.py) checks the hook calculation by horizontal and vertical strips and separately by lattice words.

There are 18 lowest channels with $X_7$ and the quadratic, 13 with $X_7$ and the cubic, and five with R-007 and the quadratic. For each output compare **all** lowest copies of the same physical labels and sign. In 28 of the 36 channels every such copy is marked and detected on the Cartan. Hence the multiplication there is fixed by the aligned polynomial values. The remaining eight inputs are simple and have distinct physical labels.

| $j$ | First input | $m$ | $k$ | Product diagram in the tensor | New lowest output outside the marked image |
|---:|---|---:|---:|---|---|
| 32 | $X_7$ | 2 | 2 | $DCCBB_9$ | one of two copies |
| 34 | $X_7$ | 2 | 2 | $DBBBBAA_9$ | one |
| 34 | $X_7$ | 2 | 2 | $CCBBBB_9$ | one |
| 35 | $X_7$ | 2 | 2 | $CBBBBAAA_9$ | one |
| 35 | $X_7$ | 2 | 3 | $DCCBBA_9$ | one |
| 34 | $X_7$ | 3 | 2 | $ECCBB_{10}$ | zero by the cubic contour below |
| 34 | R-007 | 2 | 0 | $IDD_{12}$ | one |
| 35 | R-007 | 2 | 0 | $HDDA_{12}$ | one |

The [tree product ranks](receipt.txt) equal the full dimensions $50,28,7,4,196,9,44$ on the seven indicated diagrams. Each has a lowest unmarked copy at the displayed length. At $DCCBBA_9$ one of the two unmarked copies is already a translate. At $DCCBB_9$ the other physical lowest copy comes from $EDDB_{10}$ and is independent of the product. The tree products therefore give a nonzero class in the physical quotient by marked states and **all** simultaneous raisings at each of the seven labels. There is just one possible source in each case, so these contributions persist by the corresponding weak minors.

## The cubic contour

For the remaining input the possible unmarked output is the positive class at $FDDB_{11}$. At level 34 the two new translations in $(3,1,1)$ must both be undotted, since $24+6+2\cdot2=34$. Modulo simultaneous translations take them both on the cubic.

Use the odd Taylor field $C$ with flavour coefficients $x_i$, double coefficients $B_{ij}$ in the order $i<j$, and triple coefficient $C_{123}$. Take the normalized constant contour of the twice-translated $\operatorname{Tr}x_1^3/3$. By the [short rule](../contour/README.md#quartic-operations), up to the common orientation it varies $C$ by the traceless part of $(\partial_{\theta_1}C)^2$. On the Cartan this gives
$$
 \begin{aligned}
 \delta x_1&=0,&\delta x_2&=-2(x_1 B_{12})_{\rm traceless},\\
 \delta B_{13}&=0,&\delta B_{23}&=2(x_1 C_{123}-B_{12}B_{13})_{\rm traceless}.
 \end{aligned}
$$
The variation is odd. The once-translated quadratic $U=\operatorname{Tr}(x_2 B_{13}+x_1 B_{23})$ obeys
$$
 \delta U=2\operatorname{Tr}(x_1^2 C_{123}-2x_1B_{12}B_{13})
       =2[\theta_2\theta_3]\operatorname{Tr}(\partial_{\theta_1} C)^3/3
$$
in the short recipes. Trace subtractions vanish against the remaining traceless letter. The expression is the polarized cubic descendant. The identity also follows from injectivity on this low marked output.

Now $X_7 U$ belongs to the marked subspace. Its tensor starts at level 28 and cannot map into descendants of the singlet at 24. At 30 the only other unmarked lowest copy has $2J_L=5$, while this product has $2J_L=4$. The contour changes $j$ by four and $2J_L$ by one, so $\delta X_7$ has positive sign at 28 and is marked. The derivation law on $X_7 U$ puts $X_7\delta U$ in the marked algebra. Flavour transformations span the whole undotted cubic hook bottom. This removes the possible $FDDB_{11}$ component. No zero-Cartan marked lowest copy has these labels, so its product is fixed too.

## From the maps to an isomorphism

For the normalization of $X_7$ on the whole regular domain one can avoid continuing a choice of lowest lift. In the full compact source modulo marked states at 24 there is a single copy. The tree diagonal functional of [the singlet test](../../quantum_fortuity_20261224/CARTAN.md#a-two-coefficient-test) kills the diagonal of every marked change. If the quadratic tensor of $X_7$ were obtained from one marked change, restriction and cancellation of a nonzero quadratic would contradict that functional. This noncontainment persists on the weak ray, since the marked multiplication is already fixed. It continues by rank on the full compact source modulo the simultaneous products of marked changes. If the lowest lift had zero restriction all its scalar quadratic products would vanish by injectivity on the lowest outputs. Thus its single coordinate remains nonzero generically.

For the seven nonzero product tests use the ranks of proper products modulo the marked image and the images of the forward supersymmetries and translations. Those matrices are antiholomorphic in local frames up to nonzero scalar factors by the [chiral equations](../interior/CHIRAL.md#products). The character computation fixes the quotient dimensions. Consequently the seven nonzero ranks persist generically. Their upper bounds and the vanishing in the eighth channel follow from the pointwise representation and contour arguments.

Align the two input lifts as above, and use the **actual seven products** as the corresponding output lifts. There is no competing product at any of their lowest labels. Match the remaining lowest complements freely and extend by the common algebra of raising operators. This gives an invertible linear map. It preserves all marked products by [the relation test](MARKED.md), and all mixed products by construction on the lowest channels and equivariance on their descendants. This proves the comparison in the stated range.
