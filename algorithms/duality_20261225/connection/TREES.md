# The maximal product at a fixed separation is unique

[Question](../SEPARATION_TEST.md) · [Ordered construction](MOMENTS.md) · [All other shifts](PRODUCTS.md) · [Current comparison](../../n4_current_20261221/README.md)

Take the physical sphere construction of [Kibe, van Leuven and Mathieson (2.22)–(2.35)](https://arxiv.org/abs/2612.11948) **before** integration, with the supercharge $Q=Q^4_-$ on the [full saturated face](../../su3_primary_20261220/CHANNEL.md#complete-cochains). In the homogeneous jet coordinates let $g=g_{\rm YM}$. The coefficient at power $m$ of the separated product loses at most $m$ letters. Its part losing exactly $m$ agrees with the order-$m$ term of [the separated ordered map](MOMENTS.md), evaluated with $\hbar=-\mathrm i g/(8\pi)$. In particular the maximal term of the physical sphere product at each order is the corresponding marked term. The comparison is on cochains in the specified coordinates.

## Inputs

Use the nonanomalous separated Ward identity on **singlets** and the hypotheses of the [current calculation](../../n4_current_20261221/README.md). For the product require the perturbative Wick expansion at separated points, tested against every saturated word at infinity, in the same homogeneous normal products. Separate the individual legs at the three punctures, with the [usual vertex count and local subtractions](../../g2_current_20261220/CURRENT.md#connected-terms), before contracting the invariant colour tensors. Use the whole output two-point form to raise the bra. In particular the free form is the graded Wick form on independent on-shell letters restricted to singlets. Retain the internal symmetry and rotations, including the left Cartan and the full dotted rotations. A component with external legs at only one finite point and infinity is smooth in the location of that point near the other finite point. Use massless scaling for these graphs at fixed subtraction scale, with powers of logarithms allowed. These are hypotheses on the local prescription. They exclude a finite endomorphism chosen independently on each contracted trace space.

Projection onto saturated outputs is compatible with the charge in this expansion. In the homogeneous frame $Q$ changes engineering energy by $1/2$ and left weight by $-1/2$ and increases all three internal charges by $1/2$. Thus it preserves the free bound. In particular only saturated outputs contribute to its saturated matrix elements. Keep all energies on that face before selecting the sphere average. Projecting just onto the subspace of exact zero energy above the bound need not give the cochain identity used here.

## The length bound

In a connected component at power $m$ write $r,t$ for its active input and output counts, $p=r-t$, $l,b$ for total input and output dotted degrees and $h$ for the change in $e=2J_L$. The rotation about the left Cartan acts on the separation $x$ by a common phase, in the convention that a free term $x^+\partial_+$ adds one plus dot. Denote by $\theta_i$ the count of flavour $i$. Internal charge conservation on that component and the free charge equations give
$$
 \delta\theta_i=(h-b+l)/2,\qquad h=3(h-b+l)/2+b-l+p,
 \qquad b-l=h+2p,\quad\delta\theta_i=-p.
 \tag{1}
$$
The angular dependence has circle weight $h$. At fixed radius the right rotation group $SU(2)$ acts transitively on the three-sphere. The component is valued in a tensor product of dotted spins with highest doubled spin at most $l+b$. At the point $(1,0)$ the right diagonal circle produces the same phase change on the separation as the left circle. Hence $|h|\le l+b$. This also follows by decomposing polynomials on the sphere. In particular
$$
 b\ge p .
$$
A nonempty component with no outputs is impossible. The bound on the number of legs is $r+t\le m+2$. Splitting each interaction and each endpoint correction into its elementary fields gives this count by subtracting two legs per joining edge. A local contraction of a subgraph preserves it. Vacuum graphs divide out. It follows that
$$
 p\le m,\qquad p=m>0\quad\Longrightarrow\quad t=1,\ r=m+1,\ b\ge m .
 \tag{2}
$$
Equality also requires tree connectivity with the elementary valence bound attained. The colour at order one is the Lie bracket, from the cubic vertex or the covariant derivative term. The count includes quartic vertices at order two. No hypothesis on their tensor relative to two cubic vertices is needed here.

A positive component at equality must meet **both** inputs. With one finite puncture its coefficient has no singularity at zero displacement. The engineering energy difference is $h$ by the saturated bound and internal conservation. Smoothness and homogeneous scaling then give a polynomial of degree $h\ge0$. Indeed a fixed homogeneous radial power times a log polynomial can be smooth at zero only with a Taylor polynomial of that degree and no logarithm. Its dotted spin has doubled value at most $h$. A single output has doubled spin $b=l+h+2m>l+h$, which is impossible. This argument concerns an individual component with its other legs at infinity. It does not apply to the three-puncture amplitude.

The free two-point inverse on singlets is implemented by contraction with the inverse letter metrics and graded symmetrization. One can do this before colour contraction because the induced tensor on the full output is invariant and restriction to the invariant subspace is nondegenerate. In particular there is no need to assign an inverse to a redundant matrix of traces. A positive two-point correction at equal weights has $h=0$ and strictly submaximal loss by the same one-puncture argument. So does each positive term of the inverse. Disconnected components have additive losses and powers. Thus only disjoint one-output trees between the lists survive at equality, together with free spectators. The assignments of interaction vertices to the components cancel the corresponding multinomial factors. At fixed separation spectator fields from the second list stay put and those from the first translate freely in the holomorphic Taylor argument. A free propagator joining the two bound letters at separated points would violate the zero-output test.

## Reducing the comparison to one tree

At order $k$ the divided charge $(4\pi/g)Q$ loses at most $k-1$ letters. Its equality component is $(-\mathrm i/(8\pi))^k Q_k$ by [the current theorem](../../n4_current_20261221/README.md). Keep loss $m-1$ at power $m$ in the separated product Ward identity. Both maps must attain equality. Thus the maximal part of the physical product is a chain map for the ordered differential at the stated coupling. Equation (1) of [the moment calculation](MOMENTS.md) gives a second such map with exactly the same free translation.

Induct on positive order $n$. We will prove equality on the individual active colours, deduced from identities tested only on invariant inputs. Hence at a first difference every forest with several trees cancels by lower orders. Write $D_n$ for the sum of the remaining one-tree differences, with their spectators. It satisfies
$$
 Q_0D_n=D_n(Q_0)_\otimes
 \tag{3}
$$
on two singlet lists. The single tree consumes $3n$ flavour slots on $n+1$ letters. At most one active letter has size one, where size is flavour count plus dotted count. Indeed two such letters allow at most $2+3(n-1)<3n$ flavours. The difference output is a single jet with at least $n$ dots and a uniquely prescribed flavour set. An invalid set gives zero.

Induct inside this order on total active input size, treating a bare scalar input first at equal size. The argument is polynomial in the three scalar values. At a generic choice of two of them their Lie words span the simple algebra, by [the regular Cartan and root interpolation argument](../../n4_current_20261221/README.md#testing-open-colours-using-gauge-invariants). Pair every nonscalar active letter separately with any such word in its own list. A selected scalar $T$ is tested by multiplying that list by $\kappa(T,T)/2$ for the invariant metric $\kappa$, then subtracting the test without this quadratic multiplied by its free translate on the output side. A translated scalar invariant is split closed. If the list without this factor is empty, the difference operation on that pair of lists is zero.

After subtraction the tree must use one scalar from the quadratic and all the intended nonscalars. A second scalar is forbidden. Without a selected scalar any replacement by a scalar spectator has smaller size or is the scalar case already tested. On the right side of (3) splitting an input adds one nonempty letter without increasing size, so every possible tree has strictly smaller active size. Scalar words are split closed at the input. This proves the vanishing of the right side in the test. The induction starts below size $3n$. The same subtractions work with repeated jet labels by applying the graded multilinear projection on their probe colours.

The surviving left side is the split on a single output paired with the spectator words, **including** the split on translated words. In a projection of smallest total dot number only the constant Taylor term of the spectators enters. At a generic scalar value the nonscalar probe colours are arbitrary, and the scalar probe, if present, is $T$. Identities with no extra bare scalar in the split therefore test the one-tree colour operation itself by varying $T$ and using polynomiality. For projections involving a bare scalar we give the additional argument below.

## Recovering a single output

First suppose the output has at least two dots, and all smaller dot counts have been settled. Project (3) to two letters with at least one dot each, keeping only the prescribed total dot count besides the bare scalar spectators. Higher Taylor terms of the spectators would require a tree with fewer output dots. They have disappeared. The single-letter split is injective on this projection. Indeed remove one dot to one letter and put the remaining dots and all flavours on the other. This determines the original label, and the colour coefficient is the transpose of a surjective bracket. For two identical odd labels the exterior sign combines the two placements, cancelling the split factor $1/2$. This gives zero difference. In particular the whole argument at $n\ge2$ is complete.

At $n=1$ suppose the one-dot output has some flavour. Split into one dotted gaugino and the undotted letter with all remaining flavours. With at least two flavours on that letter both split factors are nonscalars and the same injection applies. With one remaining flavour $f$ let $T$ denote that scalar value. The active colour tensor is a multiple of the bracket, so for probe colours $X,Y$ and arbitrary gaugino colour $Z$ the test reads, up to an overall sign,
$$
 \kappa([X,Y],[Z,T]).
$$
If there was no active bare scalar then $X,Y$ range independently at generic $T$. If there was one, (1) forces the other input to have all three flavours and the selected scalar to be $T$ itself. One of $X,Y$ is thus $T$. Take the other equal to $Z$ with $[Z,T]\ne0$ on a compact real form. The test is nonzero in either order. This forces the coefficient to vanish also in that case.

## The one-dot gaugino with no flavour

Here $n=1$ and the single output itself has zero split. Take the separation along $x=(\rho,0)$ with $\rho>0$. For $l$ input dots, $h=-1-l$ by (1). This saturates the negative circle bound. Hence all input dots have the plus label and the output is $\lambda_-$, since its right weight minus that of the inputs is $-1-l$. At this point it suffices to test that one coefficient. Rotation recovers the whole sphere.

In (3) now keep **two** dotted singles $\lambda_+,\lambda_-$ with the **same** arbitrary colour $H$ and no other nonscalars. They are independent odd coordinates. The direct split of any two-dot output vanishes on this test because $[H,H]=0$. The one-dot term can contribute through the first Taylor coefficient of the scalar spectators at the displaced input. The split of a once-translated scalar is the bracket of the plus gaugino with that scalar, times the common Taylor displacement. Indeed the two pieces of $[\Psi,\Psi]/2$ give the same divided coefficient. By the derivation rule the split rotates **every scalar word** there by this same infinitesimal colour transformation. All other spectator factors are at zero displacement. Thus if $X$ tests the active letter of the displaced list and $Y$ the other active letter, the unknown coefficient multiplies, apart from a common sign and the nonzero displacement,
$$
 \kappa([[H,X],Y],H).
 \tag{4}
$$
For the quadratic scalar test its remaining scalar transforms in exactly this way. Take $X=Y$ not commuting with $H$ on the compact form. Equation (4) is the nonzero squared bracket up to sign. This choice is possible also if either of the probes is the selected scalar. It follows that the one-dot coefficient is zero. A direct split test on the output alone would have missed it.

This finishes the dot, input-size and tree-order inductions. The argument used the Ward law only on pairs of **separately invariant** words. It proves the comparison for all cochain products in the specified local expansion, including individual mixed products of classes outside the protected span. The [regular frame and variation of the sphere product](PRODUCTS.md) are needed to pass from maximal terms to the entire perturbative multiplication.
