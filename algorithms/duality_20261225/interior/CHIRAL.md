# Isolated exceptional couplings and one weak ray

[Question](../CHIRAL_TEST.md) · [Analytic comparison and counts](README.md) · [The marked current](../connection/CONTACTS.md) · [The weak cusp](CUSP.md)

Use the physical $Q=Q^4_-$ of undeformed four-dimensional $\mathcal N=4$ Yang–Mills, and the chiral parameter $\tau$, with $\operatorname{Im}\tau>0$. Fix a finite set of physical weights. With the following hypotheses the exceptional couplings for the **dimensions** are locally finite in the upper half-plane. One weak ray in each theory suffices to identify the generic dimensions. The argument also gives the order of a possible crossing.

## Projection through a crossing

Assume local smooth finite spectral clusters as in [the analytic comparison](README.md#physical-inputs), now only smooth, containing all nearby zero states and their potential partners. Use a smooth positive metric. Assume the [contact identity](../connection/CONTACTS.md#ward-equation-and-hypotheses) at the actual interacting couplings with a smooth cap. Require that the full-space products and variations below are defined on the cluster vectors and can be passed through the indicated projections. No expansion at weak coupling is used in this step. All claims are local unless the assumptions hold on the full connected domain in question.

Let $e=2J_L$ denote twice the left spin weight, acting as a grading matrix. In the chiral identity $\partial_\tau Q=QA-AQ+cQ$ replace $A$ by $A+ec$ since $Qe-eQ=Q$. Use $A$ for the resulting connection below. Write $I$ for the inclusion of a local cluster frame and $P$ for its coordinate projection, with $PI=1$ and $IP$ the spectral projector. The radial operator commutes with $Q$. Thus for $q=PQI$,
$$
 QI=Iq,\qquad PQ=qP,\qquad
 \partial_\tau q=q\,a-a\,q,\qquad
 a=PAI+P\partial_\tau I .
 \tag{1}
$$
Indeed $(\partial_\tau P)I=-P\partial_\tau I$. Only the full cluster is differentiated. In particular the projection onto individual states becoming short is never differentiated.

On a disc of radius $\rho$ solve $\partial_\tau U=-aU$. For a bounded matrix function $f$ a right inverse of $\partial_\tau$ is
$$
 \mathcal T f(\tau)=\frac1\pi\int_{\text{disc}}
       \frac{f(\zeta)}{\bar\tau-\bar\zeta}\,d^2\zeta,\qquad
 \|\mathcal T f\|_\infty\le 4\rho\|f\|_\infty .
$$
This is the conjugate Cauchy–Green kernel, with area measure $d^2\zeta$. Solve $U=1-\mathcal T(aU)$ by contraction with $4\rho\|a\|_\infty<1/3$. The solution is invertible by its distance from one, and smooth inside by the local first-order elliptic equation. It respects all block symmetries of $a$. Equation (1) gives
$$
 \partial_\tau(U^{-1}qU)=0.
$$
In this frame every matrix entry is antiholomorphic. This is a complex change of coordinates, with no assertion of unitary parallel transport.

Maximal ranks are attained off isolated zeros of nonzero minors. On overlaps the dimensions agree wherever both descriptions attain generic ranks. Enlarging the cluster by positive eigenvalues adds only contractible pairs. Hence the exceptional set for the state dimensions is locally finite, and the all-point inequalities in [the local rank proof](README.md#local-proof) hold. A nonempty interval on a single fixed weak ray cannot be contained in such a set. This removes the interval-of-angles hypothesis of [the real-analytic proof](README.md#which-generic-value). The stronger conclusion uses (1), which arbitrary smooth or real-analytic matrices need not obey.

## Order of an interior gap

At $\tau_*$ use the local variable $t=\bar\tau-\bar\tau_*$. For each arrow apply ordinary analytic row and column operations. Choose the entry with the least order of vanishing, divide out its analytic unit, and eliminate its row and column by analytic multiples. Continue on the remaining submatrix. This gives a diagonal of powers $t^k$ and exact zero entries. Matrices of operations and inverses are bounded on a smaller disc. The same elimination splits a complex into pairs and permanent directions since the other two incident arrows have zero components along an eliminated pair by nilpotence and the absence of zero divisors.

The min–max principle bounds each ordered nonzero singular value above and below by constant multiples of the corresponding $|t|^k$. Smooth positive forms give uniform comparison with coordinate norms. For any nilpotent finite charge, the nonzero spectrum of $2\{Q,Q^\dagger\}$ consists of twice the squared nonzero singular values, each on both ends of its pair. This follows by splitting into the image, the image of the adjoint and the common kernel. Thus a gap $\Delta$ closing at the point obeys, with finite strictly positive bounds $c_1,c_2$,
$$
 c_1|\tau-\tau_*|^{2k}\le\Delta\le c_2|\tau-\tau_*|^{2k},
 \qquad k=1,2,\ldots .
$$
The order cannot change with the direction of approach. A scalar arrow $t^k$ with unit metric realizes each order in a finite complex.

## Products

Assume in addition the separated, subtracted [sphere-product identity](../connection/PRODUCTS.md#differentiating-a-sphere-product) and the [centralizer current identities](../connection/DESCENDANTS.md#chiral-insertion-on-the-other-currents) on the same neighbourhood. The left grade adds on a sphere product, so the replacement by $A+ec$ leaves the product equation unchanged. It changes only the scalar terms on generators of definite left grade.

Here are the projection terms. Write $\nabla$ on a map for its $\partial_\tau$ derivative plus the output connection times the map minus the map times the input connection, using $a$ on a finite cluster. Use tensor sums on input products. For a homogeneous map $T$ with parity $|T|$ write
$$
 \delta T=Q_{\rm out}T-(-1)^{|T|}TQ_{\rm in}
$$
with the relevant full or cluster charges and the graded tensor rule. Equation (1) implies $\nabla\delta=\delta\nabla$. Then $\nabla I,\nabla P$ are closed maps under $\delta$. Moreover
$$
 P\nabla I=0,\qquad (\nabla P)I=0 .
$$
The complement is contractible by
$$
 h=Q^\dagger\{Q,Q^\dagger\}^{-1}(1-IP),
 \qquad \delta h=1-IP ,
$$
where the inverse is **only on the complement**. Use a locally uniform separating gap there and assume the compositions with the inserted maps are smooth. Consequently
$$
 \nabla I=\delta(h\nabla I),\qquad
 \nabla P=\delta((\nabla P)h) .
$$
For a full product $T$ with $\delta T=0$ and $\nabla T=\delta H$ expand $\nabla(P T(I\otimes I))$, using the appropriate cluster for each factor. The first and last terms are exact by these two equations and the graded Leibniz law. The middle term is the projection of $\delta H$. This proves the homotopy equation on the clusters, including the moving-projection terms. The same argument applies to an odd generator with the additional scalar term in its derivative. Remove that term locally by a nonzero scalar, solving its scalar equation with the same integral kernel.

In the $U$ frames a projected product $T'$ therefore satisfies $\partial_\tau T'=\delta H'$. Subtract $\delta\mathcal T H'$ to obtain an antiholomorphic representative. The subtraction changes no cohomology products at **any** point of the disc. The same construction works for the descendant maps. In particular it keeps the flux homotopy for the barred charge of flavour other than four.

For the marked calculation take complete protected pure-scalar spaces in the specified degrees, with their internal rotations, products and the above descendants. Require the pure-scalar cohomology to have the protected multiplicities in the neighbourhood, with the scalar family used here spanning it. This is the half-BPS scalar input, and allows mixing at a fixed degree. On a disc with constant cohomology dimensions, both incident differential ranks are constant by maximality and the dimension formula. Nonvanishing minors give antiholomorphic closed lifts of a basis. If using a proper subfamily instead, its variation modulo boundaries must also be specified. Multiplying the lifts and applying the transported generators produces a finite list of antiholomorphic cycles $M$ which spans the marked family modulo boundaries, including at the centre of the chart. Equivalently, if using the original smooth columns with $\nabla M=Mb+qK$ for a recipe connection $b$ and a correction $K$ in these frames, the augmented incoming matrix has equation
$$
 \partial_\tau[\,q_{\rm in}\ \ M\,]=
 [\,q_{\rm in}\ \ M\,]\begin{pmatrix} a_{\rm in}&K\\0&b\end{pmatrix}
       -a_{\rm mid}[\,q_{\rm in}\ \ M\,] .
$$
Here the derivative of the columns uses just the target connection, and $qK=q_{\rm in}K$. Both descriptions give isolated rank drops. Finite symmetry projections use the constant averaging idempotent. Proper products involving additional unmarked cycles have the same generic rank argument by clearing denominators in bases of kernels. At a jump extra cycles must be included separately.

## What follows at inverse couplings

With these interior inputs and the separate weak-ray results in [the table](README.md), the unsigned, marked and outside dimensions agree for $SO(7),Sp(3)$ through 30 and for $SO(9),Sp(4)$ through 34 at $\tau,-1/(2\tau)$ off locally finite sets, using the basic coupling. Both signed families agree in the [growing window](../window/WEAK.md) at every rank in its range. The unitary counts through 36 and 28 for three and four colours respectively are unchanged at $\tau,-1/\tau$ off the corresponding sets. When comparing local spectra we disregard changes of global form affecting lines. The [terminal dimensions](../terminal/RADIAL.md) have the diagonal value at generic coupling in **every fixed finite range** for the classical groups considered there. These statements are conditional also on the corresponding weak inputs. The two excluded sets are united after pulling one back by the specified inverse map. Over countably many ranks and cutoffs the union is countable, without a claim of local finiteness for that union.

The argument only uses a complex coupling direction with a chiral variation, an isolated supersymmetric spectral cluster and, for products, the specified short family and its variation. It applies in a different theory when these inputs are supplied there. With several independent complex parameters the determinantal loci can have positive dimension. Even here two pencils with entries $\bar\tau-\bar\tau_1$ and $\bar\tau-\bar\tau_2$ can have unrelated exceptional points and the same generic dimensions. Neither equality at those points nor identification of the product tensors at inverse couplings follows from this argument.
