# A scalar test for nonperturbative changes of multiplication

[Test from rank five](upstairs/README.md) · [Question](FOURIER_TEST.md) · [Physical coordinates](SCALAR.md) · [First divided test](MIXED.md#the-second-coordinate-at-four-survives) · [Finite checks](mixed.txt)

At $SO(9)$ or $Sp(4)=USp(8)$ write $(x,y)$ for the marked coordinates of the fifteen-dimensional product of the first primitive with the defining quadratic scalar $L$. These are the [two axes at $FECB_{14}$](../mixed/line/README.md) modulo simultaneous changes of lift. The [rigidity argument](../mixed/RIGID.md) is linear algebra and also works over $\mathbb C$. Thus for generic inverse couplings the remaining test of **algebra isomorphism through level 34 fixing the traces** is
$$
 R_{SO(9)}(\tau)=R_{Sp(4)}\left(-\frac1{2\tau}\right),
 \qquad R=\frac{x}{y}.
$$
Use the physical inputs of [the marked and mixed comparison](MIXED.md#inputs). The ratio is intrinsic in the given recipe coordinates, independent of primitive scale and of the lift. In particular it is measurable using the quotient of the multiplication tensors, without assigning a norm to a class. No two-point metric enters the equality above.

## The limiting value from one more coefficient

We show that the **same** limit follows along a weak ray at each end,
$$
 \lim_{\operatorname{Im}\tau\to\infty} R(\tau)=-\frac{940}{609}.
$$
At the symplectic end both axes have simple zeros. The two first divided reductions are independent modulo the products of changes of lift. The [connecting calculation](../mixed/symplectic/README.md) identifies the leading product in this frame. This suffices for the limit.

At the orthogonal end the first axis alone vanishes to first order. Equality of the leading product with its ordered value does not by itself give this limit. Use the following additional finite-order inputs in the common homogeneous coordinates, with $g=g_{\rm YM}$.

* After contracting to the free face let the divided charge have the expansion $q=Q_0+g\,c Q_1+O(g^2)$, where $q=(4\pi/g)Q$, $Q_0$ is the split, $Q_1$ the ordered first correction and $c$ its [coefficient in the same form](../connection/README.md). Use the gap and first graph as in the weak proof. The bound on the remainder means a norm bound by a constant times $g^2$.
* Take separated cochain products through first order with remainder $o(g)$, including the mixed product. Require the [maximal-loss comparison](../connection/TREES.md) at order one, and the common universal preprojection through this order for closed marked recipes and boundaries. Use the ordinary scalar coordinates after removing their common weak normalization. The quadratic is unique at each flavour direction up to scale. No all-orders physical product identification is required here.

Use the [orthogonal input and alignment](../mixed/orthogonal/PRIMITIVE.md#the-product-in-the-ideal). Choose a leading representative of the primitive and a representative of its marked product on $(940,-609)$ for which the finite leading difference is a **split boundary**, before removing first images. Such representatives are supplied by the universal cycle $LX_0-W$ in that argument, subtracting the same lower marked product on both sides. Here $X_0$ lifts the chosen finite primitive, and $W$ is an identity solving $Q_0W=LQ_0X_0$ with the stated first-image condition. Any scalar multiple on the entire product can be removed by scaling the input. Using just an arbitrary representative modulo first images in this step could change an order-one comparison.

Contract the divided charge to the cohomology of $Q_0$, with fixed homogeneous projection, inclusion and homotopy. This projection acts on closed columns and transfers the products, including the corrections to projection and both inclusions. In these coordinates the residual divided charge is $g\,c d_1+O(g^2)$, where $d_1$ is induced by $Q_1$. After dividing by $g$ its incoming image is a graph with change bounded by a constant times $g$, by the attained nonzero minor and unchanged rank. Project the output onto the complement of its boundaries, using a fixed complement at zero and the varying incoming image. At zero choose the complement to contain the odd output $EDBBB_{13}$ and to project by Taylor type. The first matrix has zero incoming and outgoing rank at that output. On an $o(1)$ difference this last variation contributes $o(g)$ there. Here $o(g)$ means that division by $g$ gives limit zero. Representatives of a surviving input may be chosen with any prescribed leading cycle in the first kernel, including addition of first images by taking boundaries of the rescaled charge.

Subtract the aligned marked product from the mixed product. The difference on the split cohomology tends to zero. We claim its projection at $EDBBB_{13}$ is $o(g)$. The following checks account for the freedom in this assertion.

1. Any variation of the primitive in split cohomology, even just continuous, gives **zero** in this projection under leading multiplication. The [five possible length-eleven parents](mixed_check.py) obtained by removing a horizontal pair are $DCBBB,DDBBA,EBBBB,ECBBA,EDBB$. All five have zero classical cohomology for the orthogonal group. For the order-one product applied to a varying input one therefore needs only its limiting value. A scalar change of the quadratic can be absorbed in the input.
2. At the chosen leading length twelve, adjoining the quadratic and projecting to thirteen letters tests the maximal loss one. The separated product and the two contractions of the complex through this order agree with the ordered calculation by the specified inputs. For the marked column align its leading universal representative by a universal boundary. A remaining difference of first coefficients in this projection is a universal split cycle at odd length, hence a split boundary. This uses the current coefficient before finite evaluation.
3. The [first-order ideal equation](../mixed/orthogonal/PRIMITIVE.md#the-product-in-the-ideal) kills precisely this residual class modulo the full incoming split. Thus projection of the difference at thirteen letters has zero coefficient of $g$. The possible motion of the incoming first image was dealt with above. In particular no derivative of an individual normalized primitive is needed.

Expand the mixed product in the following regular basis of its span and lift changes. Use the 65 products of independent marked changes, the aligned column and the first axis divided by $g$ represented by the [closed classical identity](../finite/line/ORDERS.md#which-marked-direction-vanishes). At zero the first 65 are independent on the diagonal, the aligned column is transverse there in the zero-Cartan space, and the last column alone has nonzero odd reduction. After subtracting the aligned column, all coefficients tend to zero by independence. The first 66 basis vectors have odd projection bounded by a constant times $g$. The preceding calculation then gives $o(g)$ for the coefficient of the **divided** axis. The coefficient of the original first axis tends to zero. This proves the limit in the prescribed coordinates.

## Continuation through jumps and the weak end

On the regular set the ratio is antiholomorphic by [the two-scalar derivation](SCALAR.md). Assume the same smooth finite spectral cluster and chiral homotopies in a neighbourhood of each possible jump. The ratio extends **meromorphically in $\bar\tau$** across it. In local frames the charge matrices and representatives of products can be taken antiholomorphic by [the projection calculation](../interior/CHIRAL.md#products). For traces at a fixed homogeneous type remove the common scalar term by an integrating factor, and subtract a charge boundary using the same Cauchy integral as for products. All linear solves, including the choice of a primitive modulo marked columns, can now be done over the field of meromorphic germs. Nonzero minors invert there. The two axes have the same integrating factor, which cancels. The resulting scalar agrees with the specified ratio on the punctured regular disc. This construction assigns no multiplication to extra states at a jump.

Here are two sufficient sets of end conditions. Use period one of the local theory in $\operatorname{Re}\tau$ with trivial action on the ratio.

* If the weak estimates above and the nonzero minors of the regular bases hold uniformly in the angle, the ratio is bounded near infinity. This suffices.
* Alternatively use the [periodic growth hypotheses](../interior/CUSP.md) on complete clusters, with the product and recipe homotopies, maps and column representatives bounded by powers of $\operatorname{Im}\tau$ in periodic frames. Require the scalar connection terms for marked columns to obey the same inverse-height bound as the cluster connection. In this case only one weak ray is needed for the finite-order calculation.

For the second version pass to periodic frames of polynomial growth with inverses of polynomial growth using the construction there, also on each scalar recipe line. Write $u=\operatorname{Re}\tau,\ v=\operatorname{Im}\tau$. For the homotopies one needs a periodic solution of $\partial_\tau h=f$ of polynomial growth. For the mean integrate $2\mathrm i f$ in $v$. For the mean-zero part use (2) of [that construction](../interior/CUSP.md#a-periodic-frame-of-polynomial-growth) on $2\mathrm i f$, with the indicated negative weight in the norm. Subtract the charge differential of $h$ on a map or a column. This gives periodic antiholomorphic representatives of polynomial growth on the end. They induce the very same operations on cohomology. This argument requires only smoothness inside the end and the stated bounds. Frames of generators at a given length, excess and dotted count use one common scalar factor.

Consequently the data for the solves extend holomorphically in $z=\exp(-2\pi\mathrm i\bar\tau)$ at zero by Cauchy's estimate on logarithmic growth. The same minor argument makes the ratio meromorphic there. A pole is impossible by the finite limit on one ray. Either set of conditions now gives the **convergent** expansion
$$
 R(\tau)=-\frac{940}{609}+
 \sum_{\substack{k\ge1\\\text{Fourier modes}}}c_k
           \exp(-2\pi\mathrm i k\bar\tau)
$$
on some whole weak end. At fixed sufficiently large $v$ the coefficient is
$$
 c_k=e^{2\pi k v}\int_0^1 R(u+\mathrm i v)e^{2\pi\mathrm i k u}\,du ,
 \qquad k\ge1 .
$$
A nonzero first mode of index $k$ gives
$$
 \lim_{v\to\infty} e^{2\pi k v}
 \left|R(u+\mathrm i v)+\frac{940}{609}\right|=|c_k|
$$
uniformly in $u$. In the chirality convention of the [microscopic insertion](../../instanton_current_20261220/INSERTION.md), the allowed modes have anti-instanton orientation. There is no independent coupling power multiplying such a mode. This is a statement about a normalized projective product. It is stronger than a rate bound on a raw matrix element.

## A necessary modular test

This part assumes equality at inverse couplings **to derive a falsification criterion**. It is not used above. Periodicity at the second end then makes $R_{SO(9)}$ invariant also under
$$
 \tau\longmapsto\frac{\tau}{1-2\tau}.
$$
Together with $\tau\mapsto\tau+1$ this gives $\Gamma_0(2)$ up to the central sign. Indeed the two matrices and the sign contain translation by two and its conjugate by inversion, generating the principal subgroup of level two, and reduction modulo two supplies the remaining coset. The two cusps are infinity and zero, with local coordinates given by the two expansions above.

If the ratio has no poles in the upper half-plane, it defines an antiholomorphic function on the compact modular curve and is constant. In particular **one nonzero mode and absence of interior poles would disprove the marked identification**. If the first deviations have orders $k_B,k_C$ at the two ends, any nonconstant common function needs at least $k_B+k_C$ poles counted with multiplicity on the compact curve. Subtract the common constant and count zeros and poles of its divisor. If all modes vanish at either end, equality would force constancy at both by continuation.

The pole assumption matters. For example with Dedekind's eta function $\eta$, use $T=(\eta(\tau)/\eta(2\tau))^{24}$. It is the ratio of the two weight-twelve modular discriminants and hence invariant under $\Gamma_0(2)$. Its leading term at infinity is $\exp(-2\pi\mathrm i\tau)$ and $T(-1/(2\tau))=2^{12}/T(\tau)$. Adding the conjugate of $T/(T^2+2^{12})$ to the common constant gives a nonconstant Fricke-invariant example with the two required limits and two interior poles on the curve. This is a mathematical control. No coefficient $c_k$ has been shown nonzero in either gauge theory.
