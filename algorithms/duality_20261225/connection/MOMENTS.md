# Recovering the product before the angular integral

[Question](../SEPARATION_TEST.md) · [Uniqueness on singlets](TREES.md) · [Physical product](PRODUCTS.md) · [Closed forest formula](BINARY.md) · [Exact tests](CHECKS.md)

Use the cubic $\mathcal N=4$ superfield on the [ordered jets](../../n4_d2_20261219/WARD.md#the-ordered-integral), including the prescribed conversion of the field, dotted argument and loop variable throughout the operations. Assume the quantum master equation, two-input identity of the [marked-edge construction](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L2924-L2968) and its [current integral](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L3134-L3158). The argument determines an operation at **each nonzero separation** from these local identities. It does not assume an identification of the physical and twisted position-space integrals.

For two input lists $A,B$ put $B$ at the origin. Denote by $x$ the displacement in the holomorphic Taylor argument of $A$, so a free letter there is translated by $x$. Its scale is fixed by the [letter dictionary](../../su3_primary_20261220/CHANNEL.md#complete-cochains). Write $\mathbf Q$ for the full ordered differential. There is a family of maps $P(x)$ on singlets, with finite coefficients at each set of input and output degrees, satisfying
$$
 \mathbf Q P(x)=P(x)\mathbf Q_\otimes,\qquad
 \int_{|x|=1} P(x)\,d\omega(x)=\star.                                  \tag{1}
$$
Here $\mathbf Q_\otimes$ acts on both inputs with the graded Leibniz sign, $d\omega$ is invariant probability measure on the unit three-sphere and $\star$ is the marked product. At order zero $P(x)$ multiplies the translated first input by the second. At higher orders it is the sum of **disjoint** trees with these translated or untranslated spectators. A tree of order $n>0$ uses $n+1$ input letters touching both lists. It returns one letter with at least $n$ dots. It consumes $n$ slots of each of the three flavours. All colour contractions, exterior signs and symmetry factors are those of the marked graph. In particular an order-one tree has bracket colour. The averaging in (1) is common to all the trees.

Throughout, the ordered operations use the same loop coordinate as the differential. To see why there is no adjustable triangle constant for (1), start with the [cubic fan and common bracket](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L4080-L4129) and pull back **both** operations by the same linear field and argument dictionary. The constant charge factor is divided out on both sides of Leibniz. At order $n$ a fan has $n$ additional interactions and $2n$ additional physical contractions over the split. A marked forest has exactly the same increments over the free product. Both lose $n$ more letters than at order zero, remove $n$ extra slots of every flavour and add $n$ extra dots of each kind. Thus each scalar conversion per order is carried by the same $n$-th power, with the invariant form kept in the contractions. The [ordered-simplex calculation](../../n4_d2_20261219/WARD.md#the-ordered-integral) gives the fan with the native pair coefficient. The physical value of that coefficient is fixed by the [quadratic residue](../../n4_current_20261221/PAIR.md). In particular one cannot change the product coefficient while holding the ordered differential fixed and still have (1) with the tree support below, by [uniqueness](TREES.md).

## Moments which are chain maps

Use an independent decoupled even holomorphic spectator at $A$ in addition to the auxiliary pair. The spectator jets are free with zero differential. Their exponential generating variable is $p$. Take derivatives on the contracted auxiliary field, with generating displacement $z$ oriented from $A$ to $B$. The auxiliary current is denoted by $w$. In the [Kirchhoff integral](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L2049-L2094) these operations add $p$ to the injected momentum at $A$ and insert $\exp(-w z)$. Indeed the surviving spectator is at $A$ and a displaced contraction inserts the current of that edge with the minus sign. All coefficients in $p,z$ satisfy the two-input chain identity. To see this, apply it to the two decorated operators with the free pair, project to the constant coefficient of the pair and extract the jet of the spectator. All three operations commute with the differential. Differentiating a free field affects neither its vanishing differential nor its parity.

We compute these coefficients using projective resistances, with resistance one on the auxiliary edge. This is a section of each positive ray. It preserves the oriented projective integral, with orientation fixed by the free answer $AB$. The [forest argument](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L3689-L3747) still applies to the decorated graphs. In particular the polynomial insertions cannot restore a zero top Jacobian.

## A tree with fixed potentials at the ends

Take a spanning tree containing the auxiliary edge. In each connected component of the internal vertices include a spanning tree on them and one spoke to an endpoint. The remaining edges in that component are chords. Prescribe the potential difference $w$ instead of the injected momentum at $A$. This works in both dotted directions, with the same real resistances. Kirchhoff's law is imposed at every internal vertex.

Here is the Jacobian for this change. If $L$ is the total momentum injected at $A$, exterior multiply the current form by $d^2L$, with the internal sources held fixed. The difference $L-w$ is the sum of the physical currents leaving $A$. All physical currents are affine linear functions of the chord currents and the internal sources by conservation on the chosen tree. Thus in the wedge one may replace $d^2L$ by $d^2w$. At fixed $w$ the chord Jacobian is a product over the components. A component with $n$ internal vertices and $b$ physical edges has $b$ independent resistance parameters and $b-n$ chords. Nonzero top degree demands $b=2(b-n)$, hence $b=2n$. A component touching only one endpoint has a redundant common resistance scale. With $2n$ edges, connectedness on the internal vertices and cubic valence leave at most one survivor. With none, all currents are parallel to $w$ and the two-component Jacobian vanishes. Thus a contributing component is a tree on $n$ vertices with $n+1$ spokes and exactly one survivor. A direct physical edge parallel to the mark gives zero.

For one such tree use its effective conductance $c>0$ between the endpoints as scale, and denote the conductance-one shape by $\sigma$. Let $\lambda$ be the momentum on the survivor. For each oriented physical edge its current is
$$
 y_e=u_e\lambda+c v_e w,\qquad
 L_{\rm tree}=c w-a\lambda .
 \tag{2}
$$
Here $u_e$ is the current for a unit source at the survivor with both endpoints grounded, $v_e$ is the unit through-current on the normalized shape, $a$ the fraction of the source absorbed at $A$ and $L_{\rm tree}$ the physical current leaving $A$. All coefficients depend only on $\sigma$. They have absolute value at most one. For each real scalar test, currents follow decreasing potential, and cutting at a potential value through an edge bounds its magnitude by the total positive input. The two endpoints for the grounded test are sinks. In particular $0\le a\le1$.

Writing $\det(w,\lambda)$ for the alternating dotted determinant in the specified coordinate order, the oriented chord measure at fixed $w$ is
$$
 j(\sigma)\,\det(w,\lambda)^n c^{n-1}dc\,d\sigma .
 \tag{3}
$$
Indeed each chord supplies a pair of differentials proportional to $d(cv_e)\wedge du_e$ times this determinant. There are $n$ such pairs, and taking $dc$ once leaves $n-1$ powers of $c$. The orientation and the minus signs on the chord forms are included in $j(\sigma)d\sigma$. One can take positive edge resistance ratios to a fixed reference edge as coordinates on the shapes. This gives rational functions and no discrete choice of normalization.

For multiple trees, index them by $i$ and let $C$ be the sum of the $c_i$. Conservation at $A$ gives
$$
 (1+C)w=L+\sum_{\substack{i\\\mathrm{trees}}} a_i\lambda_i .
 \tag{4}
$$
Consequently returning from $d^2w$ to $d^2L$ multiplies the product of (3) by $(1+C)^{-2}$ at the given $w$. This step is important. Holding $w$ fixed in the individual trees without this factor would give incorrect moments.

Each shape density is absolutely integrable. For a single tree set $L,\lambda$ to two independent real basis vectors. The map from the $2n$ physical resistances to the $2n$ chord components for **fixed** $L,\lambda$ is rational with bounded image. Boundedness follows from the same cut argument with the return current at $B$. The integral of the absolute Jacobian is finite. Indeed off its zero locus each preimage is an isolated regular solution of polynomial equations after clearing the denominators, and their number is bounded by the product of the degrees. Apply change of variables with multiplicity, or cover the regular set by countably many injective charts and partition into disjoint pieces. The singular set contributes zero to the Jacobian integral. If the Jacobian vanishes identically the conclusion is immediate. By (3) and (4) the absolute integral factors as
$$
 \int |j(\sigma)|\,d\sigma\,
 \int_0^\infty\frac{c^{n-1}\,dc}{(1+c)^{n+2}}
 =\frac{1}{n(n+1)}\int |j(\sigma)|\,d\sigma .
$$
The same bound applies to each shape independently. In this argument the real component tests compute a rational Jacobian before polarization. They impose no reality condition on fields.

## Recovering the separation

Use the ordinary complex Gaussian on the Taylor coordinate $x$ only as a moment integral. Write $\bar x$ for its Hermitian dual in this integral. For a polynomial $f$ of two momentum components and a covector $U$,
$$
 \int_{\mathbb C^2}e^{-(1+C)|x|^2+U x}f(\bar x)\,\frac{d^4x}{\pi^2}
 =\frac{1}{(1+C)^2} f\!\left(\frac{U}{1+C}\right).
 \tag{5}
$$
This follows by differentiating the Gaussian with a source for $\bar x$. Take $U$ to be the right side of (4). Use (5) on (3) and on every polynomial of the currents including the mark. It replaces $w$ by $\bar x$. The integrand now separates into the free Taylor translation of the spectators at $A$, the common factor $\exp(p x-\bar x z)$ and one factor per tree. In addition to the unchanged vertices and graph weights, that factor is
$$
 \int j(\sigma)\,d\sigma\ e^{a\lambda x}\det(\bar x,\lambda)^n
 \int_0^\infty e^{-c|x|^2}c^{n-1}
 T\big((u_e\lambda+c v_e\bar x)_e\big)\,dc ,
 \tag{6}
$$
where $T$ is the polynomial of the differentiated input contractions. This defines $P(x)$ including the translated spectators. The coefficient of each disjoint assignment is the graded product of its trees. The vertex assignments cancel the multinomial factor from the interaction factorial. The auxiliary contraction is taken once. The remaining tree operations are even, so moving entire tree operations past one another contributes no extra sign. The odd edge differences identify the three odd arguments on each connected tree and consume $n$ of each flavour, as in [the marked multiplication argument](../../centralizer_20261222/CHAIN.md#marked-multiplication). The determinant forces at least $n$ dots on the survivor.

For clarity, first put compact cutoffs on conductances and do (5) before removing them. Let $l,b$ be the total input and output dots of a tree and $k$ the number of factors $c v_e\bar x$ from its $l$ derivatives. The Taylor degree in $a\lambda x$ is $b-n-l+k$. At $x\ne0$ the conductance integral of the selected monomial is $(n+k-1)!/|x|^{2n+2k}$. Thus its real radial degree and circle weight under $x\mapsto e^{\mathrm i\varphi}x$ are both
$$
 h=b-l-2n .
$$
This is also the change of $e=2J_L$ by the charge equations. Free translations have the same rule at $n=0$. The weights add on forests. For a moment of degrees $u,v$ in $p,z$ the angular integral is zero unless $h+u-v=0$, now using total $h$. This holds already with the cutoffs. For the matching weights a bound after taking absolute values follows from (6) with all conductance integrals extended, bounded coefficients in (2) and the integrable shape densities. The radial weight at zero is then $|x|^{2v}$ before the volume form. Thus the cutoffs may be removed in every contributing moment. Absolute convergence in the original current variables also follows from (3)–(4), bounded currents and the factors $(1+C)^{-2-\sum_{i\,\mathrm{trees}} n_i}$. This justifies the moment calculation without assuming integrability of an untested singular coefficient at $x=0$.

The normalized Gaussian radial moment for matching weights is $(v+1)!$. The coefficient in the decorated bracket is consequently the corresponding unit-sphere moment of $P(x)$ with the factor $(v+1)!$ and the Taylor factorials and signs of $\exp(p x-\bar x z)$. For $p=z=0$ this proves the second assertion of (1). For each fixed pair of input and output degrees the restricted angular coefficient is polynomial in $x,\bar x$. These polynomials separate angular functions of the same kind by testing with the complex conjugate. The charge acts within each such moment, since on either side it lowers the left weight by one. Hence the first assertion of (1) follows from the two-input identity on singlets. No open-colour charge equation is needed.

## A simple normalization check

For a triangle let $a$ vary from zero to one. The two spokes in series have total resistance $1/c$ and the fraction $a$ is linear in either normalized resistance. The chord current is a linear combination of $c w$ and $a\lambda$ up to edge orientation. Thus the absolute shape density is $da$. With no displaced input derivatives the common coefficient in (6) is
$$
 \frac{\det(\bar x,\lambda)}{|x|^2}
 \int_0^1 e^{a\lambda x}\,da .
$$
An extra spectator momentum $L$ at $A$ supplies $e^{Lx}$. Averaging gives $\det(L,\lambda)/2$ up to the same edge orientation. This agrees with the triangle area in the native integral. Two such trees must be averaged together. With one additional holomorphic degree for each and the same $L$, the coefficient of $\det(L,\lambda_1)\det(L,\lambda_2)$ in the term quadratic in $L$ is $1/6$. Separately averaging would give $1/4$. The coefficients here strip the common vertex weights, colour tensors and assignments, keeping the same orientation throughout.
