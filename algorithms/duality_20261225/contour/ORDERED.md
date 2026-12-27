# Exact descent on ordered trace products

[Question](ORDERED_TEST.md) · [Physical derivation](README.md) · [Rank-four application](origin/README.md) · [Exterior factors in larger products](../connection/RIGIDITY.md)

Use the formal relative $\mathcal N=4$ theory with the [two-insertion identity](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L2924-L2968), [twisted Jacobi identity](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L3050-L3118) and marked product of the same prescription. Use the single traces for $SO,Sp$ or $SU$ and their translated hook representatives. A marked expression specifies a product of these classes with the order and operations given before evaluation.

**On a marked expression the constant dressed bracket of a scalar trace or its one or two odd flavour translations is exactly the free single-contraction operation in marked coordinates.** On the right, evaluate the resulting expressions by the quantum product. This statement holds in regular cohomology, before division. It requires no bound on the number of letters, dots or colours. The exactness concerns the operation on the marked algebra. There is no claim of a strict free derivation on its cochains.

## Why cycles disappear

Polarize two [single gravitons](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L4266-L4298) independently. In the odd superfield $C$, use $Z=(z,\theta)$ with two even and three odd coordinates. In each trace write all differentiated fields in a common direction, $v$ for the first trace and $w$ for the second. Its three flavour coefficients are commuting, and its two dotted coefficients anticommuting. The slots on the first trace may be generated at $Z+\xi_i v$ with independent odd parameters $\xi_i$. Take the multilinear coefficient. Use independent variables for the other trace. This includes mixed dotted derivatives by polarization. Leave all common translations to the end.

Choose a nonzero linear combination of the three odd coordinates killing both flavour directions. Complete it to an odd coordinate frame. This may first be done at generic commuting coefficients and then extended by polynomiality. In this coordinate the value on all slots at each vertex is the same odd variable at that vertex. The other two directions can differ from slot to slot. Every physical edge carries all three odd differences, hence in particular this one difference. On a cycle the oriented differences sum to zero and their exterior product vanishes. This holds before the internal integrations, taking the multilinear coefficients and translations. No momentum, colour or displacement terms can change it.

With $n$ cubic vertices there are $n+2$ vertices altogether. The bracket has $2n+1$ physical edges. For every $n\ge1$ it has a cycle. Thus the bracket of two single gravitons has no positive term **on representatives**. The ordinary marked product has an auxiliary edge which carries no such factor. Its $2n$ physical edges force a cycle only at $n\ge2$. In particular for two single gravitons $G_1,G_2$,
$$
 G_1\star G_2=G_1G_2+\hbar (G_1\star G_2)_1 ,
 \qquad
 \{G_1,G_2\}_{\mathcal I}=\{G_1,G_2\}_{0}.
$$
The subscript on the first expression selects the coefficient of the formal loop variable $\hbar$. This count by itself does not identify the cohomology class of the contracted word.

## Converting the word to marked classes

Use the ghost-free [quadratic generators](../../so7_sp3_window_20261221/MOMENTS.md) and [flavour translation](../../so_sp_product_map_20261221/SHEAR.md). Denote their odd actions by $S$ and the dressed bracket rooted on its second operand by $D_A$ when the moving insertion is $A$. If $S=D_J$, twisted Jacobi gives on classes
$$
 S D_A -(-1)^{|A|+1}D_A S=D_{S A}.
$$
Here $|A|$ is the parity of the moving cochain, and $J$ is even. We use the rooted bracket convention in this equation. The separate sign in the [physical contour with external form](README.md#reduction-to-one-contraction) is fixed there. The [marked-edge proof](../../so_sp_product_map_20261221/SHEAR.md#the-marked-edge) with the parity of $A$ retained gives the derivation law of parity $|A|+1$ on products. All the insertions and homotopies stay relative by the same minimum-valence and differentiated-survivor argument. On single traces the actions of the quadratic generators are their tree actions. In particular the left operations translate flavours, the right operations replace a flavour by a dot, and their anticommutators give holomorphic translations with the supplied orientation.

It suffices to take independent scalar directions $X,Y$ in the two traces, placed in flavours one and two. Dependent directions follow by polynomiality. Take the moving insertion from the pure $X$ powers by left translations. On the root order the right operations first on the pure $Y$ power, then the left operations and total derivatives. This spans its translated hooks by polarization. Apply Jacobi to transfer each outer left operation on the root. It either acts on the answer or becomes an additional translation on the moving trace. The latter can carry only the two distinct left translations transverse to $X$. Total derivatives at the root give derivatives of the answer because the constant tree bracket integrates moving total derivatives to zero. This is exact for the two single insertions by the cycle argument.

Of the right operations acting directly on $Y$ only the flavour-two ones contribute. Transfer each by Jacobi. It annihilates the $X$ trace and, on commuting past its left translations, can give only a moving total derivative. This term has zero bracket with the remaining single trace. Thus the operations reduce to those against a pure $Y$ bottom. If both transverse left translations act on $X$, take the flavour-two one off by Jacobi, using that it kills the $Y$ bottom.

The bracket of two pure scalar powers is zero. With one left translation the only nonzero case gives the word made from the gradient of each trace, paired with the supplied inverse form. For example for the moving $\operatorname{Tr}X^d/d$ and root $\operatorname{Tr}Y^m/m$ the word, with the same overall orientation and colour factor as the [quadratic test](README.md#the-scalar-calculation-and-its-sign), is
$$
 \operatorname{Tr}(X^{d-1}Y^{m-1})
 \quad\text{or, for }SU(N),\quad
 \operatorname{Tr}(X^{d-1}Y^{m-1})-
 \frac{1}{N}\operatorname{Tr}X^{d-1}\operatorname{Tr}Y^{m-1}.
$$
The orthogonal and symplectic degrees are even. The two-scalar word can be symmetrized by adjacent exchanges. Each difference contains $[X,Y]$, the classical split of the double jet of these two flavours. Insert the double in that trace with its split sign. No positive term acts on this primitive, since it has no third flavour and every positive correction removes at least one of each flavour. For the same reason the product in the subtraction is exactly the marked product. Thus the symmetrization holds in regular cohomology, including at finite colour.

All reductions have the same Jacobi, translation and derivation signs as the tree calculation, and end in the very same polarized traces. Applying the outer operations reconstructs the claimed recipe. In particular the two [quartic variations](../../so9_sp4_marked_20261221/CURRENT.md#tree-action) preserve the kernel of marked evaluation **as constant expressions**, including on classes of zero Cartan value. A relation modulo state torsion can be multiplied by a power of $\hbar$ first. The derivation is linear over that ring, giving the same conclusion after killing state torsion or passing to Laurent series.
