# From the charge to the entire perturbative product

[Charge](README.md) · [Separated trees](TREES.md) · [Moments](MOMENTS.md) · [Descendants](DESCENDANTS.md) · [Division algorithm](RANKS.md)

There are two results with different inputs. In the first, the regular image of the protected products is fixed by the charge and stable generation. In the second, the **multiplication on all classes**, including classes outside that image, is fixed by a separated Ward calculation and the maximal terms. Both are perturbative results for undeformed four-dimensional $\mathcal N=4$ Yang–Mills. Neither uses S-duality.

## A comparison using only the image

Use the [same colour prescription](../../quantum_fortuity_20261224/PHYSICAL.md#an-order-two-zero-of-the-physical-product) to all orders, including the cap matrices in [the charge calculation](CONTACTS.md). Work with the universal defining traces for $SU(N),SO(2r+1),Sp(r)$ in the range of that calculation. Let $C$ be the universal trace complex at the specified value of a closed colour loop, $I$ its finite identity ideal and $C/I$ the evaluated words. Use a complete physical charge with all adjacent cochains. Work with regular power series and put $\hbar=-\mathrm i g_{\rm YM}/(8\pi)$, using the compact form on each side.

The hypothesis here is that the coefficients before finite evaluation are natural colour contractions rational in the defining dimension, regular at the chosen dimension and defined also at every sufficiently large dimension of the family. This includes the separated closed recipes before projecting to harmonic states. At order zero they represent the corresponding classical products. Require the same hypotheses for all words in the charge and cap identity. Closed loops and the traceless projector are evaluated before any rational continuation. A projection using an inverse finite trace Gram matrix on a rank-dependent basis need not have this property.

In each finite tensor degree the universal trace basis with the universal symmetries is independent at sufficiently large dimension. Thus the charge, cap and closure equations are identities of rational functions there and specialize in $C$. Their naturality makes $I$ a subcomplex. Dotted grading preserves $I$. Therefore [recursion (3)](README.md#why-the-equation-has-no-obstruction) gives the same frame $F$ on the universal complex and after evaluation. It preserves $I$ in both directions.

Use the [stable cohomology and closed-lift hypotheses](../../relative_division_20261223/README.md#hypotheses). In the ordered frame take either the ordered recipes or the transformed physical recipes. They are cycles lifting a spanning set of classical universal cohomology. Select a classical basis in each degree. For any universal cycle subtract the corresponding linear combination and a full boundary to kill its constant term. Divide the remainder by $\hbar$ and iterate. This gives spanning over the complete ring. Also, if a boundary is divisible by $\hbar$, its primitive starts with a cycle. Remove a lifted cycle and a boundary from that primitive, then divide it by $\hbar$. This proves saturation of universal boundaries. Reduction now gives independence of the basis lifts. Thus the two universal lists span exactly the same free cohomology. Evaluating the lists gives
$$
 F^{-1}M_{\rm phys}
   =\operatorname{im}\big(H(C)\longrightarrow H(C/I)\big)
   = M_{\rm ord} .                                                    \tag{1}
$$
Here $M$ means the **regular** span of the completed products with the designated trace generators and their descendants, including redundant traces. This equality uses the divided charge and holds even before removing state torsion. The two images in the torsion-free part agree as well. Saturation of finite boundaries need not follow from saturation of universal ones. The [incoming correction](RANKS.md#the-identity-ideal) accounts for the distinction.

For example the [block construction](../../quantum_fortuity_20261224/BLOCKS.md) gives a summand $\mathbb C[[g_{\rm YM}]]/(g_{\rm YM}^m)$ of the physical perturbative quotient by regular products after removal of state torsion, for every $m\ge1$ in $SU(N)$ with $N\ge3m$ and the two signed families with $r\ge3m$, at the stated charges and with its hypotheses. A singular value of the product map starts at order $m$ and a Gram eigenvalue at order $2m$ in nonsingular positive metrics. This follows by regular elementary-divisor reduction and the upper and lower bounds on the two frame norms. There is **no energy gap implied by this zero**. Equality (1) alone does not identify the relation on a particular list of inputs.

## Differentiating a sphere product

Use instead the [separated expansion hypotheses](TREES.md#inputs), the [common cap prescription](CONTACTS.md#ward-equation-and-hypotheses) and the chiral top of the stress tensor multiplet. Require the same finite-part action principle for the separated sphere insertions and the primitive of the chiral mark. The normalized radius and angular measure are held fixed. Denote by $P$ the physical product on cochains projected to the output at summed engineering energy. Use $Q=Q^4_-$ before division and let $Q_\otimes$ denote its action on two inputs with the Leibniz sign. The identity at [separated points and after sphere averaging](https://arxiv.org/abs/2612.11948) gives $QP=PQ_\otimes$. With the ket cap $A$ of the charge calculation and $A_\otimes=A\otimes1+1\otimes A$, the derivative at fixed $\bar\tau$ satisfies
$$
 \partial_\tau P=P A_\otimes-A P+QH+H Q_\otimes .                    \tag{2}
$$
The odd map $H$ raises the left grade $e=2J_L$ by one compared with the product and preserves the charges commuting with $Q$.

Here is the subtraction that gives (2). In the open region left after excising caps the chiral mark including its action coefficient has the form $\{Q,V\}$ with $V$ odd, by taking one of the two unbarred charges off the chiral top. Use this representative, retaining the contact terms of any change by equations of motion or divergences in the caps. Place $V$ first inside the outer bra surface. Moving the charge gives the charge on the output minus the variation of the inputs after passing $V$. The latter sign is positive because $V$ is odd. Write $K_P$ for the regulated bulk insertion of $V$ with the two inputs, raised with the output two-point form $G$. Write $K_1$ for the corresponding two-point operation. With the vacuum divided out the bulk derivatives of $GP$ and $G$ are respectively
$$
 G(QK_P+K_PQ_\otimes),\qquad G(QK_1+K_1Q).
$$
The Ward identity is used before taking the finite part, on the separated integrand for every angular test. The charge does not differentiate the spacetime regulator. Endpoint terms on the ket side give $GP A_\otimes$ and $GA$, respectively. The bra variation cancels in $G^{-1}(\partial_\tau(GP)-(\partial_\tau G)P)$. Using $QP=PQ_\otimes$ leaves (2) with
$$
 H=K_P-K_1P.
$$
In particular the subtraction of the bulk derivative of the two-point form cannot be dropped. No choice of a harmonic projection appears. The same proof works for projections onto [isolated radial clusters](../interior/CHIRAL.md#products) with the additional complement terms described there.

## Removing every nonmaximal coefficient

Let $g=g_{\rm YM}$, $y=\operatorname{Im}\tau$. Assume $(4y/\mathrm i)H$ regular in $g$. This is the usual homogeneous perturbative prescription with the stress tensor primitive in canonical fields. Its action coefficient has the same factor $g^2$ as the chiral mark, and the subtractions and inverse full form introduce no negative powers. A finite Laurent pole instead suffices for a conclusion after inverting $g$. Scale (2) by $4y/\mathrm i$. The scalar current term in $B=\widehat A+e\widehat c$ cancels since $P$ preserves the sum of the left grades. In the [regular frame](README.md) put
$$
 P'=F^{-1}P(F\otimes F),\qquad Q'=F^{-1}QF,\qquad
 H'=\frac{4y}{\mathrm i}F^{-1}H(F\otimes F).
$$
Then
$$
 g\partial_g P'=P'(B_0)_\otimes-B_0P'+Q'H'+H'Q'_\otimes .
 \tag{3}
$$
The constant connection $B_0=e-(n_++n_-)/2$ measures the dotted counts $n_+,n_-$. In a product component increasing both by $s$ the first two terms on the right are $s$ times that component. Use $[g^m,s]$ to extract both power and shift. Each order $i$ of the divided ordered charge increases the counts by $i$ and has power $i+1$ in $Q'$. Thus the difference of power and shift in either last term is precisely $m+1-s$ on the participating $[g^m,s]H'$. Define an odd map $K$ by
$$
 [g^m,s]K=
 \begin{cases}
 [g^m,s]H'/(m+1-s),&m+1\ne s,\\
 0,&m+1=s .
 \end{cases}
$$
Equation (3) gives the exact cochain homotopy
$$
 P'-\sum_{\substack{m\ge0\\\mathrm{powers}}}g^m[g^m,m]P'
       = Q'K+KQ'_\otimes .                                          \tag{4}
$$
The sum is finite at fixed weights. By (1) of [the tree calculation](TREES.md#the-length-bound), loss of letters equals $s$ for the sphere product. Positive frame corrections have $s\le m-2$ at power $m$. They cannot contribute to the sum in (4), since the product has $s\le m$. By [the uniqueness argument](TREES.md#reducing-the-comparison-to-one-tree) and the [angular identity](MOMENTS.md) the sum is precisely $\star$. Consequently
$$
 \boxed{\displaystyle
 F^{-1}P(F\otimes F)-\star=Q'K+KQ'_\otimes .}                       \tag{5}
$$
This also gives a regular homotopy for the divided differential by multiplying $K$ by $g/(4\pi)$. Under the stated inputs the charge and **the entire product on cohomology** agree in one perturbative frame, even on state torsion for the divided differential. Equation (5) does not equate the original cochain products or their two-point functions. The proof of (5) is at fixed colour and does not need the universal rationality hypothesis used for (1).

## Consequences at ranks three and four

Choose the protected scalar coordinates and their [descendants](DESCENDANTS.md) in the comparison frame. Use the respective compact metric conversions when inserting the common ordered parameter. The algebra statements of the [rank-three calculation](../../so7_sp3_mixed_20261223/TENSOR.md) through level 30 and of the [rank-four calculation](../mixed/RIGID.md) through level 34 then apply to the **perturbative physical** cohomology algebras over the Laurent field at the two weak ends. At rank four the relation count is $16\,121\,453$ and the remaining mixed product line is $(940,-609)$ in the [specified chart](../mixed/line/README.md). For the level-30 primitive multiplied by the six quadratic scalar components, 45 of the 60 products remain independent modulo the marked span. The other 15 enter that span on the same line in multiplicity space. Dependence on the individual nonzero loop scales is removed by the dotted grading, or directly by the [constant kernel](../level34/MARKED.md#exhaustion-and-constancy) and equality of the two lines.

This gives a comparison of the rings at the two **formal cusps**. The regular marked divisors there can differ. The ranks, homotopies and comparison of two Laurent algebras do not construct a unitary identification between theories evaluated at inverse couplings. A correction beyond every perturbative power requires a separate argument.
