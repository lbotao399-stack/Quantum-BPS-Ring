# Partial Coulomb vacua and the marked algebra

[Question](../VACUUM_TEST.md) · [Full diagonal](CARTAN.md) · [Formal restriction](../../centralizer_20261222/RANK.md) · [Short contours](README.md)

Here is a sufficient **physical** criterion for restricting relations to a smaller unbroken gauge group. The operation needed in the signed test is deletion of a quadratic, with the lower group still interacting. Diagonal evaluation alone loses this information. The proof below requires effective matching on a partial Coulomb branch. The [formal chain map](../../centralizer_20261222/CHAIN.md) and the [protected scalar inputs](README.md) do not by themselves establish that hypothesis.

Take undeformed four-dimensional $\mathcal N=4$ super Yang–Mills with $Q=Q^4_-$. For $SO(2r+1)$ or $Sp(r)=USp(2r)$ split off one plane with eigenvalue triples $v,-v$, keeping the other planes at zero. Use the ordered cover $v\in\mathbb C^3\setminus\{0\}$. Every such background has the same massless algebra, the signed group of rank $r-1$ and one free abelian multiplet, with inherited couplings and form. The result concerns local operators. Write $E$ for radial energy, $J_L$ for left spin component and use filtration degree $E+J_L$. Products add degrees and $Q$ has degree zero. An increasing correction sends a homogeneous component to strictly higher degrees.

## What is required of low energy matching

Use the following assumptions at the coupling being compared. They concern an expansion by **infrared dimension** about a nonzero background. They make no expansion in the gauge coupling.

1. There is a smooth family of local matching complexes on the ordered cover, complete and separated in this filtration with locally finite bounded-below degrees. In fixed massless coordinates the leading complex is the local complex of the infrared conformal theory. Its cohomology has a contraction, for instance the radial inverse on the complement of the states on the bound. The remaining charge terms increase filtration degree. Separated short products, Poincaré operations and translations on matched insertions have their infrared operations as leading terms with corrections strictly higher than their respective degrees. Matching takes ultraviolet boundaries to boundaries and respects these operations on the filtered cohomology. No identification of that cohomology with the cohomology of the infrared fixed point is assumed.
2. Use a first variation Ward identity in the **anti**-scalar directions. Write $D$ for the matching differential. There are smooth connections $\nabla_{\bar i}=\partial_{\bar v^i}+A_{\bar i}$ commuting with $D$, where $A_{\bar i}$ strictly increases filtration degree. The match of a fixed ultraviolet closed insertion is horizontal modulo $D$-boundaries. It suffices to have this on the marked insertions, including their products and descendants. Work with scale- and flavour-covariant symbols, with no logarithm in a first nonzero cohomology symbol. A coefficient taking energy $E$ to $E'$ has homogeneity $E-E'$ under positive real dilations of $v$. For formal expressions with background coefficients include their homogeneity in $E$.
3. Use the protected scalar vacuum identification and two-scalar chiral ring of [the contour argument](README.md). For a first nonzero scalar symbol that is half-BPS, its Cartan value gives the coefficient at that dimension in a further small vacuum displacement. This last assumption is just the leading matching test on scalar vacuum amplitudes, and includes the fluctuation of the separated plane. A scalar with zero constant value has strictly positive filtration degree. The identity is the unique state of degree zero.

All three conditions matter. In particular, an arbitrary smooth family of higher-dimension corrections, or a restriction on cochains obtained by erasing massive letters, does not suffice. The last section spells out a soft-field version of the second condition.

## The first nonzero coefficient

Project the filtered complex to the infrared cohomology using the leading contraction. Concretely, for leading projection $p$, inclusion $i$, homotopy $h$ and increasing perturbation $R=D-D_0$, put
$$
 I=(1+hR)^{-1}i,\qquad P=p(1+Rh)^{-1},\qquad q=pRI .
$$
Here $D_0 h+hD_0=1-ip$ and use the contraction with $h^2=hi=ph=0$. Each inverse is a geometric series finite at each degree. Multiplication gives $DI=Iq,\ PD=qP,\ PI=1$. The perturbed contracting homotopy $h(1+Rh)^{-1}$ contracts the complementary complex. The induced connection $P\nabla_{\bar i}I$ has the form $\partial_{\bar v^i}+a_{\bar i}$ with strictly increasing correction. It commutes with $q$.

Suppose $q$ has a first nonzero increasing term between infrared states. Induct on the filtration increase, or work in each bounded truncation. Its coefficients are holomorphic on the punctured three-space since the commutator with $a_{\bar i}$ involves only smaller increases. With increase $b>0$ the output energy exceeds the input by $1/2+b$ because the charge lowers $J_L$ by $1/2$. The coefficient of a supercharge of energy $1/2$ therefore has homogeneity $-b$. Hartogs extension across zero and the Taylor expansion there force the coefficient to vanish. Hence $q=0$.

For a horizontal cohomology class the same argument gives a particularly useful statement. **Its first nonzero coefficient is a holomorphic polynomial in the background.** Indeed $\partial_{\bar v^i}$ of that coefficient is zero, and its prescribed homogeneity selects a single Taylor degree after Hartogs extension. In particular a horizontal expression of degree $a$ which starts strictly above $a$ must vanish. Here and below degrees include background coefficients on the input and exclude them on the output. Spin is unchanged by the vacuum. These statements need neither a choice of flat connection nor a simultaneous holomorphic frame on the whole cohomology.

## Separating the scalar traces

For a scalar polarization $u$ let $X(u)$ denote the corresponding scalar field and $u(v)$ its value on the separated eigenline. Work first where $u(v)\ne0$. Use the monic scalar characteristic polynomial, dropping the fixed zero eigenvalue in the odd orthogonal case. In the completion at the vacuum it has a unique root $s_v(u)$ with constant value $u(v)$. The derivative at this root at the vacuum is $2u(v)^{2r-1}$. Thus the successive coefficients are polynomials in the centered scalar traces with holomorphic coefficients on this patch. This is an operation on the **protected scalar ring** followed by matching. The centered traces have positive degree, so only finitely many terms enter any prescribed coefficient.

The root is linear in $u$. Indeed two polarizations and their sums belong to a protected two-scalar ring. On its scalar vacuum cover the distinguished root is the evaluation on the same separated eigenline. The additive identity follows there and holds in the completed ring by the protected identification. More explicitly, passing to ordered eigenvalues is a finite invariant-ring extension. Completion preserves injectivity by the averaging projection, and the completed ordered cover separates the branches above the chosen vacuum. The sign and line are fixed on each branch by the prescribed constant value. Where $u(v)=0$ take the difference of the roots for $u+w$ and $w$ with $w(v)\ne0$. The definitions agree by linearity on the dense common patch, and hence everywhere by continuity. This gives a global family on the punctured three-space, without choosing a direction by complex conjugation.

The following horizontal expressions now make sense:
$$
 s_v(u)-u(v),\qquad
 \operatorname{Tr} X(u)^{2k}-2s_v(u)^{2k},\qquad k\ge1 .
$$
Their degrees are one and $2k$, respectively. The first symbols are exactly the scalar fluctuation of the free factor and the defining power of the interacting block at these degrees, with zero symbol allowed for a vanishing block trace.

Here is the symbol test. A first coefficient, of infrared energy $l$ for an input of energy $d$, is a holomorphic polynomial of degree $d-l$ in $v$, polynomial also in $u$. Flavour covariance therefore complexifies. On $u(v)\ne0$ reduce the vector and covector by the complexified flavour group to the first coordinate and its dual, with their pairing retained. The background monomial has first scalar charge $d-l$, so the output has first charge $l$. It is half-BPS by saturation. Its full value is determined by small further vacuum displacements. On such displacements the first expression is exactly the fluctuation on the selected eigenline. In the second expression both separated eigenvalues cancel to every order, leaving the ordinary block power. There is no lower symbol, and the symbol at the stated degree is the one asserted. Polynomial continuation gives all polarizations. This uses only the leading vacuum test at a first nonzero coefficient.

## Restricting every marked relation

In an infrared marked recipe replace a block trace by the second expression and the free scalar by the first. Use the same operations on these expressions. The free scalar and its descendants generate the free marked factor. Poincaré operations differentiate the fluctuation and kill numerical background constants. A homogeneous infrared recipe of degree $a$ has no output below $a$ and its symbol there is its infrared class. If that class vanishes, the first-coefficient result forces **the entire matched expression** to vanish. This remains true for sums of recipes and for each homogeneous component of an identity. Use the whole cohomology of the free abelian multiplet, or just the generated part. There is no assumption of independence of products in the interacting block.

Now take a marked relation in the original theory. Re-expand each trace by the exact identity
$$
 \operatorname{Tr}X(u)^{2k}
 =\big(\operatorname{Tr}X(u)^{2k}-2s_v(u)^{2k}\big)
   +2\big(u(v)+(s_v(u)-u(v))\big)^{2k}.
$$
This gives a finite polynomial in $v$ times expressions of the preceding paragraph. The least infrared degree in the relation has zero symbol at every background. Independence of polynomial monomials means each coefficient at that degree is an infrared relation. Its entire matched expression vanishes by the preceding paragraph, so one may remove it. Iterate through the finite list. Every coefficient is an infrared relation.

Consequently ordinary block expansion **on marked recipes** gives a well-defined algebra map of physical marked images. Setting all free fluctuations to zero gives restriction with a numerical plane. The constant term gives rank restriction and the term quadratic in the background deletes one scalar quadratic trace with factor two in defining-trace units. The statement includes arbitrary cancellations between word lengths and all dotted derivatives.

This argument also treats $SU(N)$. Choose the block eigenvalues shifted by the scalar $-s_v(u)/(N-1)$ relative to a traceless smaller matrix. Select the one separated simple root. At the vacuum the derivative of the characteristic polynomial there is $(Nu(v)/(N-1))^{N-1}$. Subtract the separated power, then take the binomial expansion shifting the remaining eigenvalues by $+s_v(u)/(N-1)$ to recover the smaller traceless powers. The same proof applies. Simple deletion without this centering would give an incorrect unitary map.

## How a soft Ward identity suffices

A more microscopic sufficient input to condition 2 is the following. In massless local coordinates let $\bar x^i$ be the undifferentiated anti-scalar fluctuation of the abelian factor, and use $D_0\bar x^i$ itself as the fermionic coordinate in its free doublet. Differentiating with respect to that coordinate gives an odd operator $s_i$ of filtration degree $-1$ with
$$
 [D_0,s_i]_{\rm gr}=\partial_{\bar x^i}.
$$
This uses the free local jet coordinates after equations of motion. Other transformations into derivatives of these fields do not contain their undifferentiated coordinates. A split of the doublet with this commutator suffices.

Assume a Ward-preserving matching in which changing the origin of the soft field has covariant derivative
$$
 B_{\bar i}=\partial_{\bar v^i}-\partial_{\bar x^i}+B_{\bar i}^{+},
$$
with strictly increasing remainder, commuting with $D$ and annihilating matched fixed insertions modulo boundaries. Require the terms of $D-D_0$ entering the commutator with $s_i$ to increase degree by more than one, or directly require that commutator to be strictly increasing. Then
$$
 \nabla_{\bar i}=B_{\bar i}+[D,s_i]_{\rm gr}
 =\partial_{\bar v^i}+B_{\bar i}^{+}+[D-D_0,s_i]_{\rm gr}
$$
is the required connection. Nilpotence gives commutation and the change is a boundary on every closed insertion. This identifies the issue for physical matching. A degree-zero threshold connection or an uncontrolled insertion contact cannot simply be dropped. The argument is conditional on these soft and matching inputs or directly on 1–3 above. In particular no conclusion about a nonperturbative charge follows solely from the absence of a perturbative threshold.
