# Recovering the ungauged matter

[Prediction](INVERSE_TEST.md) · [General gauging lemma](MAGNETIC.md#general-gauging-lemma) · [Four-dimensional inputs](FIXTURE.md) · [Tests](CHECKS.md)

Use the matter algebra in the general gauging lemma, before adding the hypermultiplet. Write $L_k(\mathfrak g,\lambda)$ for the irreducible positive-energy affine module at level $k$ of finite highest weight $\lambda$. For $\mathfrak{sl}_2$ label a highest weight by the integer twice the spin. Then the precise branching is
$$
 \boxed{\displaystyle
 \bigoplus_{\substack{m\ge0\\\text{highest weights}}}
 L_{-N}(\mathfrak{sl}_{2N},m\omega_N)
 \otimes L_{-3}(\mathfrak{sl}_2,m) .}
$$
Each top has weight $m(N-1)/2$. The two current algebras and the $m=1$ fields strongly generate. This determines the matter algebra up to isomorphism with a choice of the doublet pairing. The result for the simple affine $E_6$ vacuum at $-3$ uses no four-dimensional input.

## The two current levels

We give the representation-theoretic detail used in undoing the gauging. For $\mathfrak{sl}_2$ at $k=-3,-1$ the module induced by negative current modes freely from the irreducible finite multiplet of highest weight $l\ge0$ is simple. Here is a short proof by the Kac–Kazhdan determinant formula for affine Verma modules.

At arbitrary level first remove the finite simple-root singular vector of the full Verma module, at horizontal weight $-l-2$ and grade zero. The determinant on the induced quotient, up to a nonzero constant in each weight, is obtained as follows. Vary the horizontal highest weight to $l+x$. Divide the full determinant by its finite-root power of $x$, take $x=0$, then divide by the Verma determinant from $-l-2$ in the corresponding weight. To check this recipe at generic level, take a basis beginning with descendants of the finite lowering operator to power $l+1$ on the highest vector. At $x=0$ this subspace is in the radical. Its form divided by $x$ specializes to the contravariant form on the reflected Verma module times a nonzero constant, by contravariance and the simple zero of the finite norm. Cross terms before division vanish to at least first order. This proves the determinant identity there, hence rationally in the level. Ordered negative-mode bases and the finite norm use no level-dependent change of basis.

Write $\alpha$ for the positive finite root and $\delta$ for the imaginary root of grade one. The nonconstant factors to consider away from the critical level come from $\varepsilon\alpha+n\delta$ with $\varepsilon=\pm1,\ n\ge1$. A zero occurs for a positive integer
$$
 d=\varepsilon(l+1)+n(k+2).
$$
Its multiplicity in each weight is the Verma multiplicity from the shifted highest weight $l-2\varepsilon d$ at grade $nd$. The imaginary-root factors are nonzero since $k+2=\pm1$.

* At $k=-3$ only $\varepsilon=1,\ 1\le n\le l$ contributes. For the reflected Verma take $\varepsilon'=-1,\ n'=d,\ d'=n$.
* At $k=-1$ take $\varepsilon'=\varepsilon,\ n'=d,\ d'=n$.

These are bijections of all vanishing factors, giving identical shifted highest weights and grades, with simple dependence on the level. Every zero cancels. Thus the induced forms are nonsingular in all weights. This proves the asserted simplicity at both levels.

A module bounded below in a common grading with finite pieces, current modes of their usual degrees and perfect contragredient pairing decomposes under these currents into such induced modules. Start at its least weight and take all the finite multiplets there. Their full negative-mode spans pair perfectly by the induced forms. Split them off orthogonally and continue. This argument also applies to self-dual direct sums of charge sectors. If $P_l$ denotes the multiplicity space of the gauge-affine top of type $l$ in the matter, the flavour modes act on it since they commute with the gauge currents.

## The doublet and the ghosts

For the extra free doublet let $n$ be the integer number charge, and $\mathcal F_n$ the corresponding Fock space for the current at level $-2$. Its decomposition is
$$
 \bigoplus_{\substack{j\ge0,\ |n|\le j,\ n=j\bmod 2\\\text{spin and number sectors}}}
 L_{-1}(\mathfrak{sl}_2,j)\otimes\mathcal F_n .
$$
The top weight is $j(j+2)/4-n^2/4$. Here one can use the [two-determinant proof](BOUNDS.md) with determinants of size one. In detail the only finite weights are $j\omega_1$, so the traceless-square test is unnecessary. The [free stress identity](MAGNETIC.md#general-gauging-lemma) supplies the weight formula. The letter bound gives $j\ge |n|$ and the centre gives parity. The two fields are the free letters. Their opposite singular part is just the vacuum and their constant terms are the four currents. The same common-kernel polynomial is a nonzero constant, forbidden by even one vanishing evaluation when $j>0$. The two successive lowerings anticommute by the constant term. For the lower bound [the divided product](TOWER.md) uses two scalar high entries $A,D$ with no colour quotient. The chart $F=A D,\ B_+=A$ is invertible on $A D\ne0$. The last block is a scalar there, so its trace test applies directly. [The pairing](PAIRING.md) is nonzero. This proves the displayed decomposition including every derivative. The two choices $n=\pm j$ are just the pure products of $j$ letters.

For a pair of induced modules at levels $-3,-1$ and highest labels $l,j$ the relative reduction is one-dimensional in ghost number zero when $l=j$ and zero otherwise. We include the argument to exclude any index-only inference.

At finite grade filter by the number of positive-frequency ghost creations $c_{-s}$, $s>0$, using $c_s$ for the coefficient of $z^{-s}$ in the ghost field. More precisely use the decreasing filtration by at least a given number of these creations. On relative invariants no undifferentiated ghost mode is needed. The residue does not decrease this count. The part preserving it is Lie algebra homology for the negative currents $t^{-1}\mathfrak{sl}_2[t^{-1}]$. The antighost creations are its exterior chain slots. This follows from the terms removing one antighost by a negative current, replacing two antighosts by their bracket, and acting on a remaining ghost by a negative current. The last action is the dual of the bracket on the positive loop quotient. Include the exterior ghost creations in the coefficient module. It is free over the negative-current enveloping algebra, since one induced factor is free and the diagonal tensor of a free module with any module is free. Equivalently the change from modes on the first factor to diagonal modes is triangular in its number of negative modes. Constant invariants commute with homology by finite-dimensional reductivity in each grade.

Thus only antighost degree zero remains on the first page, excluding negative ghost cohomology. The contragredient pairing of the two induced factors with their own duals and of the small ghosts excludes positive ghost cohomology as well. This is the mechanism of [Arakawa, Proposition 3.4](https://arxiv.org/abs/1811.01577v2). The grade-by-grade alternating character can now be used. The two free families of current oscillators cancel the two exterior ghost families exactly. Only the invariant in the two finite tops can contribute, with multiplicity $\delta_{lj}$. When present it is already a cycle at grade zero, with nonzero pairing. No residual grade shift remains since their two Sugawara weights cancel.

## Inverting the finite spin character

Rescale the hyper current by $N$ as in the gauging lemma. At trace charge $Nn$ remove the trace oscillators by taking the positive-mode kernel. Record the remaining weight using the $\mathfrak{sl}_{2N}$ Sugawara grading. The preceding cancellation gives an identification of flavour-current modules
$$
 \bigoplus_{\substack{l\ge |n|,\ l=n\bmod 2\\\text{matter gauge spins}}} P_l
 \ \cong\
 \bigoplus_{\substack{m\ge |n|,\ m=n\bmod 2\\\text{electric rectangles}}}
 L_{-N}(\mathfrak{sl}_{2N},m\omega_N).
$$
Here the right side is [the electric decomposition](PAIRING.md#direct-sum) proved independently and identified with the left by [the gauging lemma](MAGNETIC.md). For each $n\ge0$ compare this equality at $n$ and $n+2$. The left sum loses precisely $P_n$. The right loses precisely the simple module with $m=n$. These are semisimple multiplicity-free sums by the right side, so the subtraction is valid for modules. Thus $P_n$ is that simple module. The combined primary weight is
$$
 nN/2+n^2/4-n(n+2)/4=n(N-1)/2.
$$
Only even fields occur, since the diagonal coupling to the hyper top and the ghost vacuum preserves parity and the electric algebra is even.

## Generators and uniqueness

Take the subalgebra of the matter generated by its currents and the paired doublet. In cohomology it supplies the trace and flavour currents and both baryons after gauging with the free hyper. Therefore its gauged image spans the full algebra. To see why this implies generation before gauging, take any top in $P_l$ paired with its matching pure hyper multiplet. Its invariant gives a class represented by a word from the subalgebra. Extract the component with this gauge label, both current factors on their gauge-affine tops, ghost vacuum and matching hyper top. In the corresponding current pair the grade-zero singlet cannot receive a boundary. Projection to the matter gauge-affine top preserves the subalgebra. Indeed in each total weight subtract negative-mode descendants from lower weights by the inverse induced forms, using positive modes to read their coefficients, starting at the lowest top weight. All such operations are current modes in the subalgebra. Induction then leaves exactly the top projection. Pairing with the independent hyper components now supplies the given matter top. This proves generation.

Products of two first doublets have singular coefficients of weight below $N-1$ and even flavour centre charge. Only the $m=0$ module has these properties, so they are current polynomials. This proves strong generation by the mode iterate identity. Their coefficients are fixed by moving currents to the finite tops and using the chosen two-point coefficient. The current module at $m=0$ has perfect pairing. All generator vacuum correlators therefore follow by singular products, as in [the uniqueness proof](UNIQUENESS.md#a-common-multiplication-law). Their mode-word matrices have precisely the relations as radical by the perfect total pairing. This proves uniqueness.
