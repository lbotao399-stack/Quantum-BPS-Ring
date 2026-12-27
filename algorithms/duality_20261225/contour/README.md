# Descent contours on short trace multiplets at finite coupling

[Physical products](MIXED.md) · [Marked kernels](RELATIONS.md) · [Primitives](PRIMITIVE.md) · [Two planes](CASCADE.md) · [Scalar annihilator](origin/README.md) · [Ordered contour](ORDERED.md) · [Fourier test](FOURIER.md) · [Reproduction](CHECKS.md)

[Question](../CONTOUR_TEST.md) · [Physical assumptions for the weak ranks](../level34/WEAK.md) · [Quartic plane coordinates](../../so9_sp4_marked_20261221/CURRENT.md)

In undeformed four-dimensional $\mathcal N=4$ super Yang–Mills use $Q=Q^4_-$. Mark the polarized defining scalar traces, their short descendants and all their products. A **recipe** specifies the traces, the supersymmetry operations and the cohomological products before evaluation. Fix the scalar traces by their values in Coulomb vacua. Include redundant trace degrees if desired.

**Claim.** On these recipes the descent contour of any marked class on any other, with any holomorphic polynomial weight, has the free single-contraction rule expressed in short recipes, with the common normalization fixed by the quadratic current. This is an equality of physical classes. It holds even for outputs on which restriction to diagonal letters is not injective.

Use the following physical inputs at the coupling in question, as in [Kibe, van Leuven and Mathieson](https://arxiv.org/abs/2612.11948), Sections 2.4, 3.3–3.4 and Appendix A.

* Use the unitary superconformal algebra, shortening of the marked multiplets, the regular cohomological operator product $\circ$ and its separated descent, exchange and derivation laws. For a closed moving insertion $A$, weight $p$ and class $F$ at the origin, $D_{A,p}F$ is (3.26)–(3.27). Use $\nu_\tau$ of (A.24) at complex coupling $\tau$. Thus the normalized operation below is $\nu_\tau D_{A,p}$.
* Use protected half-BPS two- and three-point functions including their separated supersymmetry descendants with the scalar identification above, and the half-BPS description at $E-q_1=0$. Here $E$ is radial energy and $q_m$ are the three scalar rotation charges.
* Use the protected two-scalar Higgs chiral ring including injectivity of evaluation on commuting scalar vevs in that sector. This is the input of (3.16), note 12, for the $\mathcal N=2$ embedding with these two adjoint hypermultiplet scalars. For the calculation it suffices that a two-scalar output killed by a power of the scalar discriminant vanishes. No such assumption about general $Q$-cohomology is made.

These are finite-coupling inputs. There is no expansion in the Yang–Mills coupling or an instanton parameter in the claim.

## Reduction to one contraction

Use the paper's $Q^m,Q_{m\dot\alpha}$ for the actions of the left and right Poincaré supercharges in (A.1), $m=1,2,3$. Their only nonzero mutual anticommutator is
$$
 \{Q^m,Q_{n\dot\alpha}\}=\delta^m_n\partial_{\dot\alpha},
$$
where $\partial_{\dot\alpha}$ differentiates in one of the two holomorphic directions. For any one of these odd operations $S$, keeping the contour form external, the graded commutator is
$$
 [S,D_{A,p}]_{\rm gr}=-D_{SA,p}.
$$
Indeed the first descendant uses $\mathrm i\bar Q_{4\dot\alpha}$, which anticommutes with $S$. Translating the insertion at the origin or integrating by parts on the sphere gives
$$
 D_{A,p}(\partial_{\dot\alpha}F)
 =\partial_{\dot\alpha}D_{A,p}F+D_{A,\partial_{\dot\alpha}p}F,\qquad
 D_{\partial_{\dot\alpha}A,p}=-D_{A,\partial_{\dot\alpha}p}.
$$
In the second formula the total holomorphic derivative integrates to zero by descent, equivalently by translating both insertions.

Take independent polarized scalar bottoms. By complexified flavour symmetry they can be taken along $X=\phi^1$ and $Y=\phi^2$. Each single graviton comes from a bottom by the operations above and linear combinations. Order the right charges to act first, retaining each translation from reordering. Only $Q_{1\dot\alpha}$ can act on the first bottom, and only $Q_{2\dot\alpha}$ on the second. Move an outer right charge on the first insertion across the contour. On the second insertion it passes through all other charges, leaving ordinary derivatives, and kills the bottom. The term acting on the whole answer involves one fewer right charge inside. Repeat with the roles reversed. Thus induction removes all interior right charges. Move the remaining left charges off the origin by the same commutator. Since $Q^1$ kills the first bottom only $1,Q^2,Q^3,Q^2Q^3$ remain on the sphere. Here $1$ denotes no action.

Write $e=2J_L$ for twice the left spin component. The other component of the left BPS inequality gives $e\ge0$. For a homogeneous weight (A.18) and the three $q_m$ shifts give
$$
 e(D_{A,p}F)=e(A)+e(F)-1-\deg p.
$$
Both bottoms have $e=0$. Hence the scalar against scalar gives zero, and a single left charge can contribute only for constant weight. For the double charge use $Q^2Y=0$ to obtain
$$
 D_{Q^2Q^3 A,p}F=-Q^2 D_{Q^3 A,p}F
$$
on a pure $Y$ bottom. This also disposes of positive weights in this case. It remains to evaluate the one-charge contour at weight one (the constant polynomial).

## The scalar calculation and its sign

Take $P(X)=\operatorname{Tr}X^d/d$ with $d$ a marked degree. For either $Q^2P$ or $Q^3P$ the grading $W=E-q_1$ is one. By (3.36) the contour lowers $W$ by one, so annihilates every scalar coefficient depending on $X$ alone. For each independent trace degree $m$ probe the origin with the single mixed trace $\operatorname{Tr}(X^{m-1}Y)$. Its grading is one. At output grading zero the full answer is fixed by the inverse half-BPS two-point matrix and the protected separated three-point function (3.50). In the free evaluation one transformed fermion on the sphere can pair with $Y$. There is no second propagator between the insertions. Equation (3.20) gives $Q^3 X=\widehat\psi_2$ on the Cartan and $Q^2 X=-\widehat\psi_3$. Only the former pairs. The factor from scalar normalization is the same at all trace degrees since the output degree is $d+m-2$.

Write $\nabla P(X)$ for the defining-trace gradient on the Lie algebra. Its Cartan entries are those of
$$
 \nabla P(X)=
 \begin{cases}
 X^{d-1},& SO,\ Sp,\quad d\ \text{even},\\
 X^{d-1}-\dfrac{\operatorname{Tr}X^{d-1}}{N}\mathbf 1,& SU(N).
 \end{cases}
$$
The first line uses the negative form transpose of the odd power. Fix the common coefficient by the cyclic rotation of (A.24) giving $\nu_\tau D_{Q^2Q^3(\operatorname{Tr}X^2/2),1}=Q^1$. Acting on a $Y$ bottom, $-Q^2 X=Q^1Y$, fixing the sign and the coefficient to $+1$ for the gradient. Thus the two mixed probes give $\operatorname{Tr}(X^{m-1}\nabla P(X))$ and zero for $Q^3$ and $Q^2$ respectively. All scalar polynomial expressions here and below stand for their protected chiral-ring values.

For distinct eigenvalues use (3.13)–(3.15). The operation kills each eigenvalue of $X$ by the invertible power-sum derivative. On the entries of $Y$ the same Vandermonde system now has right hand side given by the mixed probes. Its unique solutions are the entries of $\nabla P(X)$ and zero. For the signed groups use paired eigenvalues, odd powers and nonzero distinct squares. For $SU(N)$ append tracelessness. By the derivation law, for any marked $Y$ degree $m$,
$$
 \nu_\tau D_{Q^3P,1}(\operatorname{Tr}Y^m/m)
     =\operatorname{Tr}(Y^{m-1}\nabla P(X)),\qquad
 D_{Q^2P,1}(\operatorname{Tr}Y^m/m)=0 .
$$
On the first right hand side take the symmetrized mixed trace, with the product subtraction for $SU(N)$. The first output has $(E,q_1,q_2,q_3)=(d+m-2,d-1,m-1,0)$ and zero spins. It belongs to the two-scalar Higgs sector by saturation of the additional right bound. The second would have charges $(d-1,m,-1)$ and the same energy, violating $E\ge q_1+q_2-q_3$ at zero right spin. Thus the temporary inversion loses no output. Polynomial continuation in the two polarizations treats dependent pairs.

Apply the reduction in reverse. Every term is obtained by the same short operations, on the **same scalar expressions**, as in the free calculation. This is stronger than checking only the restriction of the final answer. For a moving product use graded exchange with the Taylor translation of (3.32)–(3.33), and for a product at the origin use (3.34). The exchange sum truncates by the bound on $e$. This proves the claim. For even orthogonal groups the displayed conclusion uses the trace sector. A polarized Pfaffian requires its own scalar gradient and trace identities and is not included here.

## Quartic operations

With the odd Taylor superfield $C$ and left derivative in the flavour coordinate $\theta_k$, the moving quartic scalar and its once and twice translated components give, up to orientation, the three variations
$$
 \theta_h\theta_l(\partial_{\theta_k}C)^3,\qquad
 \theta_h(\partial_{\theta_k}C)^3,\qquad
 (\partial_{\theta_k}C)^3,
 \qquad \{h,l,k\}=\{1,2,3\}.
$$
Indeed the constant-weight quadratic currents give respectively the contractions of two slots, a single substitution and a translation. Replacing the gradient of the quadratic by the cubic in the calculation above differentiates the **entire** cube on moving the exterior supersymmetries back, including the terms with dotted derivatives. Equivalently use the [free variations](../../so9_sp4_marked_20261221/CURRENT.md#tree-action) and the [dotted check](../level34/WEAK.md#the-dotted-terms-use-a-scalar-quartic). This gives exact operations on the kernel of marked evaluation. To compute recipe coordinates in the signed families one may use any number of auxiliary planes attaining the stable dimension. Compare the free calculation before and after that injection. No physical operation changing rank is required.
