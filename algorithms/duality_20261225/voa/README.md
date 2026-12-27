# The Schur operator algebra for dual root systems

[Local comparison](../README.md) · [Question](../SCHUR_ALGEBRA_TEST.md) · [Physical assumptions](PHYSICAL.md) · [Checks](CHECKS.md)

For a simple gauge algebra $\mathfrak g$ use the [quantum relative BRST residue](HODGE.md#conventions) of the adjoint symplectic bosons and small ghosts of four-dimensional $\mathcal N=4$ super Yang–Mills. Denote its cohomology in all ghost numbers by $H^\bullet_{\rm rel}(\mathfrak g)$. There is an isomorphism of conformal vertex superalgebras at **every weight**
$$
 \boxed{
 H^\bullet_{\rm rel}(\mathfrak{so}(2r+1))
 \ \cong\
 H^\bullet_{\rm rel}(\mathfrak{sp}(2r)).
 }
$$
Here $\mathfrak{sp}(2r)$ is the complexification of the Lie algebra of $USp(2r)$. Use the defining trace on each side. The map fixes the defining even scalar powers, matches the small superconformal currents and preserves flavour, translation, ghost number, every mode product and the vacuum functional. Consequently the **unsigned** dimensions agree. The proof uses neither the Schur index identity nor inverse-coupling duality as an input.

## The map

* [Restrict one scalar](LOCAL.md) to the regular Cartan, retaining its conjugate momentum, both odd fields and all derivatives. The correction to the momentum paired with a Cartan vector $u$ is $\tfrac12\partial D_u\log D$, where $\partial$ is holomorphic translation, $D_u$ is a directional derivative and $D$ is the product of the roots evaluated on the scalar. The [corrected supercurrents](CURRENTS.md) depend on the reflection planes. Root lengths cancel. The [matrix Laplacian](RADIAL.md) checks the correction on every scalar degree.
* [Recover the global algebra](GLOBAL.md). The perfect vacuum pairing excludes a kernel. Modes of the scalar invariants, their two fermion partners and their flavour lowerings exclude an orthogonal complement at positive degree. Thus a common mode word in the generating fields gives the operator identification, independently of its presentation. More generally the same proof works for any Cartan isometry taking the root planes to one another, with the corresponding pullback on invariant polynomials.
* [Strong generation](STRONG.md) uses the free cyclic calculation in [He, Theorem 2.3](https://arxiv.org/abs/2610.24594v1) and the trace reversal projection. For both signed series the normal differential span of the short multiplets of degrees $2,4,\ldots,2r$ is the whole algebra. For type $A$ the strong-generation result is already [He, Theorem 1.1](https://arxiv.org/abs/2610.24594v1). The all-mode statement includes the other simple algebras.
* [Extension and growth](INTEGRABLE.md). Exactly the Weyl-invariant localized fields finite under the flavour zero modes extend. For any simple algebra of rank $r$ at Schur weight $h$ the total dimension, counting both parities positively, is at most $\exp(\pi\sqrt{2rh})$.

## Which quantum correction matters?

For the Schur words the [harmonic identity](HODGE.md) answers the vector-space question after (3.20) of [Chang, Lin and Wu](https://arxiv.org/abs/2310.20086v2). The split $q$ and the quantum residue $q+s$, where $s$ removes a pair and inserts one letter, share harmonic representatives. With the divided-jet oscillator metric for any complex $t$,
$$
 \{q+t s,(q+t s)^\dagger\}=(1+|t|^2)\{q,q^\dagger\}.
$$
This includes anomaly-free conformal gaugings of free symplectic matter. There is no additional state lift from $s$. The quantum **products** do change, as the derivative in the supercurrents demonstrates. The isomorphism above uses the quantum products. The complete four-dimensional $SU(2)_R$ filtration remains a separate question.

[The two outermost layers](FILTRATION.md) admit a finer comparison. At zero derivative degree [derived Cartan restriction](HALL.md) is an isomorphism for all classical reductive groups. For the unitary and signed series its [one-index version](ADJOINT.md) is injective and determines every class at the first derivative degree. The proof uses [quantum lifts of mixed Pfaffian relations](LIFT.md). These two layers are generated even by uncorrected trace products. [Finite checks](JET_CHECKS.md).

[At weak but nonzero coupling](PHYSICAL.md), protected generator correlators give a lower bound attaining the one-loop upper bound, under the stated spectral and weak-limit hypotheses. This rules out further perturbative or exponentially small losses at each fixed Schur weight. Under the additional regularity and Schur Ward inputs the algebra comparison holds at generic inverse couplings. It leaves possible extra states at isolated jumps and the general sixteenth-BPS algebra open.

[The Chevalley insertion](PARITY.md) gives an exact unsigned count at every derivative degree and every simple gauge algebra, summed over ghost number. In particular the ordinary Macdonald coefficients of the two signed groups already give the unsigned dimensions after a scalar sign. At [two derivatives](SECOND.md) all split states in the unitary and signed series are again ordinary trace products. In the [direct three-colour test](SECOND_CHECKS.md), an ordinary coefficient 4 hides 80 states.

As an independent test, the [five-quartic Wick difference](PENTAD.md) on either set of free fields is generically nonzero before imposing the Schur kinematics. Its 158 labelled terms combine into a squared alternating pentad that vanishes identically on the Schur locus. At rank three the coefficient of the doubled pentagon changes from $18\,569\,376$ to $19\,537\,056$. Its cancellation in the complete correlation function depends on the kinematics.
