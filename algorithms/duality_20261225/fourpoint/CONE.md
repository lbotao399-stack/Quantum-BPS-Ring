# Charge one from the curvature of the smooth instanton cone

[Question](CONE_TEST.md) · [Higher Chern numbers](CONE_HIGHER_TEST.md) · [Dimension-four spectrum](SINGLET.md) · [Full mass response](GEOMETRY.md) · [Code](cone.py) · [Results](cone.txt)

For a simple algebra let $Y$ be the closed projective orbit of the highest-root line in the adjoint representation. Write $m=h^\vee-2$, $d=\dim_{\mathbb C}Y=2m+1$ and $H=c_1(\mathcal O_Y(1))$. Put $h=H/2$. Define the classes $c_i^{\rm cone}$ by the polynomial, truncated at degree $d$,
$$
 \sum_{i=0}^{d} c_i^{\rm cone} z^i
  =\sum_{j=0}^{d} c_j(TY) z^j(1-zh)^{d+1-j}.                  \tag{15}
$$
Here the sums are over Chern degrees. There are two results.

* In the smooth semiclassical calculation of the stress-tensor four-point function, the coefficient at power zero after removing $e^{2\pi i\tau}$ is
  $$
      -\frac38\int_Y h\,c_{d-1}^{\rm cone}.
                                                               \tag{16}
  $$
  It uses the usual zero-mode measure and quartic curvature interaction. It requires no choice of equivariant extension at the vertex of the cone.
* For every simple type, the [long-root oscillator weights](ZERO.md) obey the identity
  $$
    w_{2j+1}-w_{2j+3}=
           \int_Y h^{2j+1}c_{d-1-2j}^{\rm cone},\qquad
    0\le j\le m,\qquad w_{2m+3}=0 .                            \tag{17}
  $$
  This second statement is a characteristic-class identity. With the [all-charge residue theorem](GEOMETRY.md) it reconstructs the stress lattice from the two projective orbits of a dual pair. The higher characteristic numbers by themselves do not establish a multi-instanton path integral.

For example the numbers entering (16) are $7/8,45/32$ in $B_3,B_4$ and zero in every $C_r$ of rank at least two. The signs in the exceptional cases follow from the same orientation and same absolute normalization.

| Type | $d$ | $\int_Y H^d$ | $\int_Y h\,c_{d-1}^{\rm cone}$ |
|---|---:|---:|---:|
| $G_2$ | 5 | 18 | $-21/16$ |
| $F_4$ | 15 | 4,992 | $-39/64$ |
| $E_6$ | 21 | 151,164 | $657189/524288$ |
| $E_7$ | 33 | 141,430,680 | $1052222451/1073741824$ |
| $E_8$ | 57 | 126,937,516,885,200 | $4760024206159065/9007199254740992$ |

## Which curvature occurs?

The centred smooth charge-one moduli space is the minimal nilpotent orbit, with the size and gauge orientation furnished by a long-root embedding. See [Tachikawa, $2 and $4.3](https://arxiv.org/abs/1412.7121). Use its hyperkähler cone metric from the gauge-field inner product. Removing the scale and the circle of a chosen complex structure gives $Y$. The holomorphic symplectic form has cone weight two. In particular an element of the adjoint cone is quadratic in the cone radius. The unit link is the circle bundle of $\mathcal O_Y(-1)$ with unit-speed orbit of length $\pi$. One sees the same period on the embedded orientation three-space $S^3/\{\pm1\}$.

On a local square root $z_0$ of the fibre coordinate, the cone Kähler potential is $|z_0|^2 e^K$, where the base metric has potential $K$. In the unit link convention the base Kähler form $\omega$ represents $\pi h$. Equivalently the circle connection $\eta$ has $d\eta=2\omega$ and period $\pi$. For clarity we use the positive hyperplane class for the base and the complex orientation for integration. The cone curvature annihilates the radial direction and its three complex rotations. Radial annihilation follows by differentiating $\nabla R=1$ for the Euler vector $R$. The other three follow by parallelism.

In a unitary normal frame let $B$ be the base curvature matrix with its Chern factor $i/(2\pi)$. Differentiating the potential at $K=\partial K=0$ gives the horizontal cone curvature
$$
 B-h I-P,\qquad
 P^i{}_j=\frac{i}{2\pi}\theta^i\wedge\overline{\theta^j},
 \qquad\operatorname{Tr}P=h .
$$
Here $\theta^i$ is a unitary coframe, and $h$ denotes its representative $\omega/\pi$. Indeed the fourth derivative of the exponential adds the two products of second derivatives with direct and exchanged slots to the base fourth derivative. The first gives the scalar subtraction and the second gives $P$. The Kähler Bianchi identities give $BP=PB=0$. Also $P^2=-hP$ by interchange of the one-forms. In the determinant the extra factor from $P$ is
$$
 \det\left(I-\frac{zP}{1-zh}\right)=1-zh
$$
by taking the trace of the logarithm. The radial complex line is flat in curvature. This proves (15) for the descended Chern **forms** of the cone. In the symplectic case $Y=\mathbb P^{2r-1}$ embedded by quadrics. The Euler sequence then gives $c^{\rm cone}=1$ in positive-radius local flat coordinates, in particular (16) vanishes. Its replacement at the next allowed order was calculated in [the eight-mode action](SATURATION.md).

## Integrating transverse fermions

Use the smooth semiclassical measure and interaction [(5.15), (5.27), (B.14) of Dorey et al.](https://arxiv.org/abs/hep-th/0206063). The physical inputs are the supersymmetric normalization of the determinant, the zero modes as symplectic tangent vectors with the metric measure, and the quartic interaction
$$
 S_4=\frac1{96}\epsilon_{ABCD} R_{ijkl}
             \psi^{iA}\psi^{jB}\psi^{kC}\psi^{lD}.
$$
Here $R_{ijkl}$ is the totally symmetric symplectic curvature in that reference and $\psi$ uses the scaled variables of its collective integral. The indices enumerate a local symplectic frame. In the exceptional case we use the same smooth zero-mode law. Its geometric origin is the hyperkähler quotient of connections by based gauge transformations. The inverse metric on the gauge orbits is the inverse covariant scalar Laplacian. The quadratic moment-map source in two tangent directions is the same Lie bracket that sources the scalar from two gaugino modes. Eliminating this scalar pairs two such brackets by that inverse, symmetrized in the four symplectic slots by the flavour epsilon, as in (5.27). This is a local semiclassical input, independent of a choice at a singular instanton.

The sixteen exact modes are fixed by the four external quadratics as in [the singlet argument](SINGLET.md#why-just-one-representation-occurs). The transverse space has real dimension $4m$. On an orthonormal symplectic frame the four inverse Pfaffians of $\Omega/2$ give $2^{4m}$. Symmetry simplifies the quartic coefficient to $1/4$, which cancels that factor at order $2m$ in the exponential. Identifying the first two fermion sets with the two spin components of a symplectic coframe, the last two integrate to the determinant of the curvature matrix. More explicitly the matrix with two slots lowered is
$$
 R_{ijkl}\,\theta^{k\dot 1}\wedge\theta^{l\dot 2}
$$
by (B.14), the factor $1/2$ in a curvature two-form cancelling the exchange of dotted indices. Raising one slot by the symplectic form has determinant one. The reordering of two blocks of $2m$ Grassmann components in the determinant supplies $(-1)^m=i^{2m}$. The ordered coframe volume agrees with the complex orientation. For example with $\theta^{\dot 1}=dz/\sqrt2$ and $\theta^{\dot 2}$ its symplectic conjugate, moving all barred forms to their partners gives $(-1)^m(-i)^{2m}=1$ relative to the real volume. The real Gaussian factor $(2\pi)^{-2m}$ completes the Chern normalization. Thus the transverse volume with the fermions integrated is precisely the horizontal top form $c_{2m}^{\rm cone}$. Its sign need not be positive.

At unit radius the remaining angular factor is
$$
 \int_{\rm link}\eta\wedge\omega\wedge c_{2m}^{\rm cone}
       =\pi^2\int_Y h\,c_{2m}^{\rm cone}.
$$
The angular two-form on the other two vertical directions is exactly the restriction of $\omega$, since the complex structure interchanges the two unit directions. Its horizontal part wedges to zero. The scale powers from the transverse real volume cancel those of the $2m$ curvatures. Thus the position and vertical block of the measure is universal. Before angular integration its constant is
$$
 g^8\frac{(4\pi)^2(8\pi)^2}{[(4\pi^2)(2\pi^2)]^4}
       =\frac{g^8}{4\pi^{12}}
$$
in the geometric exact variables of [(3)](SEPARATED.md). The embedded quadratic sees the same basic trace because the embedding has index one. The four exact-mode coefficients give $6^4$ and the normalized profile factors give $(\pi^2/g^2)^4$. The coefficient of the separated integral is therefore $324\int_Y h c_{2m}^{\rm cone}/\pi^2$. Multiplying by $-\pi^2/864$ from [the Ward integral](SINGLET.md#fixing-the-normalization) proves (16). This calculation assumes no additional term at separated points supported on a collapsed core.

## Proof for all levels

Apply equivariant integration to the ordinary characteristic numbers in (17). The torus-fixed lines are labelled by **signed** long roots $\alpha$. At such a line $H=-\alpha$. The tangent weights are $-\alpha$ and the $-\beta$ with $\beta\cdot\alpha^\vee=1$, by lowering the root vector by one root. Evaluate all characters at a regular Cartan element and write $a=\alpha(u)$, $b=\beta(u)$ inside the product. Formula (15) gives
$$
 (1-z^2a^2/4)\prod_{\beta\cdot\alpha^\vee=1}(1-z(b-a/2)).
$$
In (17) divide by the tangent Euler class and multiply by $(-a/2)^{2j+1}$. The two signs give equal contributions, cancelling the half from $h/H$. At the positive root the remaining term is the difference of the coefficients of powers $2j$ and $2j+2$ in
$$
 \prod_{\beta\cdot\alpha^\vee=1}
        \frac{b-a/2+za/2}{b}.
$$
Multiplying this product by $z$ gives the Weyl discriminant ratio under scaling the $\alpha$-direction. Summing proves (17). In particular the first weak coefficient in the [direct charge-one response](ONE.md#weak-coupling-checks) is $3(w_3-w_1)/8$, as in (16).

For short roots the weights are the long ones of the dual algebra. Thus (17) determines the full list entering both stress kernels. [The replay](cone.py) computes ordinary Chern numbers at two separate torus elements, subtracts the cone curvature by binomial expansion and compares with an independent discriminant scaling at a third point. For the extension to arbitrary external polynomials see [the contact integral](operators/CONTACT.md).
