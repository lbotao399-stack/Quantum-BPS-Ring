# The first symplectic instanton and its eight-fermion action

[Sphere calculation](operators/PAIRS.md) · [Separated four points](SEPARATED.md) · [Two-point logarithm](LOG.md) · [Threshold test](SATURATION_TEST.md) · [Lower powers](EIGHT_TEST.md) · [Checks](saturation/README.md)

Take $\mathcal N=4$ Yang–Mills with group $USp(2r)$, $r\ge2$, $g=g_{\rm YM}$, and remove the positive charge-one weight $e^{2\pi i\tau}$. At fixed engineering dimension $n$ on each side of a two-point function, the first possible coupling power on the smooth core is $g^{2r+2-n}$. For every
$$
 n=2p+2,\qquad 1\le p\le r,
$$
the scalar Lorentz sector of internal charge $n-4$ attains this bound. Its first logarithm has rank one. We get the **absolute** coefficient of the corresponding four-point integral on the sphere,
$$
 -\frac{(2r-2p+1)!}{(r-p)!}
       \left(\frac{g^2}{64\pi^2}\right)^{r-p},
$$
directly from flat space. This is the response normalized by the free norm of the characteristic coefficient of degree $2p$. The [independent localized answer](operators/PAIRS.md#exact-first-weak-order-in-the-symplectic-theory) uses $y=\pi\operatorname{Im}\tau=4\pi^2/g^2$.

The special feature of this instanton is that there is no four-mode action. For $p<r$ one needs $r-p$ powers of a definite **eight**-mode term. At $p=r$ all fermions can instead come from the external operators.

## Physical inputs

Use the ordinary semiclassical expansion about an isolated charge-one instanton, at zero scalar vacuum expectation value. We use smooth collective coordinates, a covariant gauge, the supersymmetric fluctuation measure, and a stationary elimination of nonzero modes at tree level. Use canonically scaled local words with no negative-power changes of frame beyond the elementary normalization. The bare spacetime derivatives and covariant completions belong to the same letter. The separated result assumes the usual extension with no extra contribution of an ideal instanton at distinct external points. For coincident composites use local subtraction, with no added scale-dependent term supported at a collapsed core. The logarithm calculation specifies the cutoff-independent residue from approaching this boundary. An independent microscopic definition allowing extra boundary terms would have to be compared there. We do not deduce these path-integral inputs from duality.

The gauge convention is $\nabla_\mu=\partial_\mu-iA_\mu$ with the geometric $1/g^2$ action. For the constrained instanton parameters use [Hollowood, Khoze and Mattis, (2.13)–(2.15), (3.1)–(3.8)](https://arxiv.org/abs/hep-th/9910118). The auxiliary group is $O(1)$. Its Lie algebra vanishes, hence the ADHM four-fermion term $\epsilon_{ABCD}\operatorname{tr}\Lambda^{AB}L^{-1}\Lambda^{CD}$ is absent. There are $8(r+1)$ fermion coordinates. Sixteen are exact. With the instanton embedded in a quaternionic line, write the remaining coordinates $\nu^A$, $A=1,\ldots,4$, as four Grassmann columns of length $2r-2$ in its symplectic complement. Superscript $t$ below takes the symplectic dual of a column. The matrix
$$
 T_\nu^{AB}=(\nu^A)^t\nu^B
$$
is symmetric because its entries are made from anticommuting columns. The $A,B$ are internal component labels.

## Counting all fluctuation components

The geometric measure contains $g^{4r+4}$. Scaling every fermion coordinate by $\sqrt g$ cancels it by the Berezinian. Put one $1/g$ per external letter, and retain the unscaled propagator power $g^2$ and internal vertex power $g^{-2}$. Split an insertion into individual letter vertices before taking connected components. A component with $b$ external vertices, $\ell$ ordinary loops and $z$ zero modes has exponent
$$
 b-2+2\ell+z/2 .
$$
Indeed if there are $I$ internal action vertices and $P$ propagators, $P-I-b+1=\ell$. Background insertions from the unscaled instanton cost zero. Local terms from a fluctuation determinant or the logarithm of the collective-coordinate Jacobian start at loop order one.

This exponent is at least $z/4-D/2$, where $D$ is the total engineering dimension of its external letters.

* At $b\ge2$ the inequality is strict.
* At $b=1$ the condition is $z+2D+8\ell\ge4$. Equality requires a minimal tree profile. The possibilities are a scalar with two modes, an active gaugino with one, or the active curvature with zero. The other chirality, derivatives and higher profiles are strict. No gauge potential appears as a standalone covariant letter.
* At $b=0$ the bosonic saddle has already been factored out. An internal singlet has degree divisible by four in the chiral zero modes. The entire degree-four tree contribution vanishes as above. Equality requires a degree-eight tree or a mode-free one-loop contribution. Group all diagrams of the reduced tree action at fixed degree before applying this count.

Summing gives $2r+2-D_{\rm total}/2$. In particular the four stress-multiplet bottoms require at least $g^{2r-2}$. This bound concerns charge one. At charge three the [direct residue](signed.py) at $u_j=i a_j$ is
$$
 -\frac{2}{3\cdot 4^r}\left(2+3r+\frac94(r-1)
                  \sum_{j=1,\ldots,r\ {\rm colours}}a_j^2+\cdots\right).
$$
The Gaussian average of the quadratic sum is $r(2r+1)/(8y)$. After $\Delta_\tau/4$ the stress response at power zero is $-9(r-1)r(2r+1)/(16\cdot4^r)$. Odd charge alone does not imply the suppression.

## Computing the first surviving tree

The lowest nonconstant term of the reduced classical action is independent of the sixteen exact coordinates. To see this, solve the field equations in a complement to the zero modes. The variation of the resulting action by a symmetry reduces to the tangential variation because the normal derivative vanishes. At degree seven in fermions the broken supersymmetries and superconformal symmetries act on a possible degree-eight term only by their constant translations in the sixteen directions. Variations of lower terms give zero. The projected transformations span all sixteen at nonzero size $\rho$. Thus we may set the exact coordinates to zero for this computation.

There is also a restriction from the centralizer $USp(2r-2)$. The degree-three source for the other gaugino contracts three transverse modes with the alternating four-flavour tensor. It is completely symmetric in their three colour slots. A correction to the connection at degree four similarly requires a symmetric fourth power. Under the centralizer the adjoint of the full group contains only singlets, fundamentals and the symmetric square. Neither higher symmetric power can occur. In particular both sources vanish with the exact variables set to zero. This can also be seen in the cubic term by the symmetry of $T_\nu$. Corrections at degrees five and six would multiply the already stationary linear fermion and quadratic scalar equations in the degree-eight action. Thus only the scalar potential survives.

Use the kinetic and potential terms of [Dorey, Hollowood, Khoze and Mattis, (4.19), (4.54), (4.58)](https://arxiv.org/abs/hep-th/0206063) and the equivalent complex scalar formula [(2.67)–(2.73)](https://arxiv.org/abs/hep-th/9901128). In the six increasing pairs $A<B$ of the antisymmetric tensor $\Phi^{AB}$ the bilinear form pairs complements with the sign of the four-index permutation. This is the form in $\tfrac14\epsilon_{ABCD}\operatorname{tr}\nabla_\mu\Phi^{AB}\nabla^\mu\Phi^{CD}$. In an orthonormal real basis the potential in the action is $-1/(2g^2)$ times the trace of the squared commutator, summed over **ordered** scalar pairs.

Write $x_0$ for the centre, $f=(\rho^2+|x-x_0|^2)^{-1}$. In the transverse block the minimal profile is
$$
 \Phi^{AB}=\frac{f}{2\sqrt2\,i} M^{AB},\qquad
 M^{AB}=\nu^B(\nu^A)^t-\nu^A(\nu^B)^t .
$$
Moving a Grassmann column around a defining trace gives one overall minus sign. Thus for the antisymmetric elementary matrices $E_{AB}$ with entry $+1$ in row $B$, column $A$,
$$
 \operatorname{tr}(M^{A_1B_1}\cdots M^{A_jB_j})
 =-\operatorname{tr}_4(E_{A_1B_1}T_\nu\cdots E_{A_jB_j}T_\nu).
$$
In the scalar potential the resulting invariant polynomial is of degree four in a symmetric matrix, hence proportional to $\det T_\nu$ by congruence under $SL(4)$. Work with a formal commuting symmetric matrix before substitution. Set it to the identity. For the Hodge star on pairs,
$$
 [*E_{AB},*E_{CD}]=[E_{AB},E_{CD}].
$$
Exactly 24 ordered pairs share one index, each giving trace $-2$ for the squared commutator. The Grassmann minus therefore gives $48\det T_\nu$. Restoring the factors,
$$
 S_8=-\frac{48}{2\cdot64\,g^2}\det T_\nu
           \int_{\mathbb R^4} f^4\,d^4x
     =-\frac{\pi^2}{16g^2\rho^4}\det T_\nu .                 \tag{1}
$$
This formula uses the **geometric** fermion variables before the $\sqrt g$ rescaling. In the exponential $e^{-S}$ the sign is positive. The [component check](saturation/bulk.py) evaluates the cubic source and quartic scalar term directly with the Grassmann entries. No sphere coefficient is used to determine (1).
