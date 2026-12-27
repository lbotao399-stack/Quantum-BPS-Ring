# A logarithm on a complete internal-charge space

[Direct action](SATURATION.md) · [Separated amplitude](SEPARATED.md) · [Free norm and signs](FLAG.md) · [Spectral test](saturation/README.md) · [Prospective questions](LOG_TEST.md)

Consider the charge-one contribution in $USp(2r)$ with the [same semiclassical assumptions](SATURATION.md#physical-inputs). Strip $e^{2\pi i\tau}$. Let $J$ give $X=\Phi^{12}$ charge one and $\bar X=\Phi^{34}$ charge minus one. Take the **entire** free gauge-invariant space with Lorentz spin zero, engineering dimension $n=2p+2$ and $J=n-4$, $1\le p\le r$, including descendants and fields other than scalars. Set $d=r-p$. Use the inverse physical free two-point form on one index. At order $g^{2d}$ the dimension correction has rank one and trace
$$
 -\frac{24n^2(n+1)^2}{(n-2)(n+3)(2r+2)(2r+3)}
       \frac{(2d+1)!}{d!}\left(\frac{g^2}{64\pi^2}\right)^d .
                                                               \tag{5}
$$
The conjugate instanton is separate. The trace includes one highest internal weight per contributing multiplet. In particular at $p=r$ the sum of shifts at power zero is $-24n(n+1)/((n-2)(n+3))$. The energy exceeds the BPS bound by four units in these contributing highest-weight states.

## Which fields attain the bound?

A two-point function of dimension $n$ cannot contribute below power $2r+2-n$ by [the component bound](SATURATION.md#counting-all-fluctuation-components). At equality the exact fermions occur only in the minimal external profiles, through the eight components $\zeta^A_\alpha(x)$ at a site. This follows for the linear gaugino as well as the scalar from the projected ADHM column. The curvature has no modes at this order. All sixteen exact modes are necessary. For each flavour $A$ the two rows at one point span a two-plane in its four exact modes. Stacking the two sites and subtracting the first two rows from the last gives the determinant $\det(x_2-x_1)$ in the translation frame with rows $(1,x_i)$, nonzero at distinct Euclidean points. Hence **both** sites must supply all eight available there. Their product is neutral. At charge $J\ge0$ each further mode has charge at most $1/2$. At a single site
$$
 8+2J\le\#\{\text{external modes}\}\le 2n.
$$
At $J=n-4$ both inequalities are equalities. Only scalar words can contribute. The remaining modes at that site all have flavour 1 or 2, and on the opposite site 3 or 4. The missing $8d$ modes in total come from the degree-eight action. No assumption of a scalar truncation was used.

The functional is a singlet of the two internal $SU(2)$ groups on the pairs. The full two-point matrix is $SU(4)$-equivariant and vanishes at higher $J$. Consequently only the highest internal weight of $[0,n-4,0]$ contributes here. For example a representation with higher maximal charge would already have its entire multiplicity matrix zero at that higher charge.

Every scalar invariant is a linear combination of products of traces by symplectic invariant theory. Each adjoint has two symmetric fundamental slots, so the pair contractions are unions of cycles. On the minimal profiles each trace is a four-dimensional trace in $T=B^t B$, with the Grassmann minus in [the action calculation](SATURATION.md#computing-the-first-surviving-tree). At this highest weight, after removing the common profile factors, the polynomial must be a multiple of
$$
 \det T\,\det(T_{12})^{p-1}.                                  \tag{6}
$$
Indeed its four row lengths in $GL(4)$ are $(2p,2p,2,2)$ by degree and highest weight. On the open set of symmetric matrices with nonvanishing leading principal minors, triangular elimination reduces a highest polynomial to its values on diagonal matrices. The prescribed character fixes those values up to scale, and (6) realizes it. The scalar coefficient may thus be found by **setting $T=1_4$ before the mode substitution**. This is the evaluation in [traces.py](saturation/traces.py). At the opposite site the same argument applies to the complementary pair. The resulting two-point matrix factors.

## Radial residue

Use unit free scalar covariance after removing the propagator constants as in [(2)](SEPARATED.md). In the symmetric colour basis on $V=\mathbb C^{2r}$ a normalized scalar of flavour $AB$ and unordered colour pair $i,j$ evaluates on Grassmann variables $\chi_i^A$ by the exterior map
$$
  \frac{\chi_i^A\chi_j^B+\chi_j^A\chi_i^B}{\sqrt{2(1+\delta_{ij})}}.
                                                               \tag{7}
$$
The actual scalar profile multiplies this by $f/\sqrt 2$ up to the common phase and the symplectic identification of one slot. The two ends together have even $n$ and no remaining phase. The colour basis here is orthonormal, so $\delta_{ij}$ tests equality of the component labels. The first $2p$ colours span a symplectic subspace containing the instanton line in the first two colours.

Define the functional by extracting the ordered exterior coefficient of all first $2p$ entries of flavours 1 and 2, and both first entries of 3 and 4, after (7). Keep the same ordering at both ends. Let $F$ be its Riesz vector on the invariant space, in the free Hermitian form, with the linear functional $\langle F|$. Equivalently project the vector of this coefficient by compact group averaging. In the transverse integral this coefficient is the value at $r=p$ on one site with the common profile stripped. For $r>p$ the dependence on the transverse modes at that site must be $\det((T_\nu)_{12})^{p-1}$. Its top coefficient on $2p-2$ transverse colours is $(2p-1)!$ by the two-flavour identity. Thus when multiplying the two functionals use (4) **divided by** $((2p-1)!)^2$. This also explains why a rank-one answer persists when the transverse space is larger than the one filled at the site.

Let $\mathcal P$ be the internal reflection specified in [the norm calculation](FLAG.md#conjugation). With the ket functional $\langle F|$, the opposite end supplies $|\mathcal P F\rangle$. Multiplying the measure, $(8\pi^2/g^2)^n$, $2^{-n}$ from (7), the exact modes, the divided (4) and $(-S_8)^d/d!$, the separated result is
$$
 \frac{2^{n+2}}{\pi^2(n-3)!}
 \frac{(2r+1)!}{(2p+1)!\,d!}
 \left(\frac{g^2}{64\pi^2}\right)^d |\mathcal P F\rangle\langle F|\,
 (x_{12}^2)^4
 \int\frac{d^4x_0\,d\rho}{\rho^5}
      (\rho^2 f_1 f_2)^{n+4}.                                \tag{8}
$$
Here and in the logarithm the bra index is raised with the free form. To extract a local anomalous dimension, cut off $\rho<\epsilon$. Near each endpoint the singular radial integral, after removing $(x_{12}^2)^{-n}$, is
$$
 \int d^4x_0\,\frac{\rho^{2n+3}\,d\rho}{(\rho^2+|x_0|^2)^{n+4}}
      =\frac{\pi^2}{(n+2)(n+3)}\frac{d\rho}{\rho}.
$$
For the residue take disjoint fixed neighbourhoods of the endpoints. Rescaling the centre by $\rho$ gives the displayed convergent integral in each. The tails away from these neighbourhoods have strictly positive radial degree. The two contributions to $\log(|x_{12}|/\epsilon)$ give exactly one such coefficient of $\log(x_{12}^2/\epsilon^2)$. The dimension shift has the **negative** of this coefficient by expansion of $(x_{12}^2)^{-\Delta}$. Thus it is
$$
 -\frac{2^{n+2}}{(n-3)!(n+2)(n+3)}
 \frac{(2r+1)!}{(2p+1)!\,d!}
 \left(\frac{g^2}{64\pi^2}\right)^d
 |\mathcal P F\rangle\langle F| .                              \tag{9}
$$
The same radial residue follows by coalescing two opposite polarizations of (2) at either end with combined degree $n$ at each. For example use equal $p$ at sites 3 and 4 and unit $p_i$ at 1 and 2, pairing 1 with 4 and 2 with 3. The exact-mode and distance factors tend to the ones in (8). Between the pair separation and the fixed distance of the two pairs the integral is precisely the logarithmic radial integral. The regions at the scale of the pair separation contribute finite terms by rescaling.

## Spectral interpretation

At the same engineering dimension there is no charge-one correction at a smaller power from any other entry, by the first bound. Lower dimensions start strictly later. Perturbative changes of the Gram form and positive-power perturbative rotations cannot affect (9) at its first order. A finite change of frame in the instanton sector starting at that order contributes a commutator with the perturbative dilatation correction only at higher order. This uses a regular local subtraction scheme. Eigenvectors themselves may have a more singular expansion in the coupling after diagonalization. For comparison see the twist-four analysis of [Alday and Korchemsky, Sections 3–4](https://arxiv.org/abs/1610.01425).

Taking a trace gives the sum of dimension shifts independently of any degeneracy. Taking a trace with a projector on a one-loop eigenvalue gives the sum in that one-loop cluster. Further coincidences with operators containing derivatives or other fields can require higher perturbative diagonalization to label individual states. The positive and negative orientations must be combined for a Hermitian observable at real angle. Nothing here identifies a nonperturbative differential acting on perturbative BPS cohomology.
