# Four-dimensional inputs and limits of the lift test

[Algebraic comparison](MAGNETIC.md) · [Uniqueness](UNIQUENESS.md) · [Weak spectral argument](../voa/PHYSICAL.md)

Use the Schur correspondence for unitary four-dimensional $\mathcal N=2$ theories. A Schur operator of radial energy $E$, highest $SU(2)_R$ weight $R$ and Lorentz spins $j_1,j_2$ has weight $h=E-R=R+j_1+j_2$. A Higgs scalar has $h=R$. Use a unique stress multiplet at the interacting point, the ordinary positive-energy spectrum with finite pieces and vacuum line, and the nondegenerate Schur pairing after null states are removed. We use the anomaly relations, the flavour-current bounds of [Beem et al.](https://arxiv.org/abs/1312.5344), Sections 4.2–4.3, and their extension to reductive groups in [Beem](https://arxiv.org/abs/1812.06099), (9)–(22) and conclusion (v). These inputs are separate from the algebraic calculation.

## A direct test at an interacting point

Consider $SU(N)$ with $2N$ full flavours, $N\ge3$. Assume the ordinary faithful flavour action on local operators, so that in units of quark charge one all gauge singlets have charge in $N\mathbb Z$. The centre of the gauge group implements the corresponding finite baryon rotation. Use the two Higgs baryons and their conjugate pairing. They exist on the fully Higgsed branch, since one can set the conjugate quarks to zero and the first square quark matrix to a nonzero multiple of the identity. Use the protected Higgs ring at the interacting point. They have charge $\pm N$, weight $N/2$ and flavour type the middle exterior power.

From the matter representations the traceless level is $-N$ and the trace level $-2N^2$. Counting vectors and hypers gives the two-dimensional central charge
$$
 -2(N^2-1)-2N^2=2-4N^2=-(4N^2-1)+1 .
$$
The last expression is the sum of the two Sugawara central charges. The total Sugawara bound is saturated, with the special unitary flavour factor subcritical. The full stress tensor is therefore that sum. In the symmetric adjoint channel of two traceless currents, $2k+h^\vee=0$. Saturation gives the vanishing traceless symmetric current square. In four dimensions the potential adjoint quasiprimary at this weight from this product is a Higgs operator, since the unique stress multiplet is a singlet. Thus vanishing of its two-point coefficient is a null relation by four-dimensional positivity. Two-dimensional zero norm alone would not justify it.

All hypotheses of [uniqueness](UNIQUENESS.md) now hold **directly on the physical algebra**. Its entire Schur spectrum and products are those of the electric relative complex. This step does not require a strong-coupling expansion of the supercharge or protection of every free multi-letter word. It applies at each point satisfying the hypotheses. For any other interacting description with these same protected data it gives the same identification up to normalization of the opposite baryons.

## The matter sector before gauging

For $R_{0,N}$ the independent input needed is particularly small. Use the following fixture data, in the normalization $k_{2d}=-k_{4d}/2$ and $c_{2d}=-12c_{4d}$.

* Four-dimensional levels $2N,6$ for the two special unitary factors and $c_{4d}=(2N^2-5)/6$.
* A Higgs scalar $Q_{(N)}$ of $R=(N-1)/2$ in $(\Lambda^N{\bf 2N},{\bf 2})$ and its conjugate. No Higgs scalar of strictly smaller $R$ carries the same nontrivial $SU(2N)$ centre character.

For the class S description see [Gaiotto](https://arxiv.org/abs/0904.2715) and [Agarwal, Maruyoshi and Song](https://arxiv.org/abs/1802.05268v2), Section 2.1 and Appendix A.2, particularly (A.26). The last exclusion follows for instance from the indicated Higgs generators, since the moment maps are centre-neutral. One may take the levels as input from the two full punctures and the $[N-2,1,1]$ puncture. The two equal $SU(N)$ blocks have embedding index one, and the $SU(2)$ centralizing the two singletons has half-level the first column height three. The argument here does not derive the fixture from six dimensions. Using data inferred solely by assuming the duality would make the corresponding physical test conditional on that inference.

The full central charge is
$$
 -4N^2+10=-(4N^2-1)+9 .
$$
Again the total bound is saturated, now with the $\mathfrak{sl}_2$ level $-3$ contributing nine. The same symmetric adjoint null follows. For gauge primarity a pole of order $d\ge2$ of a gauge moment map on $Q_{(N)}$ would have
$$
 h'=R+1-d\le R-1,\qquad
 h'\ge R'\ge R-1 .
$$
The last inequality is the finite $SU(2)_R$ triangle rule. For $R\ge1$ this leaves only a Higgs scalar of $R-1$ in the same flavour centre sector, excluded by the input. Thus the doublet is gauge primary, with the desired nonvanishing pairing by unitarity. This establishes the hypotheses of [the gauging lemma](MAGNETIC.md#general-gauging-lemma) and [the inverse calculation](INVERSE.md). It uses no hypothesis that all Schur operators of the fixture are Higgs products.

For the magnetic *interacting* theory one can instead apply the first argument directly. The added full doublet and vector triplet change the two-dimensional central charge by $-2-6=-8$. Its number current rescaled by $N$ gives the required abelian level, and gauge-invariant doublet products with the extra hyper give the two baryons. In this version use their survival as Higgs scalars. For example in the complex Higgs quotient their products cannot be in the gauge moment ideal, whose generators are centre-neutral of weight one. A coefficient of the baryon character would need at least weight $(N-1)/2$ from the fixture and $1/2$ from the charged hyper before multiplication by that generator. This uses the protected Higgs-ring quotient by the ideal itself. If only the reduced variety is known one must check nonvanishing there or supply the baryon separately.

## What this permits one to infer

The free singlet space loses states upon switching on the gauging. [The explicit two-frame calculation](WEIGHT_TWO.md) shows different ranks of this first operation. On the electric side the [harmonic identity](../voa/HODGE.md) identifies the leading split with the relative quantum residue as graded spaces. After this step all surviving Schur operators are even. A further odd differential restricted to this space must vanish. In a unitary local problem with the above physical inputs the direct interacting argument also excludes any net change of these multiplicities from exponentially small effects. It does not determine a representative at fixed coupling or separate every term in a supercharge. In particular no instanton matrix element has been evaluated here.

For symplectic gauge group the [relative algebra](OPEN.md#global-generators) is also purely even. The same weak-cluster comparison applies with the protected flavour currents as generators. Alternatively, with the interacting current Ward identities the simple quotient of the vacuum current algebra is a lower bound, since the kernel from the universal vacuum is contained in its maximal proper submodule. The complete weak spectral cluster and leading split supply the equal upper bound. This latter comparison is at each fixed finite weight on a sufficiently weak nonzero ray. The proof for the electric unitary theory using the two baryons does not by itself exclude extra states at special couplings in the symplectic theory. None of these statements addresses general sixteenth-BPS states in $\mathcal N=4$ Yang–Mills.
