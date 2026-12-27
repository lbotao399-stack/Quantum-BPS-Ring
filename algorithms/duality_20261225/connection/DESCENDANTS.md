# Which protected generators are compared?

[Product homotopy](PRODUCTS.md) · [Cap calculation](CONTACTS.md) · [Interior products](../interior/CHIRAL.md#products)

Use the saturated letters and physical generators of [the free centralizer calculation](../../su3_primary_20261220/CHANNEL.md#physical-centralizer-at-leading-order). Take $Q=Q^4_-$. For a flavour $i=1,2,3$ the charge $Q^i_+$ appends that flavour at the free end. The barred charge $\overline Q_{\dot\alpha i}$ replaces that flavour by the chosen dot $\dot\alpha$. They commute in the graded sense with $Q$, and their anticommutator at equal flavour gives the corresponding holomorphic translation with its original normalization. We compare these operations in the [regular frame](README.md) on the divided cohomology. Only generator-dependent scalar units remain. No independent change of coordinates for each descendant at each level is needed.

## Chiral insertion on the other currents

For graded maps use the graded commutator $[\, ,\,]_{\rm gr}$. Keep the [same assumptions on the common extensions](CONTACTS.md#ward-equation-and-hypotheses) for all the supersymmetry currents and descendants of the chiral mark. For $T=Q^i_+$ the separated mark is killed and the current argument gives
$$
 \partial_\tau T=T A-A T+cT.
 \tag{1}
$$
For $R=\overline Q_{\dot\alpha i}$ the separated variation of the chiral mark is a divergence. In this case
$$
 \partial_\tau R=R A-A R+c_{\rm b}R+[Q,K]_{\rm gr},                 \tag{2}
$$
with the same cap $A$. The scalar $c_{\rm b}$ concerns this derivative of the barred charge, with no conjugacy assumption. We explain the homotopy in (2), since just dropping the divergence at a small sphere would be incorrect.

Use the stress tensor multiplet variation of [Basu, Green and Sethi (2.5)](https://arxiv.org/abs/hep-th/0406231v3) and its half-BPS descent. For fixed $i\ne4$ the top can be obtained by applying the two unbarred components of flavour $4$ and the two of flavour $i$ to the quadratic bottom in $\Phi_{4i}$, with the action coefficient included. This is the chiral top in the $\mathcal N=2$ subalgebra on these two labels. The bottom is killed by the barred charges of those labels by [the scalar transformation (D.3)](https://arxiv.org/abs/2306.04673v2). Moving $R$ through the four charges replaces one of the flavour-$i$ actions by a translation and leaves **both** flavour-$4$ actions. In particular the resulting divergence is $\partial_\mu W^\mu$ with $W^\mu=[Q,V^\mu]_{\rm gr}$ in separated correlators. Here $\mu$ is a spacetime slot. The order and constants in $V^\mu$ are inherited by taking $Q^4_-$ to the left. Use the representative of the chiral marginal top just described, with any equation-of-motion and contact terms retained in the local subtractions. This argument fails for $i=4$.

To see the contact, let $x$ be the mark and $y$ the barred current point. Remove derivatives of delta functions in the divergence by the same current extension as for (1). Its remaining separated charge residue is $\delta(y-x)\partial_\mu W^\mu(x)$. Subtract the current contact $\delta(y-x)W^\mu(x)$. The divergence in $y$ is now
$$
 \partial_{x^\mu}\big(\delta(y-x)W^\mu(x)\big).
$$
With flux cutoff $f$ equal to one at the ket and zero at the bra, the extra term over the inner action on the ket is $\partial_{x^\mu}(f(x) W^\mu(x))$. Its integrated finite part is the ket-cap flux, with orientation inherited from the punctured domain. Move $Q$ off $V^\mu$ on the separated cap before taking that finite part. It gives precisely the graded commutator in (2), with $K$ the oriented finite-part flux of $V^\mu$ acting on the word. The projection to the required charges commutes with this operation. The integrated difference from the actual differentiated current including its explicit variation is conserved away from the punctures, since the total mark derivative vanishes there. The unique-current assumption gives $c_{\rm b}R$. The rest of the raised-bra calculation is the one in [the charge comparison](CONTACTS.md#ward-equation-and-hypotheses). Use regular scaled cap and primitive insertions as in [the product variation](PRODUCTS.md#differentiating-a-sphere-product). In particular no inverse of a vanishing gap is used.

## Shifts of the transformed generators

Write $g=g_{\rm YM}$ and put hats on coefficients scaled by $4\operatorname{Im}\tau/\mathrm i$. The constant coefficients are
$$
 \widehat c_0=\tfrac12,\qquad (\widehat c_{\rm b})_0=-\tfrac12 .
$$
The first was fixed by the interacting split. For the second apply (2) to a free nonzero scalar-to-dotted-fermion transformation on a singlet. The weight difference of the cap is $-1/2$, and the last term vanishes at power zero since the undivided charge on the face has no constant term. Let $s$ count the extra increase of each dotted degree beyond the free change of the relevant generator. By the [charge equations](../../su3_primary_20261220/CHANNEL.md#complete-cochains) the letter loss equals $s$ for both generators. At power $m>0$ the connected vertex count $r+t\le m+2$ on the active input and output numbers $r,t$ applies to these currents as to $Q$. Equality $s=m$ or higher requires a single output. Its doubled dotted spin would exceed the total input value by $2s$ for $T$ and $1+2s$ for $R$. Their own doubled spins are zero and one, respectively. Thus only $s<m$ occurs. A positive spectator or frame correction also has strictly smaller shift. Both statements hold before and after conjugation by $F$.

In $B=\widehat A+e\widehat c$ the left grades of $T,R$ change by one and zero. On replacing $\widehat A$ by $B$, equations (1),(2) therefore have scalar terms $2\widehat c$ and $\widehat c_{\rm b}$. In the frame $F$ the right minus left action of $B_0$ gives $s-1$ and $s+1/2$, respectively. Let $u,v$ be the unique scalar series starting at one with
$$
 g\partial_g\log u=2\widehat c-1,\qquad
 g\partial_g\log v=\widehat c_{\rm b}+1/2 .
$$
These are units because the right sides have zero constant terms. After dividing the transformed generators by $u,v$ respectively, the coefficient equations have left side $m-s$ times the generator. The first right side is zero. The second is a graded commutator with $Q'=F^{-1}QF$. Divide the coefficients of its primitive at power $m$ and extra shift $s$ by $m+1-s$ when nonzero, and set the other coefficients to zero, as in [the product proof](PRODUCTS.md#removing-every-nonmaximal-coefficient). Since a term of $Q'$ has power one more than its dotted shift this removes all components off $m=s$ by a regular homotopy. Only the free term remains there. Hence on cohomology
$$
 F^{-1}T F=u\,T_0,\qquad F^{-1}R F=v\,R_0 .
$$
Holomorphic translations have the common factor $uv$ by the supersymmetry algebra. The free operations are precisely the Taylor operations with their free physical phases. Scalar multiplication of a generator by a unit in this comparison does not assert its physical adjoint normalization.

## Scalar coordinates and fixed lists

At a single scalar direction of degree $d$ the saturated space consists only of that scalar raised to degree $d$ in all invariant combinations. Indeed the other two flavour counts force zero dots and there is no predecessor of length $d-1$ with $d$ occurrences of that direction. The entire space is protected. Choose the physical basis given by applying $F$ to the defining trace coordinates there and polarize by internal symmetry. The [product result](PRODUCTS.md#removing-every-nonmaximal-coefficient) makes this a choice compatible with ordinary scalar multiplication. Now every translated row is carried to the specified ordered row with the scalar powers just computed. This identifies the actual product tensors and, after accounting for those scalar factors, their relations. A separately prescribed normalized primary at a degree with several independent scalar operators could involve mixing. The argument fixes the frame for the comparison and does not assign such a normalization.

The complete span of basic scalar operators, their products and all these descendants is independent of the scalar basis. Thus the regular marked-image conclusion also follows at fixed rank from the product and current hypotheses, without continuing an inverse trace form across ranks. The [independent universal argument](PRODUCTS.md#a-comparison-using-only-the-image) uses no derivative of a barred current and no separated comparison of trees.
