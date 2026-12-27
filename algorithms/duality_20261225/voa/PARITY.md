# A Macdonald trace with no cancellations in split cohomology

[Prediction](PARITY_TEST.md) · [All-mode generation](GLOBAL.md) · [Macdonald identity](../macdonald/README.md) · [Matrix checks](SECOND_CHECKS.md) · [Physical scope](PHYSICAL.md)

For every simple gauge algebra, at every Schur weight, let $C$ be the Chevalley involution, represented up to inner automorphisms by negation on a Cartan subalgebra. On the harmonic states of the relative adjoint theory,
$$
 \boxed{\displaystyle C=(-1)^{\text{number of letters}}.}             \tag{1}
$$
This gives a cancellation-free count from a **single** twined index. In the two signed theories the untwisted Macdonald index already gives the count. In particular the all-rank Macdonald identity proves equality of the actual number of split states in **each** derivative layer, summed over ghost numbers. There is no hypothesis here about preservation of the filtration by the vertex algebra isomorphism.

## The sign

Let $L$ act on simultaneous Wick monomials by the parity of their number of letters, including both ghosts and counting every derivative of a letter once. It is a vertex automorphism, since contractions remove pairs. It anticommutes with the two summands of the residue and hence acts on cohomology. The colour automorphism $C$ commutes with the residue. Both preserve the oscillator inner product, taking a compact form. Thus they commute with the harmonic projection.

On a scalar invariant of degree $a$ the two actions are both $(-1)^a$. For $C$ this follows from ordinary restriction of one matrix. Both actions fix all the small superconformal currents, which are quadratic. By [the global mode theorem](GLOBAL.md) these fields generate **the whole quantum algebra** at all ghost numbers for every simple gauge algebra. Hence $C=L$ on quantum cohomology. The [common harmonic representatives](HODGE.md) transfer this identity to the split cohomology **in each degree**. This proof of (1) does not require a strong-generation conjecture for the exceptional algebras.

Use $i,j$ for the two scalar degrees with $b$ assigned $(1,1)$, and $t$ for the total derivative order plus the number of $p$'s, where $p=\partial c$. Let $g$ be the ghost number, the number of $p$'s minus the number of $b$'s. Then
$$
 \#\text{letters}=i+j+g,\qquad h=t+(i+j)/2,\qquad
 (-1)^{\rm F}=(-1)^g .
$$
Consequently $(-1)^{\rm F} C=(-1)^{i+j}$ on all harmonic states at those labels. The argument also works for a free abelian summand with $C$ negation.

## The integral

Use independent variables $u,v,s$ for the three degrees $i,j,t$. For the normalized Haar average over the compact connected gauge group write $M_a=\operatorname{Ad}_a C$ for the linear endomorphism of its complex Lie algebra at a group element $a$. Define
$$
 I_C(u,v,s)=\int_G da\,
  \prod_{n=0}^{\infty}
  \frac{\det(1-uvs^n M_a)\det(1-s^{n+1} M_a)}
       {\det(1-us^n M_a)\det(1-vs^n M_a)} .                         \tag{2}
$$
The numerator is the exterior supertrace on $b_n,c_{n+1}$ and the denominator accounts for the two symmetric powers. At each degree the Haar projection takes invariants and the supertrace is the same on the complex and on its split cohomology. Thus
$$
 \boxed{\displaystyle
 [u^i v^j s^t] I_C(-u,-v,s)
   =\sum_{\substack{g\in\mathbb Z\\\text{ghost degrees}}}
        \dim H^g(q)_{i,j,t}.}                                      \tag{3}
$$
The identity also holds after summing to any Schur weight. It does not resolve $g$ separately. If $I$ denotes the ordinary untwisted integral, the dimensions with $C=\pm1$ at the same labels are the coefficients of $(I_C(-u,-v,s)\pm I(-u,-v,s))/2$. In each sign the statistics is then fixed.

For types $B,C,D_{\rm even},G_2,F_4,E_7,E_8$ the involution is inner. Absorb it into the Haar variable. For $B,C$ this gives exactly the [integrals with independent fugacities](../macdonald/README.md), with the two scalar variables negated. For type $A$ use negative transpose. For the other outer cases, odd $D$ and $E_6$, (2) applies directly. All identities may be read coefficientwise as formal series.

### Three colours

One can compute (2) at $SU(3)$ from just one torus variable $z$. Compose negative transpose with inner conjugation by the antidiagonal form with alternating signs. On $\operatorname{diag}(z,1,z^{-1})$ the eigenvalues entering the integrand are
$$
 1,-1,\ z,-z,\ z^{-1},-z^{-1},\ -z^2,-z^{-2}.
$$
Take the constant term with factor $1-z^4$. Indeed the three upper root spaces give $(1-z)(1+z)(1+z^2)$. This agrees with [the folded Weyl prescription](../interior/INDEX.md#charge-conjugation). Alternatively apply the equivariant Euler formula for the homology of the positive nilpotent algebra. Only diagram-fixed weights contribute to the trace, and restriction to the fixed torus is injective on them. By Kostant's theorem the only zero weight in that homology is the trivial summand in degree zero. To see this using positive cohomology instead, its weights on an irreducible of highest weight $\lambda$ are $w(\lambda+\rho)-\rho$ for Weyl elements $w$ and half-sum $\rho$ of positive roots. Zero requires $\lambda=0,w=1$. Duality gives the homology form used here. This verifies the vacuum normalization as well.

## Consequence at physical couplings

Use the four-dimensional Schur letters with the specified interacting leading split, unitarity and the [complete weak cluster upper bound](PHYSICAL.md#weak-end). Assume conservation of $C$ and the ordinary protection of the Schur trace with this insertion and the Macdonald fugacities. These inputs are enough for a lower bound matching that upper bound. For each set of labels the absolute value of the twined supertrace is a lower bound on the physical total. Its free computation (2) is exactly the dimension of the first interacting kernel by (3). At sufficiently small nonzero coupling, for any fixed finite test, both bounds are attained. One can also sum (3) to fixed $h$ before applying the upper bound.

Thus no perturbative or exponentially small loss from the first interacting kernel can be hidden in this sector on the weak ray. This derivation of the dimension statement needs no assumption on the separated products of higher composites. The lower bound from the protected trace holds at **any** coupling where the index assumptions apply. Extra states of opposite twined signs at a jump are still possible. Under the [analytic cluster hypotheses](../interior/CHIRAL.md) the generic dimensions on a connected domain attain the same lower bounds, since the ranks are maximal generically. An operator map, the filtration at each ghost number and the full sixteenth-BPS problem require separate information. In particular the [large cancellations in the full index](../interior/INDEX.md) are consistent with (1), which is specific to Schur cohomology.
