# Which Cartan expressions extend?

[Initial test](../SCHUR_ALGEBRA_TEST.md) · [Global comparison](GLOBAL.md) · [Localized currents](CURRENTS.md)

In the $W$-invariant algebra on the [regular Cartan](LOCAL.md), take the vectors belonging to finite-dimensional modules for the zero modes of $e,H,f$. These are precisely the image of the global relative cohomology. This gives a membership test using the lowering current alone, independent of constructing a polynomial BRST lift.

## Finite flavour action

The degrees are those inherited from the localized free system. The zero mode of $H$ measures twice the flavour weight and $e_{(0)}$ is locally nilpotent, reducing the number of momenta. It suffices to require local nilpotence of $f_{(0)}$ on each vector. Indeed decompose the vector into finitely many weight components. The enveloping algebra is spanned by ordered powers with the lowering operators acting first and the raising operators last. The two local bounds give finite-dimensionality. Conversely a finite-dimensional representation has both bounds. These vectors form a subalgebra since the three operators are derivations of every mode product. It contains the global algebra by its finite-dimensional homogeneous weight spaces.

Filter by the number of momentum jets $y$. The part of $f_{(0)}$ raising this number by one is the derivation sending each $x$ jet to the corresponding $y$ jet and killing $y,B,C$. Indeed a contraction of the quadratic momentum term with a scalar gives this operator. Two contractions cannot raise the count. A term with only one momentum has no fermion by [the degree calculation](CURRENTS.md#fixing-the-derivative), and its singular contraction either uses that momentum or removes one of the momenta in the input. Terms with no momentum cannot raise the count.

Thus the leading symbol of every finite vector is polynomial, even in the undifferentiated scalar. To see this, exponentiate the leading derivation with parameter $t$. It replaces the scalar series by $x+t y$. The formal Taylor series of the leading symbol under this substitution must terminate. A reduced pole on any linear root factor would persist as a pole at $t=-\alpha(x)/\alpha(y)$ over the generic coefficient field. Indeed at that value the shifted scalar is generic on the hyperplane, the momentum is independent, and the shifted higher scalar jets remain free. Apply the argument separately to each exterior coefficient. Hence there is no denominator.

In particular the character at each conformal weight, flavour and ghost number is bounded coefficientwise by that of the ordinary **polynomial** $W$-invariant system of Cartan oscillators. To see finiteness, distinct leading symbols at fixed momentum count are independent on the associated quotient. Each polynomial symbol of weight $h$ has at most $2h$ letters, so there are finitely many such counts and monomials. This argument does not assert that every polynomial symbol lifts.

## Equality before localization

Write $C$ for this subalgebra of finite vectors and $V$ for the embedded global algebra. Its weight zero is the vacuum line. Its weight one is precisely the three flavour currents. Indeed an irreducible Weyl group has no invariant vector and has a unique invariant bilinear form up to scale. The weight-one polynomial symbols consist only of the quadratic scalar and momentum pairings. All three are attained. Hence $\pi L_1=0$ also on $C$.

If $C$ were larger, at a weight of excess dimension take a nonzero vector of $C$ pairing to zero with all the vectors of $V$ of that weight. By [the mode argument](GLOBAL.md#orthogonality-to-mode-words), now with $V\subset C$, all such vectors form a $V$-submodule. This submodule has zero intersection with $V$ by the perfect pairing there. But for any of its nonzero vectors, a sufficiently high power of the mode $D_{(-1)}$ of the discriminant puts it in $V$ without killing it.

Indeed choose a localized BRST cycle representing the vector, averaging over $W$ to descend the cover. Its coefficients have bounded denominators in $D(X)$. In simultaneous ordered coordinates the leading action of $D_{(-1)}$ is ordinary multiplication. Every other term contracts at least one momentum and decreases their number, with polynomial coefficients and no differentiation of the rational scalar coefficients in the input. In the power expansion at most the initial momentum count of the operations can be of the second kind. Thus a sufficiently high power is represented by a polynomial cycle. In the Cartan algebra the leading action is multiplication by $D(x)$ and is injective, also in the presence of exterior coefficients. This contradicts zero intersection and proves the criterion.

## An unsigned growth bound

Drop the Weyl projection to obtain a simpler bound. For rank $r$, let $d_h$ denote the total dimension of the quantum Schur cohomology at weight $h$, counting both parities positively. At any real $\beta>0$ the preceding argument gives
$$
 d_h e^{-\beta h}\le
 \prod_{n\ge1}
 \frac{(1+e^{-n\beta})^{2r}}
 {(1-e^{-(n-1/2)\beta})^{2r}} .
$$
The boson logarithm per species is bounded by $\pi^2/(6\beta)$ by expanding it and using $2\sinh(k\beta/2)\ge k\beta$. The fermion logarithm is bounded by the integral of the decreasing function $\log(1+e^{-\beta x})$ on the positive half-line, giving $\pi^2/(12\beta)$. Minimization for $h>0$ gives
$$
 \boxed{d_h\le \exp\!\big(\pi\sqrt{2rh}\big).}
$$
The same inequality holds for the split cohomology by [the harmonic comparison](HODGE.md). For any fixed positive $K$ and $h\le Kr^2$, the logarithm of $1+d_h$ divided by $r^2$ tends uniformly to zero as $r\to\infty$. This excludes entropy of order rank squared in this regime without assuming an absence of cancellations in an index. It makes no assertion about the full sixteenth-BPS sector.
