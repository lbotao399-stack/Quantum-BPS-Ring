# A uniqueness criterion for the Schur trace

[Line theorem](README.md) · [Existence and cyclicity](TRACE.md) · [Checks](CHECKS.md)

Let $eHe$ be the spherical algebra of the [preceding calculation](TRACE.md). Let $Y^\xi$ denote a Bernstein translation, given by the Hecke word of the translation for dominant $\xi\in\Lambda^d$ and by a quotient of two such commuting elements in general. Consider
$$
 eX^\lambda T_w Y^\xi e,\qquad
 \lambda\in\Lambda,\quad w\in W_0,\quad \xi\in\Lambda^d .
 \tag{8}
$$
The finite Hecke element $T_w$ uses any reduced expression. All statements below are over characteristic zero. Use Laurent series in $q$ and power series in $\kappa-1$, with $u=\kappa^2$ held independent of $q$. The coefficient field for the Laurent series can be $\mathbb C$.

**Claim.** At most one cyclic functional with value one on $e$ is regular in $\kappa-1$ on (8) and has a uniform lower bound on the $q$-powers there at each Taylor order. The lower bound may depend on the Taylor order. The normalized Schur integral (3) satisfies the condition with bound zero. It follows that
$$
 \frac{\int\Delta_\Phi\,[0]A}{\int\Delta_\Phi}
 =
 \frac{\int\Delta_{\Phi^\vee}\,[0]\delta(A)}{\int\Delta_{\Phi^\vee}},
 \qquad A\in eHe ,
 \tag{9}
$$
where $\delta$ is the duality antiisomorphism. Each integral uses its own compact torus.

## The spanning set and the bound

We use [Stokman](https://arxiv.org/abs/1111.6112v2), theorems 3.1, 4.5, corollary 4.6 and theorems 4.7–4.8. The double affine Hecke algebra has the Poincaré–Birkhoff–Witt decomposition. For the order in (8), move the characters to the left by the affine cross relations and the finite Hecke elements to the left of the Bernstein translations by the finite cross relations. The divided differences there are Laurent polynomials. The rules involve no division by $\kappa-1$, and the symmetrizing denominator at $\kappa=1$ is $|W_0|$. Thus the spanning assertion holds over the local coefficient ring as well. Independence for the unsymmetrized monomials in this order follows at specialization from the group basis and hence over the power series ring by removing the least Taylor power of a relation. Equivalently the Hecke words give a flat deformation of the crossed product, and multiplication by $e$ on both sides is an idempotent linear projection commuting with specialization.

For (8) expand the basic representation. Each $X^\lambda$ has only finite Weyl operators on its left, so no $q$-power arises by translating this monomial. Every coefficient from a Hecke factor is a rational function of some $q^k z^\alpha$ regular at zero and infinity in that argument, with a possible pole only at one. The same holds for inverse generators. The group terms act by permuting roots and shifting the integer $k$. Thus at a generic torus point the zero coefficient has no negative $q$-powers. The only possible denominators left at $q=0$ are finite-wall factors. They cancel by the [zero-shift regularity](TRACE.md#two-divisor-conditions) before expansion. More explicitly, clear the nonzero-level denominators as $1-q^{|k|}z^{\pm\alpha}$, then cancel the finite factors in the Laurent polynomial ring. Its numerator is regular at $q=0$. This proves that each Taylor coefficient in $q$ is a Laurent polynomial in the torus characters with coefficients regular at $\kappa=1$.

For the measure, pull out its $q=0$ value
$$
 \prod_{\alpha\in\Phi}\frac{1-z^\alpha}{1-u z^\alpha}.
$$
The remaining power series at fixed $u$ has Laurent polynomial coefficients in $z,u$ and starts with one. Every integral coefficient is rational in $\kappa$. Indeed, expanding the displayed denominator gives a generating function for nonnegative integer root multiplicities of fixed total weight, graded by the number of roots. This is rational by the rational polyhedron generating function theorem, or by homogenizing that weight equation and extracting degree one in the homogenizing variable. There is no pole as $u$ tends to one from below, since on the circle
$$
 \frac{|1-Z|^2}{|1-uZ|^2}
 =\frac{|1-Z|^2}{(1-u)^2+u|1-Z|^2}\le\frac1u .
$$
The constant coefficient of the vacuum integral tends to one by dominated convergence. Dividing by it and then by the remaining unit power series proves the uniform bound for (3). This argument takes Taylor coefficients of rational functions. It never differentiates a pinching contour.

## The specialization at $\kappa=1$

Let $K=\mathbb C((q))$ be the Laurent series field and let $\mathcal A$ be the quantum torus over $K$ with basis $X^\lambda U_\mu$ and multiplication determined by
$$
 U_\mu X^\lambda=q^{\langle\lambda,\mu\rangle}X^\lambda U_\mu .
$$
Here $\langle\lambda,\mu\rangle$ is character–cocharacter evaluation. At $\kappa=1$ we have $Y^\xi=U_{-\xi}$ and the algebra is the crossed product $\mathcal A\rtimes W_0$. The finite idempotent specializes to the ordinary average $e_0$.

First, $e_0$ generates the unit ideal. The quantum torus is simple. In a nonzero ideal take an element of shortest monomial support and shift its support to contain the identity. Subtracting any monomial conjugate kills the constant term, so the element is central. The nondegenerate lattice pairing and the indeterminate $q$ force it to be scalar. In the crossed product choose a nonzero element of an ideal of shortest Weyl support. Arrange that the identity coefficient is one by a group shift and a finite sum of left and right multiplications in the simple torus. Commuting with any torus element now decreases the support, hence gives zero. A component $f_w w$ with $w\ne1$ would satisfy
$$
 X^\lambda f_w=f_w X^{w\lambda}
$$
for every $\lambda$. A finite nonempty monomial support cannot be invariant under translation by $\lambda-w\lambda\ne0$. This proves simplicity.

Consequently there are finite crossed-product elements $a_i,b_i$ with $1=\sum_{\text{finite decomposition }i} a_i e_0 b_i$. Given a trace $L$ on the corner define
$$
 \widehat L(h)=\sum_{\text{finite decomposition }i} L(e_0 b_i h a_i e_0).
$$
Inserting the decomposition between two arguments and using cyclicity in the corner shows that this is a trace. For $h=e_0he_0$ it restricts to $L$ by moving $e_0 b_i e_0$ to the right. If $L$ is uniformly bounded below in $q$-order on the specialization of (8), then for some constant $c$
$$
 \operatorname{ord}_q\widehat L(X^\lambda U_\mu w)
 \ \ge\ -c(1+\|\lambda\|+\|\mu\|).
 \tag{10}
$$
Here the order of a nonzero series is its smallest exponent, the order of zero is infinite, and any fixed lattice norms suffice. Indeed, reordering against each of the finitely many fixed monomials of $a_i,b_i$ costs at most a linear power. A Weyl element moved to the right preserves the order of characters and shifts, and is absorbed by $e_0$.

Suppose $w\ne1$. Choose $\gamma\in\Lambda,\ \eta\in\Lambda^d$ with $\langle\gamma-w\gamma,\eta\rangle>0$. For any positive integer $k$ conjugation by $X^{k\gamma}U_{k\eta}$ gives
$$
 \begin{aligned}
 \widehat L(X^\lambda U_\mu w)
 &=
 q^{k^2\langle\gamma-w\gamma,\eta\rangle+
 k(\langle\lambda,\eta\rangle-\langle w\gamma,\mu\rangle)}
 \widehat L\left(
 X^{\lambda+k(\gamma-w\gamma)}
 U_{\mu+k(\eta-w\eta)}w\right).
 \end{aligned}
 \tag{11}
$$
The right hand side has order tending to infinity by (10). Hence the left side vanishes. For $w=1$ the same formula with one of $\gamma,\eta$ zero forces vanishing unless $\lambda=\mu=0$. Only the coefficient of the identity remains. A bounded trace on the corner is therefore determined by its value on $e_0$.

## Lifting the uniqueness and exchanging the groups

Subtract two normalized traces. If there is a first nonzero Taylor order in $\kappa-1$ on (8), its coefficient descends to a trace on the specialized corner. Indeed, the difference vanishes at all lower orders, so both a change of lift and any positive-order change of multiplication disappear. This trace satisfies (10) after extension and vanishes on $e_0$, contradicting (11). This proves the claim.

The duality antiisomorphism fixes $q,\kappa$ and the finite simple generators. It sends $e$ to the dual idempotent and takes (8) to
$$
 e^d X^{-\xi} T_{w^{-1}}Y^{-\lambda} e^d
$$
in the dual algebra. In particular it preserves the uniform bound, with no reordering phase. Pull back the normalized trace from the dual side and apply uniqueness. This proves (9) formally. At each $q$-degree the difference is a rational function of $\kappa$ with zero Taylor series at one. It is identically zero. The products defining the integrals converge for $0<|q|<|u|<1$ on the compact torus after the indicated wall cancellations. Thus the identity holds there wherever the normalized expressions are regular, and meromorphically elsewhere by continuation.
