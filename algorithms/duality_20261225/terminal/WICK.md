# Diagonal restriction by opposite-root contractions

[Problem](../WICK_TEST.md) · [Terminal theorem](README.md) · [Pfaffian identities](PENCIL.md) · [Tests](CHECKS.md)

Let $\mathfrak g$ be a complex reductive gauge algebra with invariant nondegenerate form $\kappa$ and Cartan subalgebra $\mathfrak h$. Work on invariants of the connected group. The result below uses only the split and the antisymmetric ordered pair on first and second jets. No statement about products on higher jets is required.

## All equations ending at left weight zero

In the [divided jet convention](../../su3_primary_20261220/CHANNEL.md#complete-cochains) each letter contributes its total Taylor degree minus one to $e=2J_L$, twice the left spin weight. The terminal inputs have $e=0$. The three even first jets are $X=x_1,Y=x_2,Z=x_3$. The odd first jets are $L=\lambda_+, M=\lambda_-$. Here even and odd refer to statistics. All five are closed. A predecessor has precisely one second jet. On the $n+1$ active letters of $Q_n$ there are at most $n+2$ scalar slots. The rule requires $3n$, excluding $n\ge2$.

A split involving $L$ or $M$ gives just its graded commutator with another first jet, including the odd squares. The positive pair cannot act on the same primitive. We may therefore use these matrix commutations inside invariant equations. In the ring of polynomial coordinates on the five copies of the Lie algebra, take the quotient by the individual components of these commutators. Taking invariants commutes with this quotient by reductivity. In particular any invariant in their ideal comes from an invariant predecessor by averaging the primitive. We have **not** imposed commutation of the scalars.

For the second jet splitting to $[Y,Z]$ write its invariant coefficient as an equivariant polynomial $A$ with values in $\mathfrak g$, using $\kappa$. It can include every spectator. Put the jet first, pairing it with $A$. Use cyclic rotations of the three scalar labels for the other two equations. They are
$$
 \kappa([Y,Z],A)+\hbar\,\mathrm{contr}_{L,M}(D_X A)=0 .                \tag{1}
$$
Here $D_X$ differentiates only in the indicated scalar and the contraction applies the two-colour tensor of the ordered pair to the two free slots. To specify it without a choice of basis, on two linear colour probes $U,V$ the tensor is a fixed multiple of
$$
 \kappa([U,L],[V,M])-\kappa([U,M],[V,L]).
$$
The relative minus sign and odd parity make this symmetric in $U,V$. This is the [two orderings of the pair](../../n4_d2_20261219/WARD.md#the-ordered-integral), with no contractions on spectator dots. In the native orthogonal calculation the coefficient on the root sum below is $4$ by the [completeness calculation](../../orthogonal_descent_20261219/FIRST.md#a-trace-identity-from-root-derivatives). Replacing the twice-skew projector by the defining-trace inverse divides it by two. We leave the given coefficient in the tensor throughout.

These equations form an ideal on invariants. For a multiplier $B$ the extra term from $D_X B$ contains the infinitesimal change of $B$ under a shift in $X$ by a commutator with a gaugino. This vanishes modulo the exact exchanges. Indeed the gradient of $B$ is equivariant, so its bracket with the gaugino is the derivative of the gradient along the simultaneous colour rotation. Every varied entry is a zero graded commutator in the exchange quotient. Equivalently each new pair tensor contains a gaugino bracket at the differentiated factor. The exchange ideal itself is preserved in (1) after contraction. The derivative of an exchange containing $X$ gives the composition of the contracted colour endomorphism with a gaugino bracket. Modulo exchanges the two odd adjoint actions square to zero and anticommute, so this triple action vanishes. These assertions can also be used by keeping all exchange equations until the last step.

## The finite formula

Take $X,Y,Z,L,M$ on the Cartan with $X$ regular. Initially retain denominators in $\alpha(X)$ for each root $\alpha$. Choose opposite root vectors $E_\alpha,E_{-\alpha}$ dual for the supplied $\kappa$. For a scalar label $T$ write $D_{T,\alpha}$ for its directional derivative along $E_\alpha$ before diagonal evaluation. At diagonal $L,M$ the second term of (1) is
$$
 \sum_{\substack{\alpha\in\Phi\\\mathrm{roots}}}
 b_\alpha\,\kappa(E_\alpha,D_{X,-\alpha}A),\qquad
 b_\alpha=\hbar\,c\,\alpha(L)\alpha(M).
$$
Here $\Phi$ is the full root set and $c$ is the coefficient fixed above in the chosen form. This follows by bracketing each probe with the diagonal odd letters. The two terms agree since their order of the odd coefficients is opposite. Cartan directions give zero. Put $u_\alpha=b_\alpha/\alpha(X)$, so $u_{-\alpha}=-u_\alpha$.

For any invariant polynomial $F$ define
$$
 \boxed{\displaystyle
 \mathcal R(F)=
 \left.
 \exp\!\left(-\sum_{\substack{\alpha\in\Phi\\\mathrm{roots}}}
 u_\alpha D_{Y,\alpha}D_{Z,-\alpha}\right)F
 \right|_{\mathfrak h}.}                                             \tag{2}
$$
The exponential terminates. Each contraction removes a $Y,Z$ pair, contributes two odd letters and carries one inverse scalar degree. This is the required change of each slot count. Only linearly independent root lists contribute, since a dependence kills the exterior product of the $\alpha(L)$. In particular the degree in $\hbar$ is bounded by the semisimple rank. The same evaluation can be made on tensor-valued polynomials componentwise.

Wick expansion of (2) gives, with $Y^\alpha=\kappa(E_{-\alpha},Y)$ and likewise for $Z^\alpha$,
$$
 \mathcal R(Y^\alpha F)=-u_\alpha\mathcal R(D_{Z,-\alpha}F),\qquad
 \mathcal R(Z^\alpha F)= u_\alpha\mathcal R(D_{Y,-\alpha}F).            \tag{3}
$$
These identities prove vanishing on the exchange equations. For example a root component of $[Y,L]$ has the additional factor $\alpha(L)$, killing $u_\alpha$. They also prove (1) for cyclic labels $Y,Z$ in the differentiated slot. The equation with $[Z,X]$ has root coefficient $-\alpha(X)Z^\alpha$ and that with $[X,Y]$ has $\alpha(X)Y^\alpha$. The signs in (3) give $-b_\alpha$ in both cases.

## The equation with the gauge-fixed scalar

For (1) itself, using $[E_{-\alpha},X]=\alpha(X)E_{-\alpha}$ and the equivariance of $A$ gives
$$
\begin{aligned}
 b_\alpha D_{X,-\alpha}A
 =u_\alpha\big(&[E_{-\alpha},A]
 -D_Y A([E_{-\alpha},Y])-D_Z A([E_{-\alpha},Z])\big).
\end{aligned}                                                        \tag{4}
$$
The variations of $L,M$ are killed by $u_\alpha$. Equation (4) is at Cartan $X,L,M$ and still arbitrary $Y,Z$. In particular (2) never differentiates $u_\alpha$. Write $Y_0,Z_0$ for the Cartan components. Applying (3) twice gives
$$
\begin{aligned}
\mathcal R(\kappa([Y,Z],A))
={}&-\sum_{\substack{\alpha\in\Phi\\\mathrm{roots}}}
 u_\alpha\kappa([E_\alpha,E_{-\alpha}],\mathcal R(A))\\
&+\sum_{\substack{\alpha\in\Phi\\\mathrm{roots}}}
 u_\alpha\kappa\left(E_\alpha,
 \mathcal R\big((\alpha(Y_0)D_{Y,-\alpha}+
                 \alpha(Z_0)D_{Z,-\alpha})A\big)\right)\\
&-\sum_{\substack{\alpha,\beta\in\Phi\\\mathrm{ordered\ roots}}}
 u_\alpha u_\beta
 \kappa([E_\alpha,E_\beta],\mathcal R(D_{Z,-\alpha}D_{Y,-\beta}A)).
\end{aligned}                                                        \tag{5}
$$
The first two lines cancel the bracket and Cartan terms of (4). In the remaining two derivatives of (4), contract the root component of $Y$ or $Z$ once more. For $\gamma=\alpha+\beta$ a root, use
$$
 \kappa([E_\alpha,E_\beta],E_{-\gamma})
 =\kappa([E_{-\gamma},E_\alpha],E_\beta)
 =-\kappa([E_{-\gamma},E_\beta],E_\alpha).
$$
On the last tensor of (5) the combined coefficient is
$$
 -u_\alpha u_\beta+u_\gamma u_\alpha+u_\gamma u_\beta=0 .                \tag{6}
$$
Indeed $b_\gamma b_\alpha=b_\beta b_\alpha=b_\gamma b_\beta$ by the two exterior factors, and $\gamma(X)=\alpha(X)+\beta(X)$. Opposite roots and terms with a Cartan derivative in the second contraction have a repeated exterior factor. No root-length ratio remains with dual vectors. This proves the equation for short and long roots together.

## Values, products and regularity

In a product of invariants a term with edges joining two factors is zero. At one factor incident to such edges, invariance under the torus requires the sum of the entering root weights to be zero. Internal pairs already sum to zero. Thus the joining edge list is dependent, and its exterior coefficient vanishes. This proves multiplicativity, including odd factors. In a polarized invariant symmetric tensor the two scalar derivatives contracted in (2) are symmetric in their colours, whereas $u_\alpha$ changes sign on reversing a root. Thus (2) sends all such tensors and their products to their **ordinary diagonal values**. For instance in the orthogonal defining trace it sends $S=\operatorname{Tr}(LM)$ to twice the sum of the adjacent odd pairs on the planes. In contrast ordinary diagonal evaluation of a scalar commutator is generally wrong. The contraction on $\operatorname{Tr}(X[Y,Z])$ gives $-\sum_{\alpha\in\Phi\ {\rm roots}} b_\alpha$ in the defining-trace form. This cancels its pair equation.

There are no poles on invariant polynomials, for any reduced root system. Each hyperplane can occur at most once per term. At a generic point on $\alpha(X)=0$, examine the residue, which contains $\alpha(L)\alpha(M)$. In its remaining coefficient set $\alpha(L)=\alpha(M)=0$. The other contractions now commute with the rank-one subalgebra of $\alpha$. Indeed along each root string outside $\{\alpha,-\alpha\}$ the factors $u_\beta$ agree, and the sum of dual pairings of a string with its negative is invariant. Equivalently the contraction on the complement of the centralizer is made from the invariant form and the commuting adjoint actions of $X,L,M$ with $\operatorname{ad}X$ inverted there.

After these contractions and setting all other root coordinates to zero, the remaining polynomial in the two rank-one adjoint parts of $Y,Z$ is invariant under their simultaneous rotations. The other Cartan coordinates are singlets. For two vectors in three dimensions the invariant polynomials are generated by the three mutual inner products. At the two collinear Cartan vectors their opposite-root mixed second derivatives are symmetric in the two root directions, by the product rule. The residue contracts the antisymmetric difference and is zero. This proves removability of every possible pole. In the classical matrix families one can alternatively see polynomiality by reducing to [the spanning words](README.md#the-classical-quotients) and using the two-plane divisibility argument for the odd part.

Consequently (2) gives a regular map from the terminal quotient into Weyl invariants, equal to diagonal evaluation modulo $\hbar$. In particular a term of lowest order in a regular representative of any class killed by a power of $\hbar$ vanishes on the classical Cartan. Nothing in this proof implies injectivity for an exceptional Lie algebra.
