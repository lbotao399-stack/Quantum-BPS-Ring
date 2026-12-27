# Polynomial restriction of the physical classes

[Short contours](README.md) · [Formal argument](../../so_sp_product_map_20261221/LOCALIZATION.md#a-global-restriction-and-its-support) · [Dressing and differentiation](https://arxiv.org/abs/2612.11948)

At fixed coupling take the cohomology of $Q=Q^4_-$ on local operators, in the sector to which the discriminant dressing and exactness results (3.10) and (3.44) of Kibe, van Leuven and Mathieson apply. Use their reconstruction of the Cartan jets (3.13)–(3.21) including the protected scalar identification. Include their assumptions on the state space and Ward identities. For even orthogonal groups restrict to the trace sector and use independent sign reversals. Denote by $\Delta_X$ the discriminant for a scalar polarization $X$. Include the extra nonzero-eigenvalue condition for a signed plane.

**Every such physical class has a unique polynomial restriction, and all its weighted contours restrict to the normalized free Cartan contours.** This is a statement about the algebra and its operations. Substituting diagonal fields in an arbitrary interacting representative need not give the answer.

## Removing the poles

For a class $F$ choose a dressing $\Delta_X^k\circ F=G$ with $G$ marked. Send $F$ to the diagonal polynomial of $G$ divided by the corresponding power of the diagonal discriminant. Two choices agree after cross multiplication by (3.44). The same calculation with products and sums gives an algebra map. Choose a second independent polarization $Y$. Cross multiplication now compares the two maps **in different scalar directions**, again by (3.44). In particular for suitable polynomials $P_X,P_Y$ and exponents $k,l$,
$$
 \Delta_Y^l P_X=\Delta_X^k P_Y
$$
in the diagonal polynomial algebra. Here the discriminants in the equation are their diagonal values. Use independent Cartan coordinates after imposing tracelessness or the signed pairing. In each exterior monomial of the odd jets, the two denominators lie in disjoint polynomial variables. They have no common irreducible factor. Hence $\Delta_X^k$ divides every coefficient of $P_X$. Cancelling gives an ordinary polynomial. Only finitely many jet variables occur in a fixed calculation. Weyl invariance follows by uniqueness.

The kernel consists exactly of the classes killed by some power of $\Delta_X$ for **each** scalar direction. For the converse implication from a zero polynomial, (3.16)–(3.21) express the marked dressing itself as that polynomial in the reconstructed variables after inverting the discriminant. It vanishes there, so some further power kills it before localization. A power may depend on the class and the direction. The reconstructed variables also generate the localized Weyl invariants by averaging their expressions. In the signed cases, on the full scalar base a possible extra class is therefore supported where one eigenvalue triple vanishes or two triples agree up to an overall sign. Indeed a product of root linear forms in the three polarization parameters vanishes identically only if at least one root vanishes for all three scalars. For $SU(N)$ the condition is coincidence of two triples.

## Restricting the operations

Use the [contour result](README.md) with its physical assumptions. On marked expressions, restriction intertwines the normalized contour $\nu_\tau D_{A,p}$ with the free operation. On diagonal letters this uses the invariant Cartan pairing. For instance, the derivative with respect to a signed plane differentiates **both** eigenvalues and its contraction uses the inverse of the defining trace form on that plane.

For marked $A$ apply its contour to $\Delta_X^k\circ F=G$. After restriction, the product rule and the known answer on the marked factors give the same formula as acting on the polynomial of $F$, multiplied by $\Delta_X^k$. Cancel this non-zero-divisor. The same calculation treats ordinary translations and Poincaré operations. For arbitrary $A$ and marked $F$ use graded exchange (3.33) including its Taylor derivatives. Every resulting term is a marked operation on $A$ and has just been determined. Finally repeat the product-rule argument at the origin with this arbitrary $A$. This proves the assertion without multiplying two localized contour kernels. In particular the kernel is preserved by every contour from either insertion. Neither equality of the full algebra with its diagonal quotient nor vanishing of the kernel follows.
