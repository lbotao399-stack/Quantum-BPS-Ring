# Schur states in conformal matter theories

[Duality tests](../README.md) · [Electric question](../MATTER_ALGEBRA_TEST.md) · [Magnetic question](MAGNETIC_TEST.md) · [Four-dimensional assumptions](FIXTURE.md) · [Reproduction](CHECKS.md)

Consider the Schur algebra of four-dimensional $\mathcal N=2$ superconformal gauge theory. Count all states, including descendants, with their actual statistics. For $SU(N)$ with $2N$ full fundamental flavours, $N\ge3$, the relative cohomology has only ghost number zero. Meson currents and the baryons of both charges strongly generate, so normal products and derivatives suffice. For $USp(2r)$ with $2r+2$ full fundamental flavours, $r\ge2$, it is the simple affine $\mathfrak{so}(4r+4)$ algebra at level $-2r$. Both answers are purely even. [Proof by localization and global pairing](OPEN.md).

## Two weak frames

At three colours the other presentation couples the exceptional $E_6$ matter algebra at level $-3$ to a full gauge doublet. Its relative algebra after gauging is **isomorphic at every weight** to the electric one, including all products. This resolves the completeness test of [Beem et al., Appendix A.1](https://arxiv.org/abs/1408.6522) for the two relative complexes. [The argument](MAGNETIC.md) derives the null fields in the exceptional vacuum and uses [a uniqueness theorem](UNIQUENESS.md). No equality of characters is assumed.

At Schur weight two the full complexes at ghost numbers $-1,0,1$ give

| Frame | Cochains | Two ranks | Surviving states |
|---|---|---|---:|
| Electric | $36\to739\to36$ | $36,36$ | 667 |
| Magnetic | $4\to675\to4$ | $4,4$ | 667 |

[The two acyclic charged sectors](WEIGHT_TWO.md) account for half the magnetic incoming states. The correction here is the first gauging differential. The [Schur double contraction](../voa/HODGE.md) removes no additional states from the electric split. Under [the interacting hypotheses](FIXTURE.md) no further perturbative or nonperturbative change in these Schur multiplicities is needed.

## The unitary decomposition

Use $L_k(\mathfrak g,\lambda)$ for the simple positive-energy affine module with finite highest weight $\lambda$ at level $k$, $\omega_N$ for the middle fundamental weight of $\mathfrak{sl}_{2N}$, and $\mathcal F_{Nn}$ for a trace-current Fock module of charge $Nn$ at level $-2N^2$. The full relative algebra as a module over these commuting currents is
$$
 \boxed{\displaystyle
 \bigoplus_{\substack{a,b\ge0\\\text{baryon labels}}}
 L_{-N}(\mathfrak{sl}_{2N},(a+b)\omega_N)\otimes\mathcal F_{N(a-b)} .
 }
$$
Each top occurs once, at weight $N(a+b)/2+ab$. In particular a new **neutral affine primary** occurs at weight $N+1$. It is a differentiated baryon product, not an additional strong generator.

* [The bound](BOUNDS.md) uses the traceless quadratic relation, the first possible pole of either baryon, and two successive lowerings.
* [The construction](TOWER.md) divides a sum of ordered baryon products by point differences and removes the trace oscillators. [The pairing](PAIRING.md) proves all resulting states are nonzero and the modules are simple.
* With that choice of primary and the unscaled determinant fields, [the exact two-point magnitude](EXACT.md) is
$$
 K_{a,b}=\binom{a+b}{a}
       \prod_{j=0}^{N-1}\frac{(a+b+j)!}{j!}.
$$

## The ungauged sector

For the $R_{0,N}$ matter sector the [current and doublet data](MAGNETIC.md#general-gauging-lemma) suffice for the same gauging result. [Undoing the gauging](INVERSE.md) gives one affine primary at each $m(N-1)/2$ of type $(m\omega_N,m)$ for $m=0,1,\ldots$, with the last label twice the gauge spin. There is no additional primary. At $N=3$ this is the branching of the specified simple affine $E_6$ algebra. For $N>3$ the application uses [independent physical data](FIXTURE.md#the-matter-sector-before-gauging). [Three character calculations](CHECKS.md#reconstructing-the-fixture) test the formula, with the two independent comparisons at $N=3$ extending through weight 30.

Compare [the orthogonal vector theory](../../quantum_fortuity_20261224/tower/README.md), which has odd states, and [the adjoint theory](../voa/README.md), where the surviving operators form a vertex superalgebra.
