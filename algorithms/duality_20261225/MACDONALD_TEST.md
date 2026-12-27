# Does each paired partition have the same rank factor at both ends?

[Independent letters](GIANT_TEST.md) · [Macdonald integrals](https://arxiv.org/abs/1506.02755v3) · [Flavoured Schur specialization](https://arxiv.org/abs/2611.34487v1)

Set $p=v=0$, with $q,t,u$ independent. Use monic type A Macdonald polynomials $P_\lambda(\,;q,t)$ on the eigenvalues of the defining representation. Average with normalized density
$$
 \prod_{\alpha\in\text{roots}}
 \frac{(z^\alpha;q)_\infty}{(t z^\alpha;q)_\infty}
$$
on the compact torus. For $SO(2N+1)$ include the fixed eigenvalue one in the alphabet. For a partition $\nu$ let $\nu^2$ denote each row repeated twice.

**Prediction.** The average of $P_{\nu^2}$ in the odd orthogonal case equals its infinite-rank limit times
$$
 \prod_{i=1}^{\ell(\nu)}
 \prod_{j=0}^{\nu_i-1}
 \frac{1-t^{2N+2-2i}q^j}{1-t^{2N+1-2i}q^{j+1}} .
$$
This is the rank factor for the symplectic average in theorem 3.5 of [Rains and Warnaar](https://arxiv.org/abs/1506.02755v3). The two limiting values need not agree. The partitionwise prediction is stronger than the required index comparison.

The Hall–Littlewood case follows from the finite moments. Exploratory tests of consecutive ranks for the first $q$ coefficient through $|\nu|=10$ and at $(q,t)=(2,4)$ for small partitions motivated this prediction. They are not blind tests. Seek a proof or a counterexample and check independently at other parameter values. Determine what follows for the three-variable index and its orientifold sums even if only a restricted statement can be proved. The test concerns signed traces only.
