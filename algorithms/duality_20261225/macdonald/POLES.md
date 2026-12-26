# The odd orthogonal measure has no even-row poles

[Macdonald identity](README.md) · [Virtual rank](HOOK.md) · [The zeros](ZEROS.md)

Use $X$ for the power sums in the virtual integral. At $T=t^N$ they are evaluated on the $N$ reciprocal pairs. For a partition $\lambda$ and fixed alphabet $A$ consider the integral
$$
 I_K(P_\lambda[X+A];q,t,T;t_0,t_1,t_2,t_3).
$$
In the orthogonal case of interest $A$ consists of the single entry $1$. We will also need general shifts of the power sums regular at the parameters being used.

## Common denominator

Set
$$
 D_\lambda=\left(T^2 t_0t_1t_2t_3/t^2;q,t\right)_\lambda,\qquad
 (z;q,t)_\lambda=\prod_{(r,c)\in\lambda}(1-zq^{c-1}t^{1-r}).
$$
Multiplication by $D_\lambda$ makes the integral regular locally at every nonzero $T,t_0,t_1,t_2,t_3$ for generic $q,t$. The assertion applies to every input in the span of $P_\mu$ for $\mu\subseteq\lambda$.

Indeed, the inclusion triangularity in [Rains](https://arxiv.org/abs/math/0112035v4), theorem 6.16, holds also for the inverse change of basis, which is unitriangular. By corollary 6.3 its entries have no poles there. See also the argument preceding lemma 5.15 of [Rains, *Multivariate quadratic transformations and the interpolation kernel*](https://arxiv.org/abs/1408.0305). Translations of the power sums preserve this span by skew branching. By proposition 7.9 the integral of $\widetilde P_\mu^*$ is, up to a nonzero constant in $q,t$ and a Laurent monomial in the parameters,
$$
 \frac{(T,Tt_0t_1/t,Tt_0t_2/t,Tt_0t_3/t;q,t)_\mu}
      {(T^2t_0t_1t_2t_3/t^2;q,t)_\mu} .
 \tag{2}
$$
Here several arguments denote a product. This proves the assertion. At $T=0$ regularity of the integral itself follows from theorem 7.17, and at $T=\infty$ from inversion (7.22) and the same theorem. These two endpoint assertions use fixed shifts.

## Cancellation

At the boundary parameters
$$
 (t_0,t_1,t_2,t_3)=(-1,t,\sqrt q,-\sqrt q)
 \tag{3}
$$
the factors in (2) for a box $(r,c)$ are
$$
 \frac{(1-T^2q^{2c-2}t^{2-2r})(1-T^2q^{2c-1}t^{-2r})}
      {1-T^2q^c t^{-r}} .
$$
For a denominator box $(2i,2m)$ the first numerator at $(i+1,m+1)$ cancels it. For $(2i,2m+1)$ the second at $(i,m+1)$ cancels it. Both cancelling boxes belong to $\mu$ by inclusion of their northwest rectangles. The assignments are injective in their respective numerator products. This proves regularity at every even-row pole **for the entire input span**, including derivatives of the translated input. Only
$$
 \prod_{\substack{(r,c)\in\lambda\\r\ {\rm odd}}}(1-T^2q^c t^{-r})
 \tag{4}
$$
is needed as a denominator at (3).

## Parity and change of parameters

For an even subset $S$ of the four parameter positions, change the selected parameters by $t_j\mapsto t/t_j$ and set
$$
 T'=T\prod_{j\in S}t_j\,/\,t^{|S|/2}.
$$
The product in $D_\lambda$ is unchanged. By (7.24) of Rains, or (3.1.11) in [Rains and Warnaar](https://arxiv.org/abs/1506.02755v3), the same integral in the new parameters has its input shifted by adding to $p_k$
$$
 \sum_{\substack{j\in S\\\text{selected parameters}}}
 \frac{t_j^k-(t/t_j)^k}{1-t^k}.
 \tag{5}
$$
The four-parameter version is the composition of the two disjoint pair changes.

At (3) select the first pair $(-1,t)$. Then $T'=-T$, and after including the fixed entry one the total added power sum becomes $(-1)^k$. Negating all four new parameters recovers the old set up to permutation and replaces the integration alphabet by its negative by (7.23). Thus the odd orthogonal integral of $P_\lambda[X+1]$ at $-T$ is $(-1)^{|\lambda|}$ times its value at $T$. For paired rows the answer is rational in $T^2$, with denominator dividing (4) and no pole at infinity.

It remains to prove the numerator zeros. At many of the required points the cancelled denominator also vanishes. The [two parameter changes](ZEROS.md) below handle precisely that issue.
