# Zeros at virtual rank

[Macdonald identity](README.md) · [Pole cancellation](POLES.md) · [Meeting two zero conditions](ZEROS.md)

We use the virtual Koornwinder integral $I_K$ of [Rains, *BCₙ-symmetric polynomials*](https://arxiv.org/abs/math/0112035v4), definition 6. It is normalized by $I_K(1)=1$. Write $T$ for virtual rank, corresponding to $t^N$ at rank $N$, and $t_0,t_1,t_2,t_3$ for the four boundary parameters. Hold $q,t$ algebraically independent throughout. Specialize parameters at the end.

## A vanishing criterion

An ordinary alphabet entry $z$ contributes $z^k$ to the power sum $p_k$. A dual entry $y$ contributes
$$
 -\frac{1-q^k}{1-t^k}y^k .
$$
These rules specify the notation $P_\lambda[X+A]$ for adding a fixed alphabet $A$ to the power sums of $X$. Here $P_\lambda$ is the monic Macdonald symmetric function with parameters $q,t$.

Suppose $A$ consists of $a$ ordinary and $b$ dual entries. For integers $i,m\ge0$ and **generic** boundary parameters,
$$
 I_K(P_\lambda[X+A];q,t,t^i q^{-m};t_0,t_1,t_2,t_3)=0
 \qquad\text{if}\qquad \lambda_{2i+a+1}>2m+b .
 \tag{1}
$$
The zero persists on clearing the common denominator in [the pole calculation](POLES.md). The value without clearing it requires care at singular parameters.

For a finite alphabet of $r$ ordinary and $s$ dual entries, $P_\lambda$ vanishes if $\lambda_{r+1}>s$. Indeed, addition of each ordinary entry adds a horizontal strip in the branching formula. Addition of a dual entry adds a vertical strip by the Macdonald involution, formula (6.16) of Rains, evaluated at the negative of that entry. Thus the ordinary part has at most $r$ rows and each of the following $s$ steps adds at most one box to any row.

## Proof from interpolation

Use the lifted interpolation polynomials $\widetilde P^*_\mu$ of Rains with interpolation parameter $t_0$. These are monic and triangular for inclusion in the Macdonald basis by theorem 6.16. Expand $P_\lambda[X+A]$ in that basis. Only $\mu\subseteq\lambda$ enter by the skew branching rule. In the integral of $\widetilde P^*_\mu$, formula (7.28), the numerator contains
$$
 (T;q,t)_\mu=\prod_{(r,c)\in\mu}(1-Tq^{c-1}t^{1-r}).
$$
For $T=t^i q^{-m}$ this vanishes if $\mu_{i+1}>m$. We prove that every coefficient with $\mu_{i+1}\le m$ in the interpolation expansion is already zero.

At such a partition take the interpolation node $\langle\mu\rangle_{q,t,T;t_0}$ of (6.6). Split off the first $i$ rows, padding by zeros where needed. This node is the union of the following alphabets.

* For each $1\le r\le i$ there are the two ordinary entries $t_0 T t^{-r}q^{\mu_r}$ and its inverse.
* The remaining node is $\langle(\mu_{i+1},\mu_{i+2},\ldots)\rangle_{q,t,q^{-m};t_0}$.

This splitting follows directly from the two geometric series in (6.6). By lemma 6.4, equation (6.19), the remaining node is obtained by applying the rescaled Macdonald involution (6.17) to a node for the **transposed tail** with parameters $t,q,q^m,-\sqrt{qt}/t_0$. As the tail has width at most $m$, the latter is an ordinary node on $m$ reciprocal pairs. On its $k$th power sum the involution acts by
$$
 (-1)^{k-1}(t/q)^{k/2}\frac{1-q^k}{1-t^k}.
$$
It converts these $2m$ entries into dual entries with each argument multiplied by $-\sqrt{t/q}$. The empty cases use the empty alphabet.

Consequently the input vanishes at every node with $\mu_{i+1}\le m$ by the finite-alphabet argument. By (6.8) only contained interpolation shapes survive at that node. They obey the same bound on their width below row $i$. The diagonal (6.9) is nonzero for generic $t_0$, so induction on $|\mu|$ gives the asserted coefficient vanishing. Combining it with the numerator zero on the other shapes proves (1).

All these steps use finite-dimensional triangular systems for a fixed input. In particular (1) is an identity in the four boundary parameters after clearing denominators. It does not assume a convergent integral at nonintegral rank.
