# Two zero conditions at a cancelled pole

[Macdonald identity](README.md) · [Vanishing at virtual rank](HOOK.md) · [Pole calculation](POLES.md)

Use the odd orthogonal boundary parameters $(-1,t,\sqrt q,-\sqrt q)$ and the single external entry one. Denote the resulting integral of $P_\lambda[X+1]$ by $B_\lambda(T)$, where $X$ is the alphabet in the virtual integral and $T=t^N$ at rank $N$. The key assertion is
$$
 B_\lambda(t^i q^{-j/2})=0
 \quad\text{for}\quad i,j\ge0,\quad \lambda_{2i+2}>j .
 \tag{6}
$$
It holds for arbitrary partitions. The method of taking limits on two hypersurfaces is related to [Rains, lemma 5.16](https://arxiv.org/abs/1408.0305). Here the two conditions also cover half-integral powers of $q$ and inputs shifted by dual entries. The [pole bound](POLES.md) shows that the left side is regular.

## Which specializations give a zero?

Apply the parameter change (5) there. The table gives the new rank variable $T'$ and all external entries **after** including the original one. The selected parameters label positions, kept independent until evaluation. Dual entries contribute $-(1-q^k)y^k/(1-t^k)$ to $p_k$.

| $j$ | Selected parameters | $T'$ at the point | Ordinary entries | Dual entries |
|---|---|---|---|---|
| $2m$ | none | $t^i q^{-m}$ | $1$ | none |
| $2m$ | all four | $t^{i-1}q^{-(m-1)}$ | $-1,q^{-1/2},-q^{-1/2}$ | $q^{-1/2},-q^{-1/2}$ |
| $2m+1$ | $t,\sqrt q$ | $t^i q^{-m}$ | $q^{-1/2}$ | $q^{-1/2}$ |
| $2m+1$ | $-1,-\sqrt q$ | $t^{i-1}q^{-m}$ | $1,-1,-q^{-1/2}$ | $-q^{-1/2}$ |

For example a selected $\sqrt q$ contributes
$$
 \frac{q^{k/2}-t^kq^{-k/2}}{1-t^k}
 =q^{-k/2}\left(1-\frac{1-q^k}{1-t^k}\right) .
$$
The parameter $t$ removes the fixed entry and $-1$ adds the ordinary entry $-1$. Use only rows with nonnegative integers in $T'=t^{i'}q^{-m'}$. If there are $a$ ordinary and $b$ dual entries then each usable row gives
$$
 2i'+a=2i+1,\qquad 2m'+b=j .
$$
Thus the [virtual-rank zero](HOOK.md) applies to the transformed integral at generic transformed boundary parameters with the external entries **held fixed at their tabulated values**.

## Why the zero survives cancellation

Temporarily vary $T,t_0,t_1,t_2,t_3$ independently near the point. Let $F$ be the original integral with its fixed entry one, multiplied by the common denominator $D_\lambda$ of [the pole calculation](POLES.md). This is regular. With the original boundary parameters fixed the denominator there is
$$
 D_\lambda=\prod_{(r,c)\in\lambda}(1-T^2 q^c t^{-r}).
$$
If $i=0$ or $j=0$ there is no zero of $D_\lambda$. The first usable row of the appropriate parity gives $F=0$ at the point, proving (6).

Now let $i,j\ge1$. The box $(2i,j)$ lies in $\lambda$, and only its factor vanishes. To prove (6) we need $F$ to vanish to **second order in $T$** along the line of fixed boundary parameters.

For each of the two usable rows, transform $F$ and freeze the external shift at the values in that row, leaving the transformed parameters variable. Call the resulting cleared function $F_S$ for the selected subset $S$. Then

1. $F_S$ vanishes on the hypersurface where $T'$ is fixed to the tabulated value. The changed variables are invertible, the common denominator is invariant, and the generic-parameter vanishing extends to the entire hypersurface as a regular identity.
2. $F-F_S$ vanishes through first order at the point. Indeed apply the inverse parameter change. In the original variables only the external shift differs, by a shift zero at the point. Expand the difference of inputs in $P_\mu$ with $\mu\subseteq\lambda$. Each coefficient vanishes there. Each such polynomial integrated and multiplied by $D_\lambda$ **also** vanishes there, since all even-row poles were already cancelled on that span. Thus every term is a product of two regular functions vanishing there.

In particular $F$ vanishes at the point and its differential is a multiple of
$$
 \frac{dT}{T}+\sum_{\substack{r\in S\\\text{selected parameters}}}\frac{dt_r}{t_r}.
$$
For even $j$ the two subsets are empty and full. For odd $j$ they are disjoint complementary pairs. Either way the two displayed covectors are independent. The differential must vanish. Dividing by the single zero of $D_\lambda$ on the fixed-parameter line proves (6). This argument does not commute singular specializations.

## Paired rows

For $\lambda=\nu^2=(\nu_1,\nu_1,\nu_2,\nu_2,\ldots)$ the polynomial (4) has degree $|\nu|$ in $T^2$. The function $B_{\nu^2}$ is even and bounded at infinity. Multiplying it by (4) gives a polynomial in $T^2$ of degree at most $|\nu|$. Equation (6) gives exactly $|\nu|$ distinct prescribed roots, none shared with (4) for generic $q,t$. Its constant term determines it, including when this term is zero. Hence
$$
 B_{\nu^2}(T)=B_{\nu^2}(0)
 \prod_{i=1}^{\ell(\nu)}\prod_{j=0}^{\nu_i-1}
 \frac{1-T^2t^{2-2i}q^j}{1-T^2t^{1-2i}q^{j+1}} .
 \tag{7}
$$
This proves the [partitionwise prediction](../MACDONALD_TEST.md).
