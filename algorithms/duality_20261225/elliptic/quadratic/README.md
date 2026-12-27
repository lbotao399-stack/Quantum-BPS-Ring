# Every power of one scalar and two powers of a second scalar

[Full index](../README.md) · [Linear term](../RESPONSE.md) · [Pieri paths](PATHS.md) · [Transport](TRANSPORT.md) · [Final residues](TERMINAL.md) · [Exact certificate](CERTIFICATE.md)

For the four-dimensional $\mathcal N=4$ index of $B_N=SO(2N+1)$ and $C_N=USp(2N)$,
$$
 \boxed{\displaystyle
 [u^n v^2]\big(I_{B_N}-I_{C_N}\big)\big|_{p=tuv/q}=0
 \qquad(n\ge0,\ N\ge1).}
$$
Both $q,t$ are independent. The index includes the vacuum factor. Together with [the Macdonald result](../../macdonald/README.md) and [the linear result](../RESPONSE.md), this gives agreement for every pair of powers whose minimum is at most two. The symmetry in the three scalar weights allows any of them to play the role of $t$.

## Which two insertions must cancel?

Write $r=q/t$, $c_j=(1-t^j)/(1-q^j)$ and $p_j$ for the defining power sums, including the extra eigenvalue one for $B_N$. The two signs of the adjoint and its second power operation are
$$
 \chi_\pm=\frac{p_1^2\pm p_2}{2},\qquad
 \chi_{\pm,2}=\frac{p_2^2\pm p_4}{2}.
$$
Here the minus sign belongs to $B_N$. In the logarithm of the [index integrand](../README.md#balancing-cancels-the-difference), the extra coefficient of the $j$th adjoint character above the $u=v=0$ measure is $c_jg_j/j$, with
$$
 g_j=u^j+(1-u^j)(1-(u/r)^j)\frac{v^j}{1-(uv/r)^j}.
$$
At $v^2$ the first mode contributes a single adjoint with coefficient $c_1(u/r)(1-u)(1-u/r)$. Its integral already agrees by the linear result. Expand the exponential and divide the difference by $(1-u)(1-u/r)/2$, which is invertible at $u=0$. It remains to compare the insertions
$$
 f_\pm=c_1^2(1-u)(1-u/r)\chi_\pm^2
        +c_2(1+u)(1+u/r)\chi_{\pm,2}.
 \tag{1}
$$
Individually the two terms can violate the identity. For instance the [cubic moment difference](../README.md) is generically nonzero from rank three on.

## Two directions from paired shapes

Use the monic Macdonald polynomials $P_\lambda$, reciprocal squared norms $b_\lambda$ and [stable orthogonal and symplectic averages](../PIERI.md) $B_\lambda,C_\lambda$. Set $T=t^N$, allowing $T$ to vary independently in the normalized averages. For a paired partition $\lambda=\nu^2$ each row of $\nu$ occurs twice. Its finite rank factor is
$$
 R_\nu(T^2)=\prod_{(i,j)\in\nu}
 \frac{1-T^2 q^{j-1}t^{2-2i}}{1-T^2 q^j t^{1-2i}}.
$$
Denote the stable orthogonal functional by $L$ and its finite version by $L_T$. The normalized difference for (1) is
$$
 \sum_{\nu\ \mathrm{partitions}}
 u^{|\nu|}b_\lambda C_\lambda
 \left[L_T(f_- P_\lambda)
  -u^{-2} R_\nu(T^2)L(f_+^\perp P_\lambda)\right].
 \tag{2}
$$
Indeed the [opposite stable average](../../macdonald/README.md#the-insertion-uses-the-opposite-average) gives the first term directly. For the second, the final symplectic average kills all unpaired partitions. Moving multiplication by $f_+$ to its Macdonald adjoint $f_+^\perp$ on the paired partition lowers size by four, hence the power $u^{-2}$. The terms of negative starting degree vanish. The finite orthogonal averages in the first term are known for [every even size](../RANK.md).

## Proof by residues

1. [Expand both operators](PATHS.md) by four box moves. All dependence on the other columns is explicit. The multiplicities of the visited columns are $1111,211,31,22,4$.
2. [Use a partial fraction identity](TRANSPORT.md) in one moving column. A single rational function of four arguments turns the $1111$ terms into $211$ terms. Its double pole fixes the next step. After two more residues the only remaining terms act on paired shapes.
3. [Sum the last two columns](TERMINAL.md). The diagonal subtraction cancels the mixed contribution of the triple. The two remaining poles cancel the single-column paths separately.
4. [Check the finite rational identities](CERTIFICATE.md) by integer polynomial comparison. This part is computer-assisted. The variables include the rank parameter and both retained fugacities. The separate vertical-strip tests audit the reduction to these identities.

This proves the vanishing of (2) degree by degree. The result compares signed traces. A term of order $v^2$ selects a charge. It gives no measurement of the second differential of the supercharge or of an instanton amplitude.
