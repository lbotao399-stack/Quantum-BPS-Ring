# An orthogonal Macdonald average for arbitrary partitions

[Stable Gaussian](../macdonald/README.md#the-insertion-uses-the-opposite-average) · [Determinant](FUSION.md) · [Rational identity](SHIFTS.md)

Let $B_\lambda$ be the stable odd orthogonal integral of the **monic** type A Macdonald polynomial $P_\lambda$, with the defining eigenvalue one included. Odd sizes have zero stable average. At even size choose an even $d\ge|\lambda|$ and pad the column heights $h_i=\lambda'_i$ by zeros to length $d$. Put
$$
 w_i=q^{d-i}t^{h_i},\qquad
 X=(w_i:\ h_i\ \text{even}),\qquad Y=(w_i:\ h_i\ \text{odd}).
$$
Use $\Phi_z$ of [the pair formula](FUSION.md) and $S_d=(1,q,\ldots,q^{d-1})$. Set $r=q/t$. Define the finite product
$$
\begin{aligned}
 V(h)={}&t^{|\lambda|/2}
 \prod_{i=1}^d\left[
 \prod_{j=0}^{\lfloor h_i/2\rfloor-1}
 \frac{1-r q^{d-i}t^{2j}}{1-q^{d-i}t^{2j+2}}\right]
 \prod_{h_i\ \mathrm{odd}}(1-r w_i/t)\\
 &{}\cdot\prod_{i<j}\prod_{\ell=0}^{\lfloor(h_i-h_j)/2\rfloor-1}
 \frac{1}{H(q^{j-i}t^{2+2\ell})},\qquad
 H(a)=\frac{(1-a/q)(1-ra)}{(1-a)(1-a/t)} .
\end{aligned}
$$
Then
$$
 \boxed{\displaystyle B_\lambda=
 V(h)\frac{\Phi_1(X)\Phi_0(Y)}{\Phi_1(S_d)}.}
 \tag{5}
$$
The denominator is nonzero by [the two evaluations (2)](FUSION.md#consecutive-powers). No restriction on the number of odd columns is needed. Formula (5) concerns the endpoint $T=0$ of the virtual rank.

## Recursion which determines the average

Write $L$ for this stable expectation, and $g(z)=\sum_{k\ge0}g_kz^k$ for the series of dual one-row polynomials,
$$
 g(z)=\exp\left(\sum_{\substack{n\ge1\\\rm power\ sums}}
 \frac{1-t^n}{1-q^n}\frac{z^n p_n}{n}\right).
$$
The adjoint $g^\perp(z)$ for the Macdonald scalar product replaces each $p_n$ by $p_n+z^n$. The Gaussian variance $n(1-q^n)/(1-t^n)$ and even mean $(1+q^n)/(1+t^n)$ at mode $2n$ give
$$
 L(g(z)f)=\frac{(tz^2;q)_\infty}{(z^2;q)_\infty}L(g^\perp(z)f).
 \tag{6}
$$
The prefactor has logarithm $\sum_{n\ge1}(1-t^n)z^{2n}/(n(1-q^n))$. Its coefficient of $z^{2i}$ is $(t;q)_i/(q;q)_i$ by the binomial theorem for $q$. For $k>0$ the coefficient of $z^k$ determines $L(g_k f)$ from moments of strictly lower weight than $k+\deg f$. The $g_k$ generate since the logarithm recovers the power sums. With $L(1)=1$ this gives uniqueness.

## Monic Pieri coefficients

Use a set $I$ of column positions and let $h+I$ increase their heights by one. In the following display $U$ is the coefficient from multiplying by $g_{|I|}$, and $D$ is the coefficient of the reverse step from its adjoint. For legal moves,
$$
\begin{aligned}
 U(h+I,h)&=
 \prod_{i\in I}\frac{1-tw_i}{1-qw_i}
 \prod_{\substack{i<j\\i\in I,\ j\notin I}}H(tw_i/w_j),\\
 D(h,h+I)&=
 \prod_{\substack{i<j\\i\notin I,\ j\in I}} H(w_i/w_j).
\end{aligned}
$$
Indeed the Macdonald involution maps $g_k$ to $e_k$ at exchanged parameters and $P_\lambda$ to $Q_{\lambda'}$, the dual polynomial. The second coefficient is the vertical Pieri coefficient there by duality, as in [Rains and Warnaar (2.5.9)](https://arxiv.org/abs/1506.02755v3). For the first, multiply the second by the new reciprocal squared norm divided by the old one. Grouping factors in the hook product by the length of the row of each box gives
$$
 b_\lambda=\prod_{i=1}^d
 \frac{(q^{d-i}t;t)_{h_i}}{(q^{d-i+1};t)_{h_i}}
 \prod_{i<j}
 \frac{(q^{j-i-1}t,q^{j-i+1};t)_{h_i-h_j}}
 {(q^{j-i},q^{j-i}t;t)_{h_i-h_j}} .
$$
The second product increases by $H(tw_i/w_j)$ on increasing the earlier height alone and by $1/H(w_i/w_j)$ on increasing the later one alone.

## Reducing to the shift identity

Fix a degree bound and choose one even $d$ at least that large. For $f=P_\lambda$ and $|\lambda|+k\le d$ the initial list $X$ contains at least the string $S_k$. Apply (6) at $z^k$ using the proposed answer at all output shapes. In the nontrivial parity $|\lambda|+k$ even, extend just the finite product $V(h)$ to odd input sizes using the same expression with a formal square root. Divide by $V(h)/\Phi_1(S_d)$.

For an upward step, the one-column ratios of $V$ after removing $\sqrt t$ are $1-rx$ for $x\in X$ and $1/(1-ty)$ for $y\in Y$. Multiplying by $(1-tw_i)/(1-qw_i)$ gives exactly the plus weights of [the shift identity](SHIFTS.md). At a downward step remove $1/\sqrt t$. The ratios are $1-x$ and $1/(1-qy/t^2)$. For $i<j$ write $a=w_i/w_j$. The pair factors of the quotient of $V$, before multiplying by Pieri, are
$$
\begin{array}{c|cccc}
 &+i&+j&-i&-j\\ \hline
 \text{same parity}&1&H(a)&H(a)&1\\
 \text{different parity}&1/H(ta)&1&1&1/H(ta).
\end{array}
$$
For simultaneous motion or no motion they are one. After multiplication only equal parities interact. The surviving factors are precisely those in (3), since $H(ta)=H(1/a)$. An out-of-order move in equal heights has factor $H(q)=0$. A removal at height zero would need to remove the last entry too, and $1-w_d=0$ in that case.

Multiplication of the remaining equation by $t^{k/2}$ gives
$$
 t^k U_k^+-\sum_{i=0}^{\lfloor k/2\rfloor}
 t^i\frac{(t;q)_i}{(q;q)_i}U_{k-2i}^-=0,
$$
proved in [Shifting a subset of columns](SHIFTS.md). At opposite parity both sides vanish. The value on the empty shape is one, so uniqueness proves (5) and independence of all sufficiently large padding lengths.
