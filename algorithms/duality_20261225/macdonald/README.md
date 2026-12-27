# Flavour-refined Macdonald duality for every rank

[Arbitrary even-size orthogonal moments](../elliptic/RANK.md) · [Prediction](../MACDONALD_TEST.md) · [Proof of the orthogonal moment](HOOK.md) · [Checks](CHECKS.md) · [Giant gravitons](../giant/README.md)

For four-dimensional $\mathcal N=4$ Yang–Mills with $p=v=0$, the **unnormalized** indices of $SO(2N+1)$ and $USp(2N)$ agree for every $N$ and independent $q,t,u$. This gives the deformed Schur identity in [Ren and Huang](https://arxiv.org/abs/2507.11315v2), posed in [Huang, Ren and Wang, section 6, equation (6.1)](https://arxiv.org/abs/2611.34487v1). No relation $q=tu$ is imposed. Each paired partition contributes equally, although its two finite-rank moments are generally different.

## The integral

For a root system $R$ of rank $N$ with Weyl group $W$, write $\operatorname{CT}$ for the constant term on the unit gauge tori and $(z;q)_\infty=\prod_{j\ge0}(1-zq^j)$. The index is
$$
 I_R=
 \frac{1}{|W|}
 \left[\frac{(q;q)_\infty(tu;q)_\infty}{(t;q)_\infty(u;q)_\infty}\right]^N
 \operatorname{CT}\prod_{\alpha\in R}
 \frac{(z^\alpha;q)_\infty(tu z^\alpha;q)_\infty}
 {(t z^\alpha;q)_\infty(u z^\alpha;q)_\infty}.
$$
Take the nome and both scalar weights of modulus less than one. We first prove equality as a formal series in $u$ with rational coefficients after removing the value at $u=0$. Absolute convergence then gives equality of the integrals in this domain.

Use $\epsilon=-1$ for $B_N$ and $\epsilon=1$ for $C_N$. The defining alphabet consists of $N$ reciprocal pairs and, for $B_N$, an additional one. Its $n$th power sum is $p_n$. Denote the normalized $u=0$ average by $E_{\epsilon,N}$. The Macdonald constant-term identity in the normalization of [lemma 5.1](https://arxiv.org/abs/2611.34487v1) gives, at both ends,
$$
 I_R\big|_{u=0}=\prod_{i=1}^N
 \frac{(qt^{2i-1};q)_\infty}{(t^{2i};q)_\infty}.
$$
The adjoint character on the $n$th power of the group element is $(p_n^2+\epsilon p_{2n})/2$. Hence the remaining ratio is the average of
$$
 F_\epsilon=\exp\left(
 \sum_{\substack{n\ge1\\\text{plethystic powers}}}
 \frac{1-t^n}{1-q^n}\frac{u^n}{2n}(p_n^2+\epsilon p_{2n})\right).
$$

## Two finite averages

Use the monic type A Macdonald symmetric functions $P_\lambda$ at $q,t$. The normalized $C_N$ measure is Koornwinder with boundary parameters $(\sqrt t,-\sqrt t,\sqrt{qt},-\sqrt{qt})$. For $B_N$ the parameters are $(-1,t,\sqrt q,-\sqrt q)$. This follows from the one-variable density
$$
 \frac{(z^{\pm2};q)_\infty}{\prod_{r=0}^3(t_r z^{\pm1};q)_\infty}
$$
where both signs are multiplied. At $C_N$ the denominator reduces to $(t z^{\pm2};q)_\infty$. At $B_N$ use
$$
 (z^2;q)_\infty=(z,-z,\sqrt q z,-\sqrt q z;q)_\infty
$$
to obtain $(z^{\pm1};q)_\infty/(t z^{\pm1};q)_\infty$. The removable factors cancel also in the limit to the boundary parameter $-1$. For example each absolute ratio $|1+z|/|1+r z|$ is bounded by $1/\sqrt r$ on the unit circle for $0<r<1$. The pair factors are identical. The products of the four parameters contain a positive power of $q$ in both cases, so specialization to $T=t^N$ is regular by [Rains and Warnaar, section 3.1](https://arxiv.org/abs/1506.02755v3).

Let $E_{\epsilon,\infty}$ denote the virtual integral at $T=0$ on the same defining alphabet. For a partition $\nu$ let $\nu^2$ repeat each row twice, and write
$$
 R_{N,\nu}=
 \prod_{i=1}^{\ell(\nu)}\prod_{j=0}^{\nu_i-1}
 \frac{1-t^{2N+2-2i}q^j}{1-t^{2N+1-2i}q^{j+1}} .
$$
Then
$$
 E_{\epsilon,N}P_{\nu^2}=R_{N,\nu} E_{\epsilon,\infty}P_{\nu^2}.
 \tag{8}
$$
For the symplectic sign this is the integral of Rains and Vazirani, in the form [Rains and Warnaar, theorem 3.5](https://arxiv.org/abs/1506.02755v3). It also gives $E_{+,N}P_\lambda=E_{+,\infty}P_\lambda=0$ on unpaired shapes. For the odd orthogonal sign (8) follows from [interpolation at virtual rank](HOOK.md), [cancelling even-row poles](POLES.md) and [proving the numerator zeros](ZEROS.md). That step only requires paired shapes. The factor vanishes for $\ell(\nu)>N$.

## The insertion uses the opposite average

The stable power sums are independent Gaussian variables in the sense of polynomial moments. Their variances are $n(1-q^n)/(1-t^n)$. Odd means vanish. The mean at mode $2n$ is $-\epsilon(1+q^n)/(1+t^n)$. Here the orthogonal mean includes the fixed eigenvalue.

For a direct derivation start with the stable Haar moments, equivalently the $q=t=0$ case of [Rains, theorem 7.17 and its proof](https://arxiv.org/abs/math/0112035v4). Variances are $n$ and even means are $-\epsilon$. Tilt by the adjoint exponential with coefficient $f_n=(t^n-q^n)/(1-q^n)$ at mode $n$. Completing each square changes the variance to $n/(1-f_n)$ and the even mean to $-\epsilon(1-f_n)/(1-f_{2n})$. The tilt can first be expanded formally at $q=t=0$. Each coefficient requires finitely many Haar moments, stable in sufficiently high rank. The resulting limit gives the virtual average at zero by regularity there, or by the Gaussian calculation in the cited proof.

For $b_\lambda$ the reciprocal squared norm of $P_\lambda$ in the Macdonald scalar product, the Cauchy kernel on alphabets $X,Y$ is
$$
 \sum_{\lambda\ \text{partitions}} b_\lambda P_\lambda(X)P_\lambda(Y)
 =\exp\left(
 \sum_{\substack{n\ge1\\\text{Cauchy powers}}}
 \frac{1-t^n}{1-q^n}\frac{p_n(X)p_n(Y)}{n}\right).
$$
Scale $X$ by $\sqrt u$. Take the **opposite** stable average in $Y$. Its variance gives the quadratic part of $F_\epsilon$. Its even means give exactly the linear part, since
$$
 \frac{1-t^{2n}}{1-q^{2n}}\frac{1+q^n}{1+t^n}
 =\frac{1-t^n}{1-q^n}.
$$
Thus $E_{\epsilon,N}F_\epsilon$ is a sum with one finite and one opposite stable moment. For either choice of sign one factor is symplectic, which kills every unpaired shape. On paired shapes use (8), obtaining in both cases
$$
 \boxed{\displaystyle
 \frac{I_R}{I_R|_{u=0}}
 =\sum_{\substack{\nu\ \text{partitions}\\\ell(\nu)\le N}}
 u^{|\nu|} b_{\nu^2} R_{N,\nu}
 (E_{+,\infty}P_{\nu^2})(E_{-,\infty}P_{\nu^2}) .}
$$
There are finitely many terms per degree. This proves the identity, including the overall factor.

At $q=tu$ it gives a separate derivation of the bulk flavoured Schur equality used in the [line comparison](../schur/README.md). By [the single sums](../giant/README.md) it also gives the orientifold determinant identity at **every** wrapping number for $p=v=0$ and independent $q,t,u$. This is a signed index result. Pairing by the local supercharge is invisible to this test.
