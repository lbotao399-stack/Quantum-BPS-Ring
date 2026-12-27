# The term invisible at every order in the rank expansion

[Finite-colour determinant](GIANT.md) · [Original question](../GIANT_TEST.md) · [Exact checks](giant.py)

For $SU(N)$ take the determinant, $N\ge3$, with $g(s)$ and $M(s)=\sin(\pi s)g(s)/\pi$ as in [(8)](GIANT.md). This page separates the analytic tail on the spectral contour from the small term in the integer weak coefficients. The two splits differ. All statements about the large-rank power expansion below are at fixed spectral argument or fixed weak order.

## Complex spectral parameter

Keep the coefficient $S_h(s)$ of [the hole calculation](GIANT.md#the-occupied-set-with-one-hole) also for $h>N$. Put $z=-1/N$ and
$$
 \begin{aligned}
 H_N(s)&=(1-z)\sum_{\substack{h\ge0\\\text{continued hole labels}}} z^h S_h(1-s)
  =(1-z)^{1-s}[x^N](1-x)^{-1-s}(1-zx)^{s-1},\\
 T_N(s)&=(1-z)\sum_{\substack{j\ge0\\\text{tail labels}}} z^j S_{N+1+j}(1-s).
 \end{aligned}
$$
In the first coefficient substitute $w=(1-z)x/(1-zx)$ in the residue, or expand the second expression below. This yields the regular form of the Gauss term in (15) of [Brown–Dorigoni–Wen v2](https://arxiv.org/abs/2603.20083v2):
$$
 \begin{aligned}
 H_N(s)&=(1-z)^{-s}
 \sum_{\substack{0\le j\le N+1\\\text{binomial expansion}}}
 (-z)^j\binom{N+1}{j}\binom{N+s-j}N ,\\
 T_N(s)&=(1-z)
 \sum_{\substack{0\le i\le N\\\text{coefficient of }x^N}}
 \frac{(1-s)_{N-i}(1+s)_i(s)_{i+1}}
 {(N-i)!\,i!\,(i+1)!}
 {}_2F_1(1,s+i+1;i+2;z).
 \end{aligned}                                               \tag{11}
$$
For the second identity expand $(1-xy)^{s-1}$ in the definition of $S_{N+1+j}(1-s)$ and use the coefficient $(s)_{i+1+j}/(i+1+j)!$ of the remaining factor. This is a finite formula in special functions with lower parameters positive integers.

Subtract the tail of the first sum at $h=N+1$. With $\delta H=H_N(s)-H_N(1-s)$ and $\delta T=T_N(s)-T_N(1-s)$, the **full** determinant polynomial is
$$
 \boxed{\displaystyle
 M(s)=-2N\,{}_3F_2(1-N,1-s,s;2,2;1)
      +\frac{2}{2s-1}\left(\delta H+
        \frac{\delta T-\delta H}{1-(-N)^{N+1}}\right).}           \tag{12}
$$
This follows immediately by applying the centre weights in [(10)](GIANT.md#removing-the-centre). Both branches in (11) grow at most polynomially with $N$ on compact spectral sets. Indeed the coefficients of each binomial series in $S_h$ are bounded by a fixed polynomial in its index there, the convolution has at most $N+1$ terms, and $|z|\le1/3$. At $s=1/2$ use the removable limit, controlled by the same bound on a larger compact set. Thus the last term is smaller than every inverse power. This does not estimate the error of dropping it uniformly on the entire unbounded contour.

Under the normalization check in [the preceding calculation](GIANT.md#normalization-at-the-first-two-orders), the first two terms of (12) are $-2$ times the sine-stripped (14),(15). The correction on the contour is the last term. The finite expression obtained by adding all three is polynomial. The separate analytic terms need not be polynomials.

## An integer formula of length independent of colour

At the integer spectral value $s=m\ge2$ the term $H_N(1-m)$ is itself beyond the rank expansion, since
$$
 H_N(1-m)=(1-z)^m[x^N](1-x)^{m-2}(1-zx)^{-m}.
$$
Dropping the analytic tail alone would therefore keep an exponentially small term in the purported regular weak coefficient. To separate the rational and small parts at fixed $m$, use
$$
 \begin{aligned}
 H_N(m)&=\sum_{\substack{0\le j<m\\\text{polynomial terms}}}
 \binom{m-1}j\binom{N+m-j}{m-j}\left(\frac{-1}{N+1}\right)^j,\\
 R_m(N)&=
 \sum_{\substack{1\le j<m\\\text{continued tail}}}
 \binom{m-1}j\binom{N+m-j}{m-j}
 \sum_{\substack{0\le i<j\\\text{binomial terms}}}
 \binom{N+1}{j-i}\left(\frac{-1}{N+1}\right)^i\\
 &\quad -(N+1)
 \sum_{\substack{0\le j\le m-2\\\text{end of the finite sum}}}
 \binom{m-2}j\binom{N+m-j-1}{m-1}
 \sum_{\substack{0\le i\le j\\\text{last hole offsets}}}
 N^i\binom{m-1}{j-i}.
 \end{aligned}                                                \tag{13}
$$
Then
$$
 \boxed{\displaystyle
 M(m)=-2N\,{}_3F_2(1-N,1-m,m;2,2;1)
 +\frac{2}{2m-1}\left(H_N(m)+\frac{R_m(N)}{1-(-N)^{N+1}}\right).} \tag{14}
$$
Here and in (11) polynomial binomials use the falling product divided by the ordinary factorial.

To prove (13), the coefficient $S_h(1-m)$ is the polynomial in $h$ obtained from the first line by replacing $(-1/(N+1))^j$ by $\binom hj$. This holds for every $h$ by expanding $(1-xy)^{m-1}$ about $1-x$. The geometric average gives the first line. Starting the average at $N+1$ instead replaces $\binom hj$ by $\binom{N+1+h}j$. Vandermonde's identity and subtraction of the unrestricted average give the first double sum. For the reflected contribution use
$$
 S_{N-i}(m)=(-1)^i
 \sum_{\substack{i\le j\le m-2\\\text{binomial terms}}}
 \binom{m-2}j\binom{N+m-j-1}{m-1}\binom{m-1}{j-i}.
$$
Indeed expand the powers $(1-y)^{m-2}$ and $(1-x)^{m-1}$ in the coefficient definition. Multiply by $(1-z)z^{-i-1}$ and sum over $i$ to get the second part of (13). Terms with $j>N$ have zero coefficient. This argument also covers $m>N+1$.

## Degree and prefactor

At $m=2$ the two parts cancel, and $R_3(N)=-N(N^2-1)(N+2)/2$. For every $m\ge3$,
$$
 R_m(N)=N(N-1)(N+2)(N+1)^{4-m} P_m(N),\qquad
 \deg P_m=3m-9,\qquad
 [N^{3m-9}]P_m=-1/(m-1)! .                                    \tag{15}
$$
In particular the integer residue carries one extra $N$ compared with the displayed prefactor of (16) of v2 if that display is interpreted for the sine-stripped overlap, with coefficients independent of $N$. The two-loop term (12) in that paper already requires this factor.

Here are the divisibility checks. At $N=-1$ each term in the first double sum has two factors of $N+1$ before its denominator. The largest denominator power is $m-2$. Each term in the second has at least two factors as well. At $N=0$ the two values are $1,-1$. At $N=1$ use the finite identity before division by $1-z^{N+1}$. The only two occupations removed give equal antisymmetrized contributions since there is a single variable. Their alternating geometric sum vanishes. At $N=-2$ only $j=m-1$ in the first sum and $j=m-2$ in the second can contribute. Their values are $1,-1$ for even $m$ and both zero for odd $m$ by the binomial theorem. This proves the factors.

The first double sum has degree at infinity at most $m$. In the second, only $j=i=m-2$ attains degree $2m-2$, with coefficient $-1/(m-1)!$. Removing the displayed factors proves (15).
