# Giant graviton insertions at finite colour

[Integrated matrix](README.md) · [The term beyond the power series in the rank](TAIL.md) · [Question](../GIANT_TEST.md) · [Checks](CHECKS.md)

Take $U(N)$ or $SU(N)$ and the coefficient $D_\Delta$ of $z^\Delta$ in $\det(1+zX)$ for the chiral scalar $X$. Thus $D_N$ is the determinant. Use the integrated correlator divided by the free pair norm as in [Brown–Dorigoni–Wen, v2, (7),(10),(11)](https://arxiv.org/abs/2603.20083v2). We find the same finite-colour column density and centre projection as [Čeplak–Holguin–Kawai–Weng, v1, (4.18),(4.25),(5.9), Appendix C](https://arxiv.org/abs/2612.11912v1). There are two further issues.

* The equality of the spectral expression with **all instanton sectors** follows from the pole calculation, without a hypothesis that the discrete cuspidal coefficients vanish.
* In the normalization of (7),(10),(11), the $U(N)$ overlap is $-2$ times the right side of (33) as printed in v2. The [separate check](#normalization-at-the-first-two-orders) uses the Gaussian weak expansion. For $SU(N)$ the [finite tail](TAIL.md) gives the term requested after (16), including the distinction between splitting the analytic overlap and splitting its integer residues.

## The spectral normalization

Write $E^*(s;\tau)$ for the completed Eisenstein series with first constant term $\pi^{-s}\Gamma(s)\zeta(2s)(\operatorname{Im}\tau)^s$. In the convention
$$
 C(\tau)=g(1)+\int_{\operatorname{Re}s=1/2}
 g(s)(2s-1)^2 E^*(s;\tau)\,\frac{ds}{2\pi i},
$$
the orbit of unitary roots in [(4)](README.md#the-complete-lattice) gives
$$
 M(s):=\frac{\sin(\pi s)}{\pi}g(s)
   =\frac{2}{2s-1}\sum_{n\ {\rm odd\ levels}} c_n
       {}_2F_1(-n,s;1;2).                                  \tag{8}
$$
Here $c_n$ are the connected Gaussian coefficients for the pair, normalized by the free norm. The hypergeometric function terminates. The apparent pole at $1/2$ is removable.

In fact the Mellin transform with exponent $s-1$ of $(t-1)^n/(t+1)^{n+1}$ is
$$
 (-1)^n\frac{\pi}{\sin(\pi s)}\,{}_2F_1(-n,s;1;2)
$$
by the beta integral. Inversion gives the negative at $1-s$ for odd $n$. The lattice with the origin omitted has Mellin transform $2E^*(s;\tau)$. Thus the coefficient of $E^*$ is twice the integral of $t^{-s}K(t)$. This gives (8) by parts. One can start at $1<\operatorname{Re}s<2$ by (3) and shift to the central line. The residue of $E^*$ at one is $1/2$. Together with the original lattice origin, this gives the constant $2\int K(t)\,dt=g(1)$. On each vertical strip (8) has only polynomial growth after removing the sine factor. This proves the spectral formula directly with no omitted Fourier component.

## The occupied set with one hole

The column $(1^\Delta)$ has the occupied values $0,\ldots,N$ with $h=N-\Delta$ removed. The vacuum removes $N$. Put
$$
 S_h(s)=[x^h y^N]\frac{(1-x)^{s-1}(1-y)^{s-2}}{(1-xy)^s}.
$$
Here $x,y$ are formal series variables. The complete answer is
$$
 \boxed{\displaystyle
 M_{U(N),\Delta}(s)=-2N\,{}_3F_2(1-N,1-s,s;2,2;1)
       +\frac{2}{2s-1}\big(S_h(1-s)-S_h(s)\big).}           \tag{9}
$$
To see this, first take distinguishable occupied powers $a,b$. Multiply their diagonal scaling coefficient by $x^a y^b$ and sum. The resulting reciprocal determinant of the two-variable linear substitution is
$$
 \frac1{1-(x+y)(1+z)/2+xyz}.
$$
It follows also by tracing the substitution on each symmetric power. Replace every $z^n$ by the finite hypergeometric polynomial in (8), using the generating function $(1+w)^{-s}(1-w)^{s-1}$ in $w$. The result is $(1-x)^{s-1}(1-y)^{s-1}/(1-xy)^s$. Antisymmetrization subtracts the expression at $-z$, hence subtracts the value at $1-s$. Summing the second power from zero through $N$ gives $S_h(s)-S_h(1-s)$, with zero contribution from coincident powers.

Thus the full difference of the two omitted levels in (8) is
$$
 S_N(s)-S_N(1-s)-S_h(s)+S_h(1-s).
$$
For the first pair of terms use the generating function in the rank, with variable $w$,
$$
 (1-w)^{-s}{}_2F_1(1-s,2-s;1;w)
 =\frac1{1-w}{}_2F_1(1-s,s-1;1;w/(w-1)).
$$
The difference of the numerators at series index $j\ge1$ is $j(2s-1)(1-s)_{j-1}(s)_{j-1}$, with $(s)_j$ the rising factorial. Coefficient extraction gives the first term of (9). Alternatively
$$
 S_h(s)=
 \sum_{\substack{0\le j\le h\\\text{binomial expansion}}}
 \binom hj\frac{(s)_j(s-1)_j(2-s)_{N-j}}{N!\,j!}
 \qquad (h\le N).
$$
This follows by expanding $(1-xy)^{-s}=(1-x)^{-s}(1+x(1-y)/(1-x))^{-s}$. It is the regular polynomial form of the hole term in (4.25) of the later reference.

## Removing the centre

For a scalar coordinate $v$ along the identity the ordinary expansion is
$$
 D_\Delta(X+v1)=
 \sum_{\substack{0\le j\le\Delta\\\text{scalar powers}}}
 \binom{N-\Delta+j}j v^jD_{\Delta-j}(X).
$$
The pair-root scaling fixes the centre. In the normalized Gaussian metric the centre monomial contraction in degree $j$ is $j!/N^j$ in units where each complex colour entry has covariance one. This common unit cancels from the response. The heat projection gives exactly the same statement since the centre is an orthogonal direction. Different centre degrees cannot pair.

The unnormalized unitary matrix therefore transforms by a triangular sum with factors $\binom{N-\Delta+j}j^2j!/N^j$. Its inverse has the same factors times $(-1)^j$, by the binomial theorem. The unitary free norm in these units is $N!/(N-\Delta)!$ from the determinant or from the occupied factorials. After division the traceless polynomial satisfies
$$
 M_{SU(N),\Delta}(s)=
 \frac{\displaystyle
 \sum_{\substack{0\le j\le\Delta\\\text{centre powers}}}
 \binom{N-\Delta+j}j(-1/N)^j M_{U(N),\Delta-j}(s)}
 {\displaystyle
 \sum_{\substack{0\le j\le\Delta\\\text{centre powers}}}
 \binom{N-\Delta+j}j(-1/N)^j}.
 \tag{10}
$$
The zero-degree response is zero. The traceless degree-one operator vanishes and is excluded. For the determinant this recovers the geometric sum in (C.6) of the later reference. The proof applies to the entire lattice because all the scaling operators fix the centre.

## Normalization at the first two orders

For $h=0$, $S_0(s)=\binom{N+1-s}{N}$ and (9) is exactly $-2$ times (33) of Brown–Dorigoni–Wen after multiplying the latter by $\sin(\pi s)/\pi$. The difference matters in their displayed (10). It can be checked without any split of the $SU(N)$ answer.

Let $y=\pi\operatorname{Im}\tau$ once more. In this spectral normalization the first two weak coefficients multiplying $\zeta(3)/y$ and $\zeta(5)/y^2$ are respectively $-9M(2)$ and $75M(3)/2$. These are the residues at $s=-1,-2$ of the two equal constant terms after reflection. For $U(N)$ the determinant has $M(2)=-2(N^2-1)/3$. Independently the derivative of the diagonal scaling polynomial at one for an occupied pair $a>b$ is $(a+b)/2$ unless $a=b+1$. There the exchange subtracts $-a/2$ in the subtraction of the swapped monomial, giving an additional $a/2$. This follows by differentiating the linear substitution. Replacing the ground set $0,\ldots,N-1$ by $1,\ldots,N$ increases the sum by $N(N-1)/2+(N-1)/2$. The Gaussian cosine formula in the [zero-mode calculation](README.md#the-complete-lattice) gives $12$ times that increase as the first coefficient. It is $6(N^2-1)$, agreeing with (9) and with the later reference (5.11) and its weak expansion. Using (33) literally in (10) of v2 instead gives $-3(N^2-1)$.

For $SU(N)$, (10) gives
$$
 M(2)=-\frac{2N^2}3,\qquad
 M(3)=-\frac{N^2}5
 \left(\frac{3N(N+1)^2+2}{N(N+1)}
    +\frac{(N^2-1)(N+2)}{N(1-(-N)^{N+1})}\right).
$$
With $\lambda=Ng_{\rm YM}^2=4\pi^2 N/y$ these reproduce both terms of (12) of v2, including its exponentially small contribution. The [integer formula](TAIL.md#an-integer-formula-of-length-independent-of-colour) proves the identities at every colour. For example in three colours
$$
 M_{SU(3),3}(s)=-\frac{3}{20}s(s-1)(s^2-s+18).
$$
