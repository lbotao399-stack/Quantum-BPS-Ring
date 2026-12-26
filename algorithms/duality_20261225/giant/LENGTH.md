# Length and the parity of the orthogonal dimension

[Theorem](README.md) · [Finite moments](MOMENTS.md) · [Evaluation of the coefficients](GROUPS.md)

Remove the scalar part from (1). The remaining insertion is
$$
 F_\epsilon=\exp\left(\sum_{\substack{n\ge1\\\text{plethystic powers}}}
   \frac{1-t^n}{2n}(g_n p_n^2+\epsilon\widehat g_n p_{2n})\right).
$$
At transverse degree $d$ this uses symmetric functions of total degree at most $2d$. Write $E_\epsilon$ for the unpadded expectations in the [table of moments](MOMENTS.md). The change $p_n\mapsto-p_n$ exchanges the two expectations and exchanges the insertions. Thus
$$
 I_\infty=\frac{E_+F_+}{(t^2;t^2)_\infty}
 =\frac{E_-F_-}{(t^2;t^2)_\infty}.
$$
Convergence here is coefficientwise at $0<|t|<1$. We can also see the stable value directly by taking the limit of the finite moments in both ordinary averages.

## Rank variable

Let $H$ be the Hall–Littlewood length operator $HP_\lambda=s^\ell P_\lambda$, $s=t^{-1}$. Use $\xi=t^{2N}$. The symplectic quotient has the factor
$$
 \frac{(t^2;t^2)_\infty}{\phi_{N-\ell/2}(t^2)}
 =(\xi t^{2-\ell};t^2)_\infty
 =\sum_{\substack{k\ge0\\\text{Euler series}}}
   \frac{\xi^k s^{k\ell}}{\phi_k(s^2)}
 \tag{5}
$$
on each allowed partition. For $\ell>2N$ the product on the right has a zero. This both implements the cutoff and defines the left side as zero in this case. The determinant row has the same factor with the initial $t^N$ removed. For the two ordinary orthogonal rows replace $\ell$ in (5) by
$$
 \begin{aligned}
 2\lceil\ell/2\rceil &=\ell+\mathbf1_{\ell\ {\rm odd}} &&\text{for }O(2N),\\
 2\lfloor\ell/2\rfloor &=\ell-\mathbf1_{\ell\ {\rm odd}} &&\text{for }O(2N+1).
 \end{aligned}
$$
In particular every fixed transverse coefficient of each quotient after this prefactor removal is a finite linear combination of entire products in $\xi$. There is no assumption on a resummed four-variable expansion.

For $k\ge1$ the respective coefficients of $\xi^k$ for $Sp(N)$, $O(2N)$, $O(2N+1)$ and the determinant row divided by $t^N$ are
$$
 \begin{aligned}
 &\frac{E_+ H^k F_+}{\phi_k(s^2)E_+F_+},\\
 &\frac{(1+s^k) E_- H^k F_-+(1-s^k)E'_- H^{k-1}F_-}
          {2\phi_k(s^2) E_-F_-},\\
 &\frac{(1+s^{-k}) E_- H^k F_-+(1-s^{-k}) E'_- H^{k-1}F_-}
          {2\phi_k(s^2) E_-F_-},\\
 &\frac{E_{\det} H^k F_-}{\phi_k(s^2) E_-F_-}.
 \end{aligned}
 \tag{6}
$$
For odd length $s^{\pm k}$ replaces one. Separating this multiplier into constant and alternating parts, the alternating factor on $P_\lambda$ is $(-1)^\ell s^{k\ell}$. This is precisely the factor implemented by $E'_- H^{k-1}$. At $k=0$ the second expectation in the two middle rows is absent. The first three coefficients are one and the last is $E_{\det}F_-/(E_-F_-)$.

## Realization by constant terms

For $m\ge0$ variables $z_1,\ldots,z_m$ write $Z_n=\sum_{\text{variables }i}z_i^n$, $V_n=Z_{-n}$. For a polynomial $F$ in the power sums the operator formula of [Huang](https://arxiv.org/abs/2610.18452v1), (2.33)–(2.52), reads
$$
 \begin{aligned}
 H^m F={}&\frac{\phi_m(s)}{m!(1-s)^m}
  \operatorname{CT}_z\left\{
  \prod_{i\ne j}\frac{1-z_i/z_j}{1-s z_i/z_j}\right.\\
 &\qquad\left.\cdot
  \exp\left(\sum_{\substack{n\ge1\\\text{operator modes}}}
    \frac{1-s^n}{n}p_n Z_n\right)
  F(p_n-V_n)\right\}.
 \end{aligned}
 \tag{7}
$$
The constant term is calculated for $|s|<1$ and continued rationally. The formula is valid at $t=1/s$ by the finite degree of every matrix element. To check the conventions, in one variable of integration the second operation subtracts the alphabet $z^{-1}$ in power sums. The first operation on a finite alphabet $X$ multiplies by $\prod_i(1-szX_i)/(1-zX_i)$. Taking residues at $z=X_i^{-1}$ and infinity gives
$$
 s^L F(X)+(1-s)\sum_{\substack{1\le i\le L\\\text{alphabet entries}}}
 \prod_{j\ne i}\frac{X_i-sX_j}{X_i-X_j}
 F(X\setminus X_i),
$$
where $L$ is the size of the alphabet. On $P_\lambda$ the sum is $(s^\ell-s^L)/(1-s)$ times the original polynomial by inserting a zero part in its symmetrization. Multiplication of the operators contributes $(1-z_j/z_i)/(1-s z_j/z_i)$ for each $i<j$. Averaging these factors over permutations gives the displayed coefficient in (7) by the symmetrization of the zero partition. This gives the shift direction and the normalization used below.

In (7), at a fixed transverse order, $F$ has bounded degree. Simultaneous rescaling of all $z_i$ shows that only finitely many degrees of the exponential can contribute. One can therefore take Gaussian expectations before the constant term. The [last step](GROUPS.md) is to evaluate these expectations with the three different orthogonal means and the symplectic mean.
