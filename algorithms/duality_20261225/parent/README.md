# Reversing the determinant pencil

[Prediction](../PARENT_TEST.md) · [Higgs residues](HIGGS.md) · [Odd orthogonal moments](../macdonald/README.md)

Take four-dimensional $\mathcal N=2$ $SU(m)$ theory with $m=2N+1$ and one symmetric and one alternating full hypermultiplet. In fundamental units their indices add to $(m+2)+(m-2)=2m$. For the derivative weights $p,q$ and vector scalar weight $t$ use $a,b$ for the upper alternating and symmetric letters. Their partners carry $pq/(ta),pq/(tb)$. Let $I(a,b)$ be the index.

**At $p=0$, for all odd $m$ and independent $q,t,a,b$,**
$$
 \boxed{I(a,b)=I\big((b/a)^{1/m}b,(b/a)^{1/m}a\big).}
 \tag{1}
$$
The involution reverses the baryons $a^{2j}b^{m-2j}\leftrightarrow a^{2N-2j}b^{1+2j}$. For the logarithmic weights $x,y$ it preserves $(m-1)x^2+(m+1)y^2$, the flavour quadratic form up to its common factor. The two [maximal Higgs residues](HIGGS.md) are the odd orthogonal and symplectic $\mathcal N=4$ indices with the same scalar weights. The residue calculation holds even with $p$ independent.

## From Higgsing to local operators

* [The two residues](HIGGS.md) give the common normalization at independent derivative weights. [The chain calculation](QUIVERS.md) proves the fixed-scalar comparison at all lengths, with a separate weight on every link.
* [A flavour sign](SIGN.md) fixes fermion parity on all relative Schur cohomology. [The two first differentials](BARYON.md) remove $2L$ pairs above **every** power of the extreme baryon in one length-$L$ chain and none in the other.
* [Power norms](OPE.md) and [four independent propagators](FOUR.md) lead to a [single Jack series](JACK.md) at any number of Schur points. The proof uses [open Pfaffian vectors](VECTOR.md) and [two endpoint contractions](ENDPOINTS.md).
* [Arbitrary-rank cyclic coefficients](CYCLE.md) and [complete six-point polynomials](SIX.md) distinguish free correlators away from Schur kinematics. The [reproduction guide](CHECKS.md) separates the different index limits and gives the charge and correlation checks.

## Type A projection

Write $(x;q)_\infty=\prod_{j\ge0}(1-xq^j)$ and use the elliptic gamma function
$$
 \Gamma(x;p,q)=\prod_{i,j\ge0}\frac{1-p^{i+1}q^{j+1}/x}{1-p^i q^j x},\qquad
 h(x)=\Gamma(x;p,q)/\Gamma(tx;p,q).
$$
With $Z=(z_1,\ldots,z_m)$ and $\prod_i z_i=1$, the index is the constant term on this torus of
$$
 \frac{[(p;p)_\infty(q;q)_\infty\Gamma(t;p,q)]^{m-1}}{m!}
 \prod_{i\ne j} h(z_i/z_j)^{-1}
 \prod_{i<j}h(a z_i z_j)\prod_{i\le j}h(b z_i z_j).
 \tag{2}
$$
Set $p=0$, so $h(x)=(tx;q)_\infty/(x;q)_\infty$. Use the monic type A Macdonald polynomial $P_\lambda$ with parameters $q,t$ and reciprocal stable norm $b_\lambda$. Let $B_\lambda,C_\lambda$ be its stable odd orthogonal and symplectic averages from the [Gaussian calculation](../macdonald/README.md#the-insertion-uses-the-opposite-average). For $\nu^2$ repeating every row of $\nu$ twice, the two products on the right of (2) expand by that calculation as
$$
 \begin{aligned}
 \prod_{i<j}h(a z_i z_j)&=\sum_{\nu\ \mathrm{partitions}} a^{|\nu|}b_{\nu^2}C_{\nu^2} P_{\nu^2}(Z),\\
 \prod_{i\le j}h(b z_i z_j)&=\sum_{\substack{\mu\ \mathrm{partitions}\\|\mu|\ \mathrm{even}}}
 b^{|\mu|/2} b_\mu B_\mu P_\mu(Z).
 \end{aligned}
$$
For the torus norm in $l$ variables divided by the vacuum norm, Macdonald, *Symmetric Functions and Hall Polynomials*, chapter VI, section 9, gives
$$
 \|P_\mu\|_l^2=R^A_\mu(t^l)/b_\mu,\quad
 R^A_\mu(X)=\prod_{(i,j)\in\mu}r(Xq^{j-1}t^{1-i}),\qquad
 r(z)=\frac{1-z}{1-qz/t}.
$$
Here and below only partitions fitting the alphabet are used. The determinant identity and inversion give
$$
 P_{(d-\lambda_l,\ldots,d-\lambda_1)}(Z)
 =(\det Z)^d P_\lambda(Z^{-1}),\qquad \det Z=\prod_i z_i
$$
in $l$ variables. These identities follow by triangularity and torus orthogonality. Thus complementary shapes have equal norm.

Projection to $SU(m)$ amounts to summing the torus projections with $(\det Z)^{-d}$ inserted. By total degree $md$ is even, hence $d=2k$ with $k\ge0$. Orthogonality forces
$$
 \nu\subseteq(d^N),\qquad
 \eta=(d-\nu_N,\ldots,d-\nu_1),\qquad
 \mu=(d,\eta^2).
$$
After division by the common vector vacuum the summand is
$$
 a^{|\nu|}b^{mk-|\nu|}
 b_{\nu^2} C_{\nu^2} R^A_{(d,\eta^2)}(t^m) B_{(d,\eta^2)} .
 \tag{3}
$$
The involution sends $|\nu|$ in the exponents to $2Nk-|\nu|=|\eta|$. We prove equality **for each complementary pair**.

## A stable moment with odd column heights

For $h_i=1+2\eta'_i$ and $g_i=1+2\nu'_i$, where the prime transposes the diagram, one has $h_i+g_{d+1-i}=m+1$. Define
$$
 L(h)=\prod_{i=1}^d
 \frac{(q^{d-i}t^{1+h_i};t^2)_\infty}
 {(q^{d+1-i}t^{h_i};t^2)_\infty}.
$$
We claim
$$
 \boxed{\frac{B_{(d,\eta^2)}}{L(h)}
       =\frac{B_{(d,\nu^2)}}{L(g)}.}
 \tag{4}
$$
Take $0<q,t<1$ and $d>0$. At odd size $M=2s+1$ larger than all heights, complement $\mu$ in $(d^M)$. The new column heights are $M-h_{d+1-i}$, all even, giving a paired shape $\lambda_M=\rho^2$. On the defining alphabet of $SO(M)$ the determinant is one and inversion permutes the entries. Using the [paired finite-rank moment](../macdonald/ZEROS.md),
$$
 B_\mu(t^s)=B_{\lambda_M}(t^s)=R_\rho(t^{M-1})B_{\lambda_M},
 \qquad R_\rho(X)=\prod_{(i,j)\in\rho}r(Xq^{j-1}t^{2-2i}).
$$
Here $B_\mu(T)$ denotes the virtual moment with $B_\mu(0)=B_\mu$. Reversing the factors in each column gives
$$
 R_\rho(t^{M-1})
 =\prod_{i=1}^d\prod_{j=0}^{(M-h_i)/2-1}
 r(q^{d-i}t^{1+h_i+2j})\longrightarrow L(h).
$$
It remains to compare the limits of $B_{\lambda_M}$ for the two height lists.

### The Fourier coefficient at large height

Apply the [dual Cauchy identity (2.5.5)](https://arxiv.org/abs/1506.02755v3) to an alphabet $X$ of size $d$ and the stable odd orthogonal average on the other alphabet. With **interchanged** parameters on $X$, the result is
$$
 \Phi(X)=\sum_{\alpha\ \mathrm{partitions}} B_\alpha P_{\alpha'}(X;t,q)
 =\prod_{i<j}\frac{(q x_i x_j;t)_\infty}{(x_i x_j;t)_\infty}
 \prod_i\frac{(q x_i^2;t^2)_\infty}{(t x_i^2;t^2)_\infty}.
$$
Indeed the Gaussian variance at mode $n$ is $n(1-q^n)/(1-t^n)$. Its diagonal contribution combines with the even mean to give the logarithmic coefficient
$$
 \frac{1}{2n}\left(\frac{1-q^n}{1-t^n}-\frac{1+q^n}{1+t^n}\right)
 =\frac{t^n-q^n}{n(1-t^{2n})}
$$
on $x_i^{2n}$.

Extract the coefficient for $\lambda_M$ by torus orthogonality in $d$ variables. With $\Delta_A(X;t,q)=\prod_{i\ne j}(x_i/x_j;t)_\infty/(q x_i/x_j;t)_\infty$ the numerator, up to a common normalization, is
$$
 \operatorname{CT}_X (\det X)^{-M}P_h(X;t,q)\Delta_A(X;t,q)\Phi(X).
 \tag{5}
$$
The denominator is the norm of $P_h$, equal to the norm of $P_g$ by complementation in $((m+1)^d)$. Use equal radii slightly below one for (5). Homogeneity leaves exactly one finite homogeneous part of the Cauchy sum.

Since $d$ is even, Schur's Pfaffian identity reads
$$
 \prod_{i<j}\frac{x_i-x_j}{1-x_i x_j}
 =\operatorname{Pf}\left[\frac{x_i-x_j}{1-x_i x_j}\right]_{i,j=1}^d.
$$
Dividing $\Delta_A\Phi$ by the product on the left leaves a function analytic on a product of annuli about the unit circles. Each polar factor $1-x_i x_j$ has been removed and the density vanishes twice at $x_i=x_j$. After expanding the Pfaffian, every matching contributes an analytic numerator times $\prod_{\{i,j\}}(1-x_i x_j)^{-1}$, one denominator per matched pair.

In each such term the coefficient of $(\det X)^M$ in the expansion retains just the Laurent exponents of the numerator equal within each pair and at most $M$. Absolute summability on the unit tori permits removing the upper bound in the limit. This leaves the constant term on the paired torus $x_j=x_i^{-1}$. On this torus $\det X=1$ and inversion permutes the entries, so $P_h=P_g$. The two limits agree term by term, proving (4).

## Cancellation of the finite factors

Use $R^A_{(d,\eta^2)}(t^m)=R^A_{(d)}(t^m)R^A_{\eta^2}(t^{2N})$. In $2N$ variables the norm identity gives
$$
 b_{\nu^2} R^A_{\eta^2}(t^{2N})
 =b_{\eta^2} R^A_{\nu^2}(t^{2N}) .
$$
The finite symplectic average on the same number of entries gives
$$
 C_{\nu^2} R_\nu(t^{2N})=C_{\eta^2}R_\eta(t^{2N})
$$
by the [symplectic moment theorem](../macdonald/README.md#two-finite-averages) and complement. Finally
$$
 \frac{L(h)}{L(1^d)}
 =\prod_{(i,j)\in\eta}\frac{1-q^{d-j+1}t^{2i-1}}{1-q^{d-j}t^{2i}}
 =\frac{R_\nu(t^{2N})}{R_{(d^N)}(t^{2N})}.
$$
The last equality rotates the missing boxes in the rectangle. Together with (4) these equalities make (3) invariant under $\nu\leftrightarrow\eta$. The empty rectangle contributes the vacuum. Rationality extends every coefficient to generic $q,t$. This proves (1) as a graded series and by convergence on the common domain.
