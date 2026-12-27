# Finite-rank moments and their four Gaussian limits

[Statement](README.md) · [Length operator](LENGTH.md) · [Return to group integrals](GROUPS.md)

For $0<t<1$ use the monic Hall–Littlewood symmetric functions $P_\lambda$ of [Venkateswaran](https://arxiv.org/abs/1011.4734v2), section 2. A partition $\lambda$ has length $\ell$, with $m_i$ parts of size $i>0$ and $o$ odd parts counted with multiplicity. Put
$$
 \phi_j(t)=(t;t)_j=\prod_{i=1}^j(1-t^i),\qquad
 b_\lambda=\prod_{i>0}\phi_{m_i}(t),\qquad
 D_\lambda=\prod_{i>0}\phi_{\lfloor m_i/2\rfloor}(t^2).
$$
Only polynomials of even total degree enter the integrals. This ensures that $o$ is even. Partitions longer than the defining dimension give zero throughout.

## Finite moments

Let $p_n=\operatorname{Tr}U^n$ in the defining representation, with $U$ the group element. Include just the scalar measure
$$
 dU\exp\left(\sum_{\substack{n\ge1\\\text{plethystic powers}}}
     \frac{t^n}{2n}(p_n^2+\epsilon p_{2n})\right),
 \qquad
 \epsilon=+1\ \text{for }USp,\qquad \epsilon=-1\ \text{for }O.
$$
Here $dU$ is Haar probability. In the determinant sector multiply it by $\det U$. The integral of $P_\lambda$ is as follows. In the conditions on multiplicities the part sizes are positive.

| Group | Necessary multiplicities, otherwise zero | Integral |
|---|---|---|
| $USp(2N)$ | Every $m_i$ even | $1/[D_\lambda\phi_{N-\ell/2}(t^2)]$ |
| $O(d)$ | Every $m_i$ at odd $i$ even | $t^{o/2}/[D_\lambda\phi_{\lfloor(d-\ell)/2\rfloor}(t^2)]$ |
| $O(2N)$ with determinant | Every $m_i$ at even $i$ even | $t^{N-o/2}/[D_\lambda\phi_{N-\ell/2}(t^2)]$ |

For odd $d$ the first orthogonal integral also computes $SO(d)$ on these inputs, since multiplication by $-1$ exchanges the two components. For the determinant row, the condition together with even degree forces even $\ell$.

Here is the derivation. The symplectic row is corollary 6.3 of the reference, with the scalar vacuum factor $1/\phi_N(t^2)$ restored. For the orthogonal rows start with $t$ times the **symmetric** square in the exponential. This is precisely the normalized Koornwinder measure of theorems 5.1 and 5.2 on each component, times $1/\phi_d(t)$. Indeed the paired eigenvalues supply the extra denominators $1-t z_i^{\pm2}$. The fixed eigenvalues $1,-1$ of the negative even component supply the two factors at $\pm t$ and the fixed symmetric square supplies $[(1-t)^2(1+t)]^{-1}$. The vacuum normalization also follows from the invariant polynomials of a symmetric matrix. They have degrees $1,\ldots,d$. At a diagonal matrix with simple spectrum a sign reversal commutes with the matrix and reverses orientation, so there is no extra determinant invariant. The two component averages therefore agree before any insertion.

To return to the exterior square multiply by
$$
 \prod_{z\in\operatorname{Spec}U}(1-\alpha z)(1-\beta z),
 \qquad \alpha=-\sqrt t,\quad \beta=\sqrt t.
$$
The product includes fixed eigenvalues with their multiplicities. In the two theorems write $m_0=d-\ell$ for the zero padding. The first orthogonal moment after restoring the vacuum is
$$
 \frac{(-\alpha)^o}{\prod_{i\ge0}\phi_{m_i}(t)}
 \prod_{\substack{i\ge0\\i\ {\rm even}}} H_{m_i}(\alpha\beta;t)
 \prod_{\substack{i>0\\i\ {\rm odd}}} H_{m_i}(\beta/\alpha;t).
$$
Here $H_m$ is the Rogers–Szegő polynomial of (2.3) in that reference. For the determinant moment exchange the two parities, including the padded zeros, and replace $o$ in the numerator by $d-o$. This exchange follows also by adding a full column of height $d$ to $\lambda$, which multiplies the polynomial by the determinant. Use
$$
 \frac{H_m(-1;t)}{\phi_m(t)}
 =\frac{\mathbf1_{2\mid m}}{\phi_{\lfloor m/2\rfloor}(t^2)},
 \qquad
 \frac{H_m(-t;t)}{\phi_m(t)}
 =\frac1{\phi_{\lfloor m/2\rfloor}(t^2)}.
$$
Both evaluations follow by comparing the coefficients of $z^m$ in
$$
 \sum_{\substack{m\ge0\\\text{polynomial degrees}}}
 \frac{H_m(a;t)}{\phi_m(t)}z^m
 =\frac1{(z;t)_\infty(az;t)_\infty}.
$$
This proves the table including its floor functions.

## Removing the zero parts

For the three rows let $E_+,E_-,E_{\det}$ denote the functionals on the unpadded polynomials obtained by deleting the $\phi$ factor involving the dimension and, in the last row, the factor $t^N$. Values outside the allowed multiplicities are zero. With $s=t^{-1}$ we also need
$$
 E'_-(P_\lambda)=(-s)^\ell E_-(P_\lambda).
$$
All four are expectations for independent formal Gaussian power sums. This means their polynomial moments are obtained by expanding the exponential generating function for independent normal variables. The variance of $p_n$ is $n/(1-t^n)$. The respective means are
$$
 \begin{array}{c|cc}
 &p_{2n}&p_{2n-1}\\ \hline
 E_\epsilon&-\epsilon/(1+t^n)&0\\
 E'_-&1/(1+t^n)-2s^n&0\\
 E_{\det}&1/(1+t^n)-s^n&s^{(2n-1)/2}.
 \end{array}
$$

To check these moments use the Hall–Littlewood Cauchy identity (2.2) and the Warnaar identity, theorem 7.4 in the same reference. If $X$ is an auxiliary alphabet and $p_n(X)$ its power sums, the expectation of
$$
 \exp\left(\sum_{\substack{n\ge1\\\text{Cauchy powers}}}
  \frac{1-t^n}{n}p_n p_n(X)\right)
$$
is
$$
 \prod_{i<j}\frac{1-tX_iX_j}{1-X_iX_j}
 \prod_i\frac{(1-\alpha X_i)(1-\beta X_i)}{1-X_i^2}
$$
with the following parameters in the four cases.
$$
 E_+\colon(-1,1),\qquad
 E_-\colon(-\sqrt{t},\sqrt{t}),\qquad
 E'_-\colon(-\sqrt{s},\sqrt{s}),\qquad
 E_{\det}\colon(-\sqrt{s},\sqrt{t}).
$$
For $E_{\det}$ this specifies the extension to odd degrees, which never affects the integral. The first parameter choice kills every odd multiplicity. In the third choice use $H_m(-s;t)=(-s)^mH_m(-t;t)$ on the even part sizes. Thus the third functional has factor $(-s)^\ell$ relative to the second because the odd part sizes have even multiplicities and contribute $s^o$. Consequently, in the length-operator calculation the factor $(-1)^\ell s^{k\ell}$ is implemented by the third functional at power $k-1$. The last choice exchanges the two parity tests. Taking the logarithm of the product gives exactly the listed variances and means.

These calculations use finite polynomials before taking any expectation. No integration of a growing exponential at $s>1$ is required.
