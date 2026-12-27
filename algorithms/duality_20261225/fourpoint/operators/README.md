# S-duality of the integrated matrix with two arbitrary chiral polynomials

[Duality tests](../../README.md) · [Stress-tensor calculation](../README.md) · [Instanton poles](POLES.md) · [Selection rules](PAIRS.md) · [Determinants](GIANT.md) · [Checks](CHECKS.md)

Consider four-dimensional $\mathcal N=4$ Yang–Mills. Insert a chiral half-BPS polynomial at the north pole and an antichiral one of the same dimension at the south pole. Differentiate twice in the physical mass of the adjoint hypermultiplet at mass zero. This gives the integrated correlator with two stress-tensor multiplet insertions in the prescription below. With the insertions specified below the complete **matrix**, including every instanton number, transforms under
$$
 (G,\tau)\ \longmapsto\ ({}^LG,-1/(n_{\mathfrak g}\tau)).
$$
Here ${}^LG$ exchanges roots and coroots, and $n_{\mathfrak g}$ is the long to short squared-length ratio. The calculation uses the localized instanton integrals without assuming the transformation. It concerns local polynomials, independently of the global form.

* The [direct contours](POLES.md) cover defining traces in $U(N),SU(N),SO(2r+1),USp(2r)$ and $SO(2r)$.
* The [geometric measure](NASH.md) covers **every invariant polynomial in every simple algebra**. Its physical identification at singular instantons is an additional input. The [contact variety formula](CONTACT.md) computes its matrix, including the fifth-degree generator of $E_6$.
* For [one Pfaffian times even traces](PFAFFIAN.md) the raw virtual Euler ratio adds the sum of reciprocal divisors at each charge on the odd sector. Removing that term agrees with the geometric measure and with independent symmetry tests in $D_3,D_4$.

For example, take the Schur polynomials on the squared Cartan eigenvalues at rank four. Take input $(2)$ and output $(1,1)$ and divide the off-diagonal matrix element by the free squared norm of the **output**, as for the coefficient of a linear operator. The connected mass responses satisfy
$$
 C_{USp(8)}(\tau)=C_{SO(9)}(2\tau)=C_{SO(9)}(-1/(2\tau)).
$$
After removing the corresponding positive instanton exponent, the constant weak coefficient at charge one for $SO(9)$ and charge two for $USp(8)$ is $2145/4096$. All odd charges vanish for this entry of $USp(8)$. The [general rule](PAIRS.md) decides the support of the Fourier series before evaluating a single contour.

## What is fixed at the poles

Use $y=\pi\operatorname{Im}\tau$ and the [Gaussian and long-root conventions](../ZERO.md). At mass zero remove from each insertion its full orthogonal projection on smaller degrees in the sphere Gaussian measure. Keep these subtraction coefficients fixed when differentiating in mass. Write $f,g$ for the resulting polynomials, of common leading degree $d>0$. Strip the known powers of the common Gaussian scale from each operator, so that the massless inner product $\langle g,f\rangle$ is independent of coupling. Use the corresponding complex conjugate coefficients at the opposite pole.

With $\langle\,\rangle_m$ the normalized sphere integral, compute the second derivative at zero of
$$
 \langle\overline g\, f\rangle_m-
 \langle\overline g\rangle_m\langle f\rangle_m .
$$
At mass zero both one-point functions vanish and the odd mass derivatives vanish. For a polynomial product use **one composite insertion per pole**. Thus a product of source derivatives acts on the pole factor in the partition function before forming the connected two-point function. Taking a separate connected cumulant of every trace would give a different quantity. See [Paul–Perlmutter–Raj, (2.14)–(2.22)](https://arxiv.org/abs/2209.06639), [Brown–Wen–Xie, (2.22)–(2.26)](https://arxiv.org/abs/2303.13195) and [Brown–Dorigoni–Wen, (7)–(9)](https://arxiv.org/abs/2603.20083). On a diagonal divide by the free norm to obtain the ratio in (7). We work bilinearly so no division by an off-diagonal zero is needed.

The physical inputs are the supersymmetric sphere prescription with its contact terms, Gaussian subtraction, the usual localization measures and the universal-bundle insertion [(1)](POLES.md) including its use on the signed contours. In particular the claim for orthogonal and symplectic higher sources is a theorem for these specified insertions. A different extension introducing new poles or changing the residues on a smooth resonance would require a new comparison. Neither the unintegrated four-point function nor a change of local supercharge is determined here.

## Orthogonal projection in one root direction

Let $P(b)$ be the discriminant in $b=\sqrt{2yn_{\mathfrak g}}\,a$ and $f_d$ the leading homogeneous polynomial in these coordinates. Multiplying by $P$ converts the invariant Gaussian inner product into the alternating one with weight $e^{-|b|^2}$. The normal-ordered polynomial times $P$ is
$$
 \exp(-\partial_b^2/4)\big(P(b)f_d(b)\big).
$$
Indeed the Gaussian heat operator gives the monic Hermite polynomials. It preserves alternation and the lower terms are divisible by $P$. Every alternating polynomial is of this form before projection. Use the full Cartan, or the trace-zero hyperplane in type $A$. This proves orthogonality to all lower polynomials. In type $D$ the even and odd parts are mutually orthogonal by a single sign flip.

For each positive root $\alpha$ expand in the parallel variable $\sqrt{n_\alpha y}\,\alpha\cdot a$. Only odd Hermite levels $n$ occur. The perpendicular degrees are exactly $|\Delta^+|+d-n$ and hence different $n$ cannot pair, even if the other parallel variable is translated. Denote by $w_n(g,f)$ the resulting pairing at level $n$ summed over positive roots of **one length**, dividing by the Gaussian norm of $P$ squared. For the same orbit set
$$
 c_n=w_n(g,f)-\langle g,f\rangle w_n(1,1),\qquad
 \sum_{n\ {\rm odd\ levels}} c_n=0.                       \tag{3}
$$
The second term comes from the vacuum denominator. The sum is finite. Equivalently scale the Cartesian component in the root direction by $z$ on the top polynomial $P f_d$, sum over this orbit of positive roots, and pair its $z^n$ coefficient in the top oscillator degree with $P g_d$. This gives $w_n(g,f)$. Only the top degree of the substitution enters.

In the [pole calculation](POLES.md) or its [geometric extension](NASH.md) all terms of lower degree vanish against $g$. The constant times $f$ cancels against the vacuum derivative. In the shifted terms we have precisely the same translated discriminant as [in the vacuum transform](../UNITARY.md#reduction-to-one-coordinate), now multiplied by the **translated** $f$. Its perpendicular coefficients are unchanged. Hence the same one-variable transform applies separately to each of (3), including the derivative of the entire shifted polynomial. The Hermite quotient from polynomial division has smaller degree than the testing Hermite polynomial, exactly as in the vacuum calculation. The two-point orthogonality at the inactive pole is essential to this step.

## The complete lattice

Write $D=t\partial_t$ and use the orbit's weights (3). Its kernel and its contribution at argument $\sigma=n_\alpha\tau$ are
$$
 \begin{aligned}
 K(t)&=2(D+\tfrac12)
 \sum_{n\ {\rm odd\ levels}}c_n\frac{(t-1)^n}{(t+1)^{n+1}},\\
 C(\sigma)&=\sum_{(m,n')\in\mathbb Z^2}
 \int_0^\infty K(t)
 e^{-\pi t|m+n'\sigma|^2/\operatorname{Im}\sigma}\,dt .
 \end{aligned}                                               \tag{4}
$$
Add the long and short terms where both are present. This kernel is taken **before** the coupling Laplacian. It satisfies $K(1/t)=tK(t)$, vanishes at least linearly at zero and decays at least quadratically at infinity by (3). These bounds justify absolute convergence of the lattice integral. Its integral with $dt/\sqrt t$ vanishes by differentiation.

Poisson summation on $m$ gives the nonzero Fourier modes directly from [(6) of the one-coordinate transform](../UNITARY.md#lattice-comparison-before-the-laplacian). Explicitly put $Y=n_\alpha y$. At positive charge $k$ remove the factor $e^{2\pi i k\tau}$. This orbit contributes
$$
 2\sqrt{Y/\pi}
 \sum_{\substack{p,q>0\\pq=k/n_\alpha}}
 \int_0^\infty e^{-Y(q^2t+p^2/t-2pq)}
 K(t)\frac{dt}{\sqrt t}.                                  \tag{5}
$$
A sum over no divisors is zero. The opposite orientation exchanges the pole insertions. In a real polynomial basis the answer is symmetric. The complex extension uses the Hermitian pairing.

For the zero mode set $I(x)=e^{-x}\sum_{n\ {\rm odd\ levels}}c_n L_n(2x)$ with $L_n$ the ordinary Laguerre polynomial. Its Laplace transform is the sum in (4). Thus $K$ is the Laplace transform of $-I-2xI'$. Poisson summation leaves the two axes and their common origin contributes zero. Invert $t$, integrate the Laplace kernel against $t^{-1/2}\exp(-j^2Y/t)$ and integrate by parts in $x$. This gives
$$
 \begin{aligned}
 4\sqrt{Y/\pi}\sum_{j>0\ {\rm axis\ points}}
   \int_0^\infty e^{-j^2Yt} K(t)\frac{dt}{\sqrt t}
 &=-8Y\sum_{j>0\ {\rm axis\ points}} j
 \int_0^\infty e^{-2j\sqrt{Yx}} I(x)\,dx\\
 &=-4\int_0^\infty\frac{\omega\, I(\omega^2/Y)}{\sinh^2\omega}\,d\omega .
 \end{aligned}
$$
The last integral is precisely the twice differentiated one-loop determinant after (3), by the [oscillator cosine matrix element](../ZERO.md#kernel). The integrals converge since $I(0)=0$. This verifies the zero mode without reconstructing it from duality.

For a single stress-tensor pair of quadratic insertions, $\partial_\tau\partial_{\bar\tau}\log Z|_{m=0}=\dim\mathfrak g/(8(\operatorname{Im}\tau)^2)$. Multiplying the diagonal response by $\dim\mathfrak g/8$ therefore gives the [previous stress-tensor observable](../README.md) for the simple groups.

## Duality and scope

In the Euclidean identification of the Cartans, root lines and the alternating Gaussian polynomial agree for dual algebras, up to a scalar cancelled by its norm. Match the leading polynomials in the normalized Cartan coordinates. In particular the same homogeneous trace recipes match for $B,C$, with the constant zero eigenvalue absent from all positive-degree traces. The long and short coefficients (3) exchange, and each individual lattice has $C(\sigma)=C(-1/\sigma)$ by relabelling the integers. This proves the stated transformation even when one of the two lattices vanishes identically.

Only perturbative and ordinary instanton terms of the localized partition function were used. There is no additional Fourier contribution for this family in that prescription. Nonzero entries with ordinary instantons test the coupling transformation, without deciding the [unintegrated rank-four product line](../../contour/FOURIER.md).
