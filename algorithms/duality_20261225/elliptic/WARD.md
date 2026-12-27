# Ward equations in the defining eigenvalues

[Result](README.md) · [Operator](operator_moments.py) · [Finite calculation](CHECKS.md)

Let $X$ in this proof denote the alphabet of the $N$ reciprocal pairs of torus eigenvalues, augmented by the fixed entry one for $B_N$. The rank variable is $T=t^N$. On a symmetric polynomial $f(X)$ let $\tau_z$ replace the pair $z,1/z$ by $qz,1/(qz)$. The following equation uses both choices of $z$ in each moving pair. Define
$$
 A_z=\prod_{\substack{y\ {\rm moving}\\ y\ne z,1/z}}
 \frac{1-tzy}{1-zy}
 \begin{cases}
 (1-tz)/(1-z),& B_N,\\[2pt]
 (1-tz^2)(1-qtz^2)/((1-z^2)(1-qz^2)),& C_N .
 \end{cases}
$$
Then the normalized $u=v=p=0$ integral satisfies
$$
 E_{\epsilon,N}\left[\sum_{\substack{z\ {\rm moving}}}
 A_z(\tau_z-1)f\right]=0.
 \tag{1}
$$

Indeed, for a root monomial $s$ the density uses $(s;q)_\infty/(ts;q)_\infty$. Multiplication by $(1-ts)/(1-s)$ shifts its argument to $qs$. For $s=z^2$ two such shifts are needed. With $w=qz$ the shifted density times its coefficient is exactly the density at $w$ times $A_{1/w}$. To restore the unit circle, the inverse root factors in this product now start with $q/w$ times a unit eigenvalue, $q/w$ itself or $q^2/w^2$. Their denominator zeros lie strictly inside $|w|=|q|$ for $0<|q|,|t|<1$. Direct root factors have no poles in the annulus either. The inverse-eigenvalue term therefore cancels the subtraction after integration. This is the first Koornwinder difference equation specialized to the two root measures.

## Residues

Introduce formal variables $a_j$ and $F(z)=1+\sum_{\substack{j\ge1\\{\rm powers}}}a_jz^j$. The coefficient of $\prod_{j\ {\rm in}\ \lambda}a_j$ in $\prod_{y\in X}F(y)$ is the monomial symmetric function $m_\lambda(X)$. For this input define
$$
 L(z)=\frac{F(qz)F(1/(qz))}{F(z)F(1/z)}-1,\qquad
 H(z)=\prod_{y\in X}\frac{1-tzy}{1-zy},
 \qquad h_B(z)=\frac{1-z^2}{1-tz^2},\quad h_C(z)=\frac{1-qtz^2}{1-qz^2}.
$$
All manipulations are coefficientwise in the formal variables. The residue of $H(z)h_\epsilon(z)L(z)\,dz/z$ at each moving eigenvalue $z$ equals $-(1-t)A_z L(z)$. The apparent pole at the fixed entry cancels in $h_B$. At $qz^2=1$ the two arguments in the numerator of $1+L$ exchange, so $L$ vanishes.

At $tz^2=1$ each reciprocal pair contributes $t$ to $H(z)$ and the fixed entry contributes $-1/z$. Thus for a monomial $z^{-h}$ in $L$ the sum of the two extra residues for $B_N$ is
$$
 \frac{(t-1)T}{2t}\sum_{\substack{tz^2=1\\\text{two poles}}}z^{-h-1}
 =
 \begin{cases}
 (t-1)T t^{(h-1)/2},&h\ \text{odd},\\
 0,&h\ \text{even}.
 \end{cases}
$$
Include negative $h$ here. At zero use the ordinary power series for $H h_\epsilon$. The residue at infinity follows by inversion of $z$, replacing $q,t$ by $q^{-1},t^{-1}$ in the expansion at zero and multiplying it by $-T^2$ for $B_N$ or $-tT^2$ for $C_N$. These factors include the change of sign of $dz/z$. By (1) the expectation of the three remaining contributions multiplied by $\prod_{y\in X}F(y)$ vanishes.

## Matrix entries

For a nonempty partition $\lambda$ of length $r$ with multiplicities $m_j$ the coefficient of $\prod_{j\ {\rm in}\ \lambda}a_j$ in $F(qz)/F(z)$ is
$$
 z^{|\lambda|}\frac{(-1)^{r-1}(r-1)!}{\prod_{j\ge1}m_j!}
 \sum_{\substack{j\ge1\\{\rm part\ sizes}}} m_j(q^j-1).
$$
This follows from the geometric series. Split the multiplicities between this ratio and its copy at $q^{-1},z^{-1}$ to compute $L$. Split once more for the original product of $F$'s. Finally compute $m_\mu[z^k] H(z)$. For each target exponent list assign the positive parts of $\mu$ to distinct positions, treating equal parts as identical. Pad the other positions by zero. A strict increase has weight $1-t$, an equality weight one, a decrease weight zero. This is the direct expansion of the factors of $H$.

The resulting matrix, cleared by $(qt)^{|\lambda|}$, has coefficients in $\mathbb Z[q,t,T]$. At fixed rank the symmetric polynomials can be dependent. Equations (1) still hold for all their evaluations. The [triangular check](CHECKS.md) solves at generic rank. For each fixed $N$ the integral is already rational in $q,t$ by the same triangular identities whenever the diagonal survives specialization. More directly, its [virtual Koornwinder continuation](../macdonald/POLES.md) is rational in $T$ and regular at $T=t^N$ for generic $q,t$. Equation (1) extends to this continuation by its infinitely many physical specializations. Thus a polynomial identity for the solution at generic $T$ proves the claimed result at every rank, including removable singularities.
