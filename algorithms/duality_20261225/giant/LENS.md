# Equality of the first wrapping at independent weights

[Question](LENS_TEST.md) · [Orientifold expansion](README.md) · [Unrestricted moment check](lens.py) · [Rarefied beta integral](https://arxiv.org/abs/1609.00715v4)

For the full four-dimensional $\mathcal N=4$ index take the scalar weights $t,u,v$ and derivative weights $p,q$, with $tuv=pq$. The [length formula](LENGTH.md) continues the normalized indices in $\xi=t^{2N}$ at fixed $t$. We prove
$$
 [\xi]\frac{I_{SO(2N+1)}}{I_\infty}
 =[\xi]\frac{I_{USp(2N)}}{I_\infty}.
$$
There is no restriction on the transverse degree or relation among the fugacities beyond balancing. The coefficient concerns all parent ranks. It is the first term after the common limit, and alone does not fix the value at any finite rank.

## Three terms from the two groups

Put $s=t^{-1}$. Compute first with $|s|<1$ in the transformed integral. At plethystic power $n$ the [two letters](README.md#integral-and-parameters) on the adjoint and the opposite square are
$$
 \alpha_n=1-\frac{1-s^n}{2}(R_n+\widehat R_n),\qquad
 \beta_n=-\frac{1-s^n}{2}(R_n-\widehat R_n).
$$
Use $R_n=(1-p^n)(1-q^n)/[(1-u^n)(1-v^n)]$ and $\widehat R_n=(1+p^n)(1+q^n)/[(1+u^n)(1+v^n)]$. For a sequence $f_n$ write
$$
 \operatorname{PE}(f)=\exp\left(\sum_{\substack{n\ge1\\\text{plethystic powers}}}\frac{f_n}{n}\right).
$$
In this notation an argument displaying $n$ specifies the sequence. Use $\operatorname{CT}$ for the constant term on the unit circle. Define the common factor $F=\operatorname{PE}(\alpha_n+\beta_n)$ and the three integrals
$$
 \begin{aligned}
 A&=\operatorname{CT}_z(1-z)(1-z^{-1})
       \operatorname{PE}\big(\alpha_n(z^n+z^{-n})\big),\\
 B&=\operatorname{CT}_z
       \operatorname{PE}\big(\beta_n(z^n+z^{-n})\big),\\
 D&=\operatorname{PE}\big(((-1)^n-1)\alpha_n+((-1)^n+1)\beta_n\big).
 \end{aligned}
$$
In the positive orthogonal component the defining eigenvalues are $y,y^{-1}$, with $z=y^2$. Its exterior square is trivial. On the negative component the two eigenvalues are $1,-1$, so the exterior square gives $(-1)^n$ and the symmetric square gives $2+(-1)^n$. The symplectic projection uses the opposite sign and the Weyl factor $(1-z)(1-z^{-1})/2$. Thus (3) gives the two coefficients as
$$
 \frac{F}{2s}(B-D),\qquad \frac{F}{2}A .
$$
We need $B-sA=D$.

## A two-term beta integral

Write $\Gamma(z)=\Gamma(z;u,v)$ for the [elliptic gamma function](../parent/README.md#type-a-projection), and write $G(z)=\Gamma(z;u^2,v^2)$. The two parities of the oscillator lattice give
$$
 E(z)=G(z)G(uvz),\qquad O(z)=G(uz)G(vz),\qquad E(z)O(z)=\Gamma(z).
$$
Both functions invert under $z\mapsto uv/z$. Products over both signs are indicated by $z^{\pm1}$. The duplication identity is
$$
 E(z^{\pm2})=E(z^{\pm1})E(-z^{\pm1})O(z^{\pm1})O(-z^{\pm1}).
$$
Indeed $\Gamma(z)\Gamma(-z)=G(z^2)$ and $G(uvz^2)G(uv/z^2)=1$.

The two constant terms above become
$$
 \begin{aligned}
 A&=\operatorname{CT}_z\frac{E(sz^{\pm1})O(pz^{\pm1})O(qz^{\pm1})}{E(z^{\pm1})},\\
 B&=\operatorname{CT}_z\frac{O(sz^{\pm1})E(pz^{\pm1})E(qz^{\pm1})}{O(z^{\pm1})}.
 \end{aligned}
$$
For example at power $n$ suppress the powers on $s,p,q,u,v$. The even and odd lattice sums are
$$
 e=\frac{1+uv}{(1-u^2)(1-v^2)},\qquad
 o=\frac{u+v}{(1-u^2)(1-v^2)}.
$$
The coefficient of either Laurent mode in the two logarithms, before division by $n$, is respectively
$$
 \begin{aligned}
 (s-pq-1+uv)e+(1-s)(p+q)o&=\alpha_n-1,\\
 (s-pq-1+uv)o+(1-s)(p+q)e&=\beta_n.
 \end{aligned}
$$
Here $spq=uv$, and the $-1$ on the first line includes the Weyl factors.

Use Spiridonov, equations (16), (24), (26) and Theorem 2, formula (41), with rarefaction two, $\epsilon=0$ and nomes $u,v$. For the normalized function $\Gamma^{(2)}(x,m;u,v)$ the only labels needed are
$$
 \begin{array}{c|ccccc}
 m&-2&-1&0&1&2\\ \hline
 \Gamma^{(2)}(x,m;u,v)&-xE(x)/u&O(x)&E(x)&O(x)&-xE(x)/v .
 \end{array}
$$
Take the six continuous weights and discrete labels
$$
 (s,0),\quad(p,1),\quad(q,-1),\quad(1,1),\quad(-1,0),\quad(-1,-1).
$$
Their product of weights is $uv$ and the sum of labels is zero. At discrete integration label zero, duplication cancels three factors against the denominator, leaving the integrand of $A$. At label one it leaves that of $B$ multiplied by
$$
 \frac{(-pz/v)(-q/(uz))(-z/v)(1/(uz))}
 {(-z^2/v)(-1/(uz^2))}=-\frac1s .
$$
The integral side of (41) is $C(A-B/s)/2$ with $C=(u^2;u^2)_\infty(v^2;v^2)_\infty$, where $(x;x)_\infty=\prod_{j\ge1}(1-x^j)$.

On the evaluation side, the two labels $\pm2$ give $(-p/v)(q/u)=-1/s$. The first three weights paired among themselves give $1/[E(s)O(p)O(q)]$ by inversion. The last three give $\Gamma(-1)O(1)=1/2$, since
$$
 2\Gamma(-1)=\prod_{j\ge1}(1-u^{2j-1})(1-v^{2j-1})=1/O(1).
$$
The nine cross pairs therefore yield the full evaluation
$$
 -\frac{1}{2s}
 \Gamma(-s)\Gamma(-p)\Gamma(-q)
 \frac{O(s)E(p)E(q)}{E(s)O(p)O(q)}
 =-\frac{C}{2s}D .
$$
For the last equality take the logarithm after dividing the gamma product by $C$. With the same suppressed powers its coefficient times $n$ is
$$
 (-1)^n\big(s-pq+(1-s)(p+q)\big)(e+o)
 +\big((1-s)(p+q)-s+pq\big)(e-o)
 +\frac{u^2}{1-u^2}+\frac{v^2}{1-v^2}.
$$
Subtract $((-1)^n-1)\alpha_n+((-1)^n+1)\beta_n$ and restore the powers. The remainder is
$$
 \sum_{\substack{x\in\{u,v\}\\\text{nomes with multiplicity}}}
 \left((1+(-1)^n)\frac{x^n}{1-x^n}-\frac{x^{2n}}{1-x^{2n}}\right).
$$
It cancels after summation with weight $1/n$ by writing the first term at $n=2j$. Thus $B-sA=D$.

## Contours and continuation

Approach the last three weights radially with moduli $\rho<1$ and replace $q$ by $q/\rho^3$ to maintain balance. Start with all five moduli $|s|,|p|,|q|,|u|,|v|<1$ and generic nonzero parameters. At each discrete label there is at most one even pair $E(\rho z^{\pm1})$ or $E(-\rho z^{\pm1})$ at each endpoint. Its singular part is bounded after including the zero of $1/E(z^{\pm2})$, since $|1-z|^2/|1-\rho z|^2\le1/\rho$ on the circle, also with $z$ replaced by $-z$. All remaining factors are uniformly bounded there. Dominated convergence gives precisely the two unit-circle constant terms. No endpoint residue is discarded.

Scale $p,q,u,v$ together toward zero. At each order the only infinite mode sum in $A$ comes from the base $s$. Its rational constant terms are
$$
 \operatorname{CT}_z z^j
 \frac{(1-z)(1-z^{-1})}{(1-sz)(1-s/z)}
 =\frac{1}{1+s}
 \begin{cases}2,&j=0,\\-(1-s)s^{|j|-1},&j\ne0.\end{cases}
$$
This gives coefficientwise rational continuation in $s$ to the parent chamber. The checks in [lens.py](lens.py) compare both coefficients separately with [unrestricted finite moments](MOMENTS.md). The disconnected term is essential even at zero transverse degree, where $B=1$, $A=2/(1+s)$ and $D=(1-s)/(1+s)$.
