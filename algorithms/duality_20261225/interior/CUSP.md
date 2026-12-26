# Which exponential can open a gap?

[Question](../CHIRAL_TEST.md) · [Local argument](CHIRAL.md) · [Coupling powers](POWERS.md) · [Formal sectors](../connection/SECTORS.md)

Write $\tau=x+\mathrm i y$ in the convention of the [chiral insertion](../connection/CONTACTS.md). Thus $2\pi x$ is the theta angle and $2\pi y$ the action of a basic self-dual core without its theta term. Take the finite radial problem at a fixed set of conserved charges. Suppose on a whole end $y\ge Y_0$ that

* all small pairs are on a smooth finite cluster with a smooth frame of period one in $x$,
* its charge $Q$ satisfies $\partial_\tau Q=QA-AQ$ with the scalar current term absorbed as in [the cluster equation](CHIRAL.md#projection-through-a-crossing), and the periodic matrix $A$ satisfies $\|A\|\le C/y$ uniformly,
* the matrix norm of $Q$ and those of the radial metric and its inverse grow at most polynomially in $y$, uniformly in the angle.

One can equivalently use a uniform spectral bound on the cluster and the two metric bounds to get the charge bound by positivity. These are extra assumptions at the end. Pointwise asymptotics on a ray do not by themselves give them.

For each strictly positive gap $\Delta$ of $2\{Q,Q^\dagger\}$ smaller than every power of $1/y$ at infinity, its ordered position among the positive eigenvalues has
$$
 \boxed{\displaystyle
 \lim_{y\longrightarrow\infty}-\frac{\log\Delta}{y}
       =4\pi k,\qquad k\in\mathbb Z_{>0}.}                             \tag{1}
$$
The limit is uniform in $x$. The dimension of the exact kernel is constant on a possibly smaller end. Neither an instanton expansion nor electric–magnetic duality enters the argument.

## A periodic frame of polynomial growth

Set $D=2\mathrm i\partial_\tau=\partial_y+\mathrm i\partial_x$ and $B=2\mathrm i A$ in this section. Use $\langle f\rangle$ for angular average with measure $dx$ on $[0,1]$. Let $K$ solve $D K f=f-\langle f\rangle$ with zero mean. For Fourier coefficient $f_n(y)$ in the basis $e^{2\pi\mathrm i nx}$ take
$$
 (K f)_n(y)=
 \begin{cases}
 -\int_y^\infty e^{-2\pi n(s-y)} f_n(s)\,ds,& n>0,\\
 \int_Y^y e^{-2\pi |n|(y-s)} f_n(s)\,ds,& n<0,\\
 0,&n=0 .
 \end{cases}                                                         \tag{2}
$$
Here $Y\ge Y_0$ will be chosen large. This inverse is bounded in uniform norm. Indeed at separation $u=|s-y|>0$ the one-sided angular kernel is, up to sign,
$$
 \frac{e^{-2\pi u\pm2\pi\mathrm i x}}{1-e^{-2\pi u\pm2\pi\mathrm i x}}.
$$
For $0<u\le1$ its absolute value is bounded by a constant divided by $(u^2+\operatorname{dist}(x,\mathbb Z)^2)^{1/2}$. The angular integral is bounded by a constant times $1+|\log u|$. For $u\ge1$ it is bounded by a constant times $e^{-2\pi u}$. These integrable bounds justify convolution and the equation in distributions. They also give boundedness for each norm $\sup y^\nu\|f\|$ with fixed $\nu\ge0$ and $Y\ge1$, since $y^\nu/s^\nu\le(1+u)^\nu$.

First solve
$$
 V=1+K\big(-BV+V\langle BV\rangle\big).
$$
On $\|V-1\|_\infty\le1/2$ the Lipschitz constant of the expression inside $K$ is at most $4\|B\|_\infty$. Its norm is at most $15\|B\|_\infty/4$. Thus a sufficiently large $Y$ gives a contraction of this ball. The mean of $V$ is one and the mean of the source is zero. Writing $b(y)=\langle BV\rangle$ gives
$$
 DV=-BV+Vb,\qquad
 \frac{dW}{dy}=-bW,\quad W(Y)=1,\qquad
 U=VW,\quad DU=-BU .
$$
The matrices $V,V^{-1}$ are uniformly bounded. Since $\|b(y)\|\le 3C/y$, integration gives $\|W^{\pm1}\|\le(y/Y)^{3C}$ for the operator norm. The periodic invertible solution $U$ has both bounds by a power of $y$. The equation for $V$ has a locally bounded right side. Interior first-order elliptic regularity gives locally integrable weak first derivatives of $V$ in every finite $L^p$ with $p>1$. The product rule with the locally Lipschitz $W$ is therefore valid. Smoothness of $U$ inside follows by local elliptic regularity for $DU=-BU$.

## Extension to the puncture and the rate

The periodic matrix $U^{-1}QU$ is antiholomorphic in $\tau$ by its equation. It is consequently a single-valued holomorphic matrix in
$$
 z=e^{-2\pi\mathrm i\bar\tau}=e^{-2\pi y}e^{-2\pi\mathrm i x}.
$$
Its entries grow at most as a power of $|\log |z||$. Cauchy's bound on every negative Laurent coefficient tends to zero on circles shrinking to the origin. The entries therefore extend holomorphically there.

Use [analytic elimination](CHIRAL.md#order-of-an-interior-gap) at $z=0$. The nonzero diagonal entries are $z^k$ with nonnegative integer $k$. There are no further rank changes sufficiently near zero for $z\ne0$. The two bounding powers from the frame and the metric imply for suitable constants $C_1,C_2>0$ and finite $M$
$$
 C_1 y^{-M} e^{-4\pi k y}\ \le\ \Delta\
       \le C_2 y^M e^{-4\pi k y}.
$$
The assertion follows since $k=0$ has a polynomial lower bound. The same logarithmic limit holds for the operator without the overall two. A gap from an exact perturbative zero cannot start at just $e^{-2\pi y}$. The leading permitted exponential has action $16\pi^2 k/g_{\rm YM}^2$ in basic units and $32\pi^2 k/g_{\rm YM}^2$ with the specified orthogonal defining trace. The square arises from taking a positive eigenvalue of the anticommutator. The **charge** can have a first-order $z$ arrow.

In the [signed windows](README.md) where the weak-ray counts already exclude every further loss, a whole uniform weak end now has those state dimensions. Combine constancy there with one intersecting weak tail. Away from the windows the rate test constrains a possible loss without establishing one. An instanton correction to an already positive eigenvalue is different. For example a single arrow $1+z$ gives $2+4e^{-2\pi y}\cos(2\pi x)+2e^{-4\pi y}$ in unit metrics, fully consistent with (1).

## Dependence on the hypotheses

Use a two-term complex with a single scalar arrow $Q u=f v$ and zero action on $v$.

* Allow a phase under theta period. With trivial connection, $f=e^{-2\pi\mathrm i\alpha\bar\tau}$ for positive nonintegral $\alpha$ gives rate $4\pi\alpha$. Gauging the phase away changes the connection and need not preserve the stated bound. For a known integer period $p$ use the coordinate $e^{-2\pi\mathrm i\bar\tau/p}$ instead. This distinction can matter for line or flux sectors.
* With period one and unit metrics set $f=e^{-\lambda y}$ for $\lambda>0$. Then $A_{\rm in}-A_{\rm out}=\mathrm i\lambda/2$ solves the charge equation but violates the decay of the connection. The rate is $2\lambda$.
* With period one, $f=z$, $A=0$, and $\|u\|^2=1,\ \|v\|^2=e^{2\pi y}$, the gap is $2 e^{-2\pi y}$. This form violates the metric bound. Shrinking the target norm exponentially instead violates the inverse bound.

These controls are finite complexes. They do not give a Yang–Mills matrix element. For a different theory one needs its physical periodicity, the corresponding chiral Ward equation, the complete finite cluster and the uniform bounds. A varying exactly marginal parameter without that equation does not suffice.
