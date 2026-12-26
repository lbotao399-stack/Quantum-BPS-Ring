# The two orders of a weak-coupling splitting

[Question](../CUSP_POWER_TEST.md) · [Exponential rate](CUSP.md) · [Physical charge](../connection/README.md) · [Flags](../connection/RANKS.md) · [Controls](powers.py)

Use the hypotheses of [the periodic problem](CUSP.md), now with a uniformly positive limiting radial form. In the complete weak cluster of undeformed $\mathcal N=4$ Yang–Mills use the physical word coordinates of [the current calculation](../connection/CONTACTS.md). There are two integer labels for a positive energy. The first is an order $k$ at the puncture in $z=e^{-2\pi\mathrm i\bar\tau}$. The second depends on the minus-dot grades $i,j$ of a source and target **after** eliminating all preceding orders. With $g=g_{\rm YM}$ and $y=\operatorname{Im}\tau$, the result under the finite weak inputs below is
$$
 \boxed{\displaystyle
 \lim_{y\to\infty}
 \frac{\Delta}{g^{\,2(1+j-i)} e^{-4\pi k y}}
       \ \in\ (0,\infty),\qquad k\ge0 .}                              \tag{1}
$$
Here $\Delta$ is a positive eigenvalue of $2\{Q,Q^\dagger\}$ with its ordered position fixed. The limit is uniform in the theta angle. At $k=0$ the exponents reproduce the ordered perturbative calculation. At $k>0$ a negative power of $g$ is possible. No expansion in instanton sectors is assumed.

## How many weak coefficients are needed?

Use the absorbed connection $A$ of [the projected equation](CHIRAL.md#projection-through-a-crossing). Put
$$
 \mathcal D=\frac{4y}{\mathrm i}\partial_\tau,\quad
 B=\frac{4y}{\mathrm i}A,\qquad
 B_0=e-\frac{n_++n_-}{2},\qquad S=g^{-B_0}.
$$
Here $e=2J_L$ and $n_\pm$ are the two dotted counts. Then $\mathcal D g=g$ and $\mathcal D S=-B_0 S$. Work at fixed dotted magnetic weight, so a shift $s=j-i$ changes both counts by $s$. For a neutral block $T_s$ preserving $e$ we have $S^{-1}T_s S=g^{-s}T_s$. For a charge block lowering $e$ by one the multiplier is $g^{-1-s}$.

Assume uniformly for some $\epsilon>0$
$$
 \|B-B_0\|+\|S^{-1}(B-B_0)S\|=O(g^\epsilon),\qquad
 \lim_{y\to\infty}S^{-1} Q S=C_0,\qquad
 C_0=\frac1{4\pi}
 \sum_{\substack{n\ge0\\\mathrm{ordered\ kernels}}}
       \left(-\frac{\mathrm i}{8\pi}\right)^n Q_n .                     \tag{2}
$$
The $Q_n$ here use the compact colour metric. For example let $d$ be the largest nonnegative neutral shift possible in the chosen finite spaces. A uniform expansion of the scaled cap through power $d$ with remainder $O(g^{d+1})$ suffices for the first bound. Indeed at positive power $m$ the [cap count](../connection/CONTACTS.md#positive-orders) gives $|s|\le m-2$. In a nonnegative charge shift $s$ only the terms through power $1+s$ are needed with remainder $o(g^{1+s})$, using the [maximal current coefficient](../connection/README.md). For negative shifts the vanishing of the free charge suffices. These are finite asymptotic requirements on actual matrices, stronger than identities of formal coefficients alone.

## Removing the connection without changing the limiting metric

After the singular frame $S$ the scaled connection is $E=S^{-1}(B-B_0)S$. With $D=2\mathrm i\partial_\tau$ we have $\mathcal D=-2y D$. We solve
$$
 DU=\frac{EU}{2y},\qquad
 U=1+O(g^\epsilon),\qquad S U S^{-1}=1+O(g^\epsilon).
 \tag{3}
$$
Both bounds matter. A small error in a singular frame alone could be amplified by the return to physical coordinates.

Use the inverse $K$ of the nonconstant angular modes in [equation (2) of the periodic construction](CUSP.md#a-periodic-frame-of-polynomial-growth). For decaying sources take
$$
 \mathcal L f=Kf-\int_y^\infty\langle f\rangle(t)\,dt,\qquad
 U=1+\mathcal L\!\left(\frac{EU}{2y}\right).
$$
On the end $y\ge Y$ take the larger of the uniform norms of $U$ and $SUS^{-1}$. This is a submultiplicative norm, and both norms of $E$ at height $t$ are bounded by a constant times $t^{-\epsilon/2}$ by (2). To bound the integral after conjugation at the output height $y$, consider a shift $s$ in the product $EU$ at height $t$.

* For $s\ge0$ use its unscaled bound, since $g(y)^s\le1$ on a sufficiently small end.
* For $s<0$ use its conjugated bound at $t$, multiplied by $(y/t)^{|s|/2}$. This is at most one when $t\ge y$. For $t<y$ it is at most $(1+|y-t|)^{|s|/2}$ for $Y\ge1$.

The second case with $t<y$ only occurs in the exponentially decaying part of $K$. Its kernel bound absorbs this fixed polynomial and the ratio of the source weights $(y/t)^{1+\epsilon/2}$. Thus the mean integral has both bounds by a constant times $y^{-\epsilon/2}$, and the other modes by a constant times $y^{-1-\epsilon/2}$, times the chosen norm of $U$. Finitely many block projections change only the constant. The linear operator in this equation consequently has norm less than one half for large $Y$, giving (3). The solution is smooth inside by the equation.

The full change $SU$ has zero connection. Hence
$$
 C(z)=U^{-1} S^{-1} Q S U,\qquad C(z)^2=0
$$
is periodic and antiholomorphic, bounded at infinity with limit $C_0$. It is holomorphic in $z$ **at zero**. With the regular, generally nonholomorphic, basis change $F_*=S U S^{-1}$ we obtain the exact equality
$$
 F_*^{-1} Q F_*=S C(z) S^{-1},\qquad
 (F_*^{-1} Q F_*)_{ji}=g^{1+j-i}C(z)_{ji}.                           \tag{4}
$$
Here regular means invertible with limit one. No convergence of a perturbative series for $F_*$ is claimed. Two such solutions of (3) differ by a matrix holomorphic in $z$ with value one at zero in the singular frame. Their induced maps at the first nonzero surviving order agree under the natural identifications. Equations (2)–(4) avoid the need to choose a complete formal asymptotic gauge or posit a transseries.

## Elimination in the right order

For an individual arrow of $C(z)$ retain the decreasing flags spanned by grades at least a given integer. Apply [the rectangular rank formula](../connection/RANKS.md#state-maps) to its constant coefficient. In flag-adapted bases reorder the matched indices together, carrying their grades with them. In these coordinates the matrix is
$$
 \begin{pmatrix}A&B'\\ D'&E'\end{pmatrix},
 \qquad A(0)=1,\qquad B'(0)=D'(0)=E'(0)=0.
$$
Split off the invertible block by analytic operations and replace the unmatched part by
$$
 z^{-1}\big(E'-D'A^{-1}B'\big).                                      \tag{5}
$$
On the source use the **induced** flag of the preceding kernel and on the target the **quotient** flag by the preceding image. They are the grades of the unmatched basis vectors. Repeat on (5), skipping identically zero arrows. When using all arrows of a complex, remove the matched ends on both sides. Nilpotence makes the incident arrows zero on the split pair. The induced filtration on the intermediate cohomology uses the kernel flag followed by the quotient flag. Computing one arrow at a time gives the same nonzero singular orders, since any additional adjacent boundary lies in the kernel and any adjacent closed target containing the image has the induced flag. No part of the lower map may be dropped before taking (5).

Every pivot found at step $k$ contributes $z^k$ in the analytic diagonalization. The operations at zero preserve the flags, including on the remaining spaces. The further analytic operations agree with their constant parts up to $O(|z|)$. Conjugation back by $S$ therefore gives changes of bases with finite invertible limits. Indeed the flag-preserving constants acquire only nonnegative powers of $g$ and retain invertible diagonal grade blocks. All other terms cost at most a fixed power of $1/g$ times $|z|$. Thus the resulting monomial of (4) has the two orders $(k,1+j-i)$, even if the second is negative.

For completeness, the limit in (1) follows from exterior powers. Sort all monomials by increasing $k$, then by increasing $1+j-i$. In the exterior power of degree $l$ divide the matrix by the product of the first $l$ monomials. Every nonzero term using a different set either tends to zero or has the **same** total powers of $z$ and $g$, so its angular phase cancels. The middle diagonal exterior matrix has a nonzero limit and both exterior basis changes have invertible limits. The metric and inverse converge. Its operator norm thus has a finite strictly positive limit. This norm before division is the product of the largest $l$ singular values. Taking successive ratios, then squaring and multiplying by two, proves (1) with multiplicities. This argument does not assign the coefficient from a matrix in a nonorthonormal frame without its metric.

## Two checks and a limitation

Take a matrix from source grades $(0,4)$ to target grades $(0,1)$ in (4),
$$
 C(z)=\begin{pmatrix}1&z\\z&0\end{pmatrix},\qquad
 Q_{\rm new}=\begin{pmatrix}g&g^{-3}z\\g^2 z&0\end{pmatrix}.
$$
The induced matrix in the second channel is $-z^2$. Its power of $g$ is $1+1-4=-2$. In unit metrics the product of the two gaps is $4g^{-2}|z|^4$ by the determinant, and the larger divided by $g^2$ tends to two. The smaller divided by $g^{-4}|z|^4$ therefore tends to two. There is no raw $z^2$ entry. Adding $z^2$ in the lower right of $C$ instead makes the smaller map identically zero.

For a competing-flag check take all entries of the constant matrix equal to one, source grades $(0,2)$ and target grades $(2,4)$. The first pivot is from grade two to two. A nonzero $z$ correction in just the upper left then gives a remaining pivot from zero to four with energy power ten. Testing only the grade of the changed entry would give six. [Independent minors](powers.py) check both examples, analytic changes of frame and higher cancellations.

Only actual nonzero coefficients of $C(z)$ on surviving pages can give these additional pairs. An arbitrary arrow between still available spaces can satisfy the charge equation at the level of finite matrices. The Ward equation and the filtrations do not supply that arrow in the gauge theory. The [weak exclusion tests](../level34/WEAK.md) and [terminal calculation](../terminal/RADIAL.md) already rule out such extra losses within their respective domains.
