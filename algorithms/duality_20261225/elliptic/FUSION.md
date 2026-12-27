# A determinant with a pair residue

[Proposed rank factor](DET_TEST.md) · [Stable integral](STABLE.md) · [Shift identity](SHIFTS.md)

Use $r=q/t$ and the determinant $Z$ and weights $W$ of the [determinant test](DET_TEST.md), with independent $q,t$. For $2m$ entries define
$$
\begin{aligned}
 D(A;z)&=\sum_{\substack{I\sqcup J=A\\ |I|=|J|=m}}
 W(I,J)\prod_{x\in I}(1-zx)\prod_{y\in J}(1-rzy),\\
 \Phi_z(A)&=
 \frac{(-q^2t^3)^{-\binom m2}D(A;z)}
 {\prod_{\{x,y\}\subset A}(x-ty)(x-y/t)},\\
 H(u)&=\frac{(1-u/q)(1-ru)}{(1-u)(1-u/t)}=H(t/u),\qquad
 F_z(u)=(1-tzu)(1-rzu).
\end{aligned}
$$
Both empty functions are one. Set them to zero at odd cardinality. The unordered pair factor is symmetric. Use ordinary residues in $x$, i.e. coefficients of $(x-ta)^{-1}$. Then
$$
 \boxed{\displaystyle
 \operatorname{Res}_{x=ta}\Phi_z(A,x,a)=
 \frac{t(1-q)}{t-1} F_z(a)\prod_{u\in A} H(u/a)\ \Phi_z(A).}
 \tag{1}
$$

## Direct calculation

Put $G(x,y)=(x-ty)(x-qy)$. For fixed $x\in I$ expand the determinant along its row,
$$
 Z(I,J)=
 \sum_{y\in J} Z(I\setminus x,J\setminus y)
 \prod_{b\in J\setminus y}\frac{G(x,b)}{y-b}
 \prod_{u\in I\setminus x}\frac{G(u,y)}{x-u}.
$$
The alternating numerator is divisible by both Vandermondes. In each variable $Z$ has degree at most $m-1$. In $D$ the only remaining possible poles are simple diagonals. The sum is symmetric, so all such poles cancel. The degree of $D$ in one variable is at most
$$
 (m-1)+2(m-1)+m+1=4m-2.
$$
At $z=0$ drop the last one. Thus $\Phi_z$ has only simple pair poles, is bounded at infinity in any one variable, and $\Phi_0$ decays there. Scaling all arguments by $s$ gives $\Phi_z(sA)=s^{-m}\Phi_{sz}(A)$.

At $x=ta$ a nonzero numerator requires $x\in I,\ a\in J$. Only their mutual contraction survives in the expansion. Their pair gives
$$
 \left.\frac{(a-rx)(a-tx)}{(a-x)(x-a/t)}\right|_{x=ta}
 =\frac{t(1-q)}{t-1}.
$$
For a remaining entry $u\in I$ the factor, after division by both pair factors, is
$$
 \left.
 \frac{G(u,a)}{x-u}
 \frac{(u-tx)(x-tu)(a-ru)(a-tu)}
 {(a-u)(u-tx)(u-x/t)(u-ta)(u-a/t)}
 \right|_{x=ta}=-tq H(u/a).
$$
For $b\in J$ it is
$$
 \left.
 \frac{G(x,b)}{a-b}
 \frac{(b-ta)(a-tb)(b-rx)(b-tx)}
 {(b-x)(b-tx)(b-x/t)(b-ta)(b-a/t)}
 \right|_{x=ta}=t^2q H(b/a).
$$
Their constants cancel the change of the normalization, giving (1). In particular the **cleared** function at $a,ta$ vanishes with any third entry
$$
 qa,\quad ta/q,\quad a/t,\quad t^2a .
$$
The first two follow from $H$, the last two from the unused pair factors. Also $\Phi_1(A,1,t/q)=0$. Indeed the entry $1$ must lie in $J$, the entry $t/q$ in $I$, and then their cross factor vanishes.

## Consecutive powers

Write $S_n=(1,q,\ldots,q^{n-1})$, including $S_0=\varnothing$. At even $n\ge2$,
$$
\begin{aligned}
 \frac{\Phi_1(S_n)}{\Phi_1(S_{n-2})}
 &=\frac{(q^{n-1}-t)(q^n-t)}{q^{n-2}t(t-q)},\\
 \frac{\Phi_0(S_n)}{\Phi_0(S_{n-2})}
 &=\frac{t(1-q^{n-1})(1+q^{n/2})(1-tq^{n/2-1})}
 {q^{n-2}(t-q)(1-tq^{n-2})(1-tq^{n-1})}.
\end{aligned}
\tag{2}
$$
Indeed as a function of the last argument $x$ in $\Phi_z(S_{n-1},x)$, all potential poles except $tq^{n-2}$ and $1/t$ disappear by (1) and the neighbouring powers of $q$. Put $c=t(1-q)/(t-1)$, $u=q^{n-2}$ and
$$
 A_j=\prod_{i=1}^j H(q^{-i})=
 \frac{(1-q^{j+1})(1-t)}{(1-q)(1-tq^j)} .
$$
For $z=1$ the lower residue vanishes by $F_1(1/t)=0$. The value at $t/q$ vanishes, so the quotient by $\Phi_1(S_{n-2})$ is
$$
 \frac{c F_1(u) A_{n-2}}{x-tu}
 \frac{x-t/q}{tu-t/q}.
$$
For $z=0$ use decay at infinity and the two residues. The quotient by $\Phi_0(S_{n-2})$ is
$$
 c A_{n-2}\left(\frac1{x-tu}-\frac{q^{1-n/2}}{tx-1}\right),
$$
since $H(tq^i)=H(q^{-i})$ and removing the lowest entry rescales the shorter string by $q$. Evaluating at $x=q^{n-1}$ gives (2).
