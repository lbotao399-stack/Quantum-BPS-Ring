# Two additional column variables

[Stable formula](STABLE.md) · [Subset shifts](SHIFTS.md) · [First rank coefficient](RESPONSE.md)

The two components of the even orthogonal group in [the first wrapping](WRAPPING.md) appear as a difference and a sum of two constant terms at zero. We first derive their equations without using an integral. Throughout set
$$
 s=1/t,\quad r=q/t,\quad D=1-q,\quad
 h=H'(0)=1+s-1/q-r.
$$
Here $D$ without arguments is a scalar. Use the [pair residue](FUSION.md) with $c=tD/(t-1)$. For an even list $A$ write
$$
 \Phi_z(A,\epsilon,0)=
 \frac{D}{\epsilon}\Phi_z(A)+E_z(A)+O(\epsilon).
 \tag{7}
$$
The term $O(\epsilon)$ denotes a power series divisible by $\epsilon$. Indeed multiplying $\Phi_z(A,u,v)$ by $(u-tv)(u-v/t)$ gives a function regular at $u=v=0$, and its constant there is zero by the weight formula. Its linear part is a multiple of $u+v$. Setting $u=tv$ in the cleared function and using the residue fixes the multiple to $D\Phi_z(A)$.

## Two evaluations

First, for even $d$,
$$
 \frac{E_1(S_d)}{\Phi_1(S_d)}
 =q^{1-d}(1-r)-D r.
 \tag{8}
$$
For $d=0$ use $\Phi_z(\epsilon,0)=D/\epsilon+(q-r)z$. Otherwise set $b=q^d$. As a function of $\epsilon$ the quotient in (7) before extraction has only the poles $0,tb/q$ by the string argument in [the determinant evaluation](FUSION.md#consecutive-powers). It vanishes at $t/q$. At $\epsilon=b$ its value $\Phi_1(S_{d+1},0)/\Phi_1(S_d)=(t-bq)/(bt)$ follows from the same argument there with the last variable set to zero. The unique bounded function with these values and residue $D$ at zero is
$$
 \frac{(\epsilon-t/q)(q(1-s)\epsilon+bD)}
 {\epsilon(\epsilon-tb/q)} .
$$
Its constant term gives (8).

For the second evaluation let $\langle u(I,J)\rangle_A$ denote the sum of $W(I,J)u(I,J)$ over equal splittings divided by the sum of weights. A formula with this bracket times $\Phi_0(A)$ always means the cancelled expression. Then
$$
 E_0(A)=D^2\Phi_0(A)
 \left\langle \sum_{x\in I}x^{-1}-q^{-1}\sum_{y\in J}y^{-1}\right\rangle_A .
 \tag{9}
$$
At a pair $ta,a$ both sides have the residue in (1) with the smaller $E_0$ in place of $\Phi_0$, plus that same residue for $\Phi_0$ times $Dh/a$. In (7) the latter comes from $H(\epsilon/a)$. On the right use $ta\in I,\ a\in J$ and $D^2(s-1/q)=Dh$. Both sides decay in each variable at infinity and have at most a simple pole at zero. For the left side the last statement follows by extracting the constant in the partial fractions in $\epsilon$,
$$
 E_0(A)=c\sum_{u\in A}
 \frac{\Phi_0(A\setminus u,0)}{u}
 \left(\prod_{v\in A\setminus u}H(tv/u)
       -s\prod_{v\in A\setminus u}H(v/u)\right).
$$
The decay also follows before extraction from the degree bound in the last variable. At two entries $x,y$ this gives $D^2(H(x/y)+H(y/x))/(xy)$, which is (9) by the two weights. At zero entries both sides vanish. Induct on $|A|=2m$. After the residues cancel the difference can only be a constant times $1/\prod_{x\in A}x$. Its homogeneity is $-m-1$, excluding this for $m>1$. This proves (9).

## Functionals at fixed width

Take the same even width $d$ as in [the stable proof](STABLE.md), at least the total degree under consideration. In this section $X,Y$ are the two lists there. Put
$$
 x_*=\sum_{x\in X}x^{-1},\qquad y_*=\sum_{y\in Y}y^{-1},
 \qquad W_*=x_*+y_*,\qquad Z_*=x_*-y_* .
$$
For any displayed function of the two lists, use its value on $P_\lambda$ multiplied by $V(\lambda')/\Phi_1(S_d)$ and extend linearly. In $V$ use the same square root at odd sizes as in the stable proof. The following table specifies the functions **before** this multiplication.
$$
\begin{array}{c|l}
 L &\Phi_1(X)\Phi_0(Y)\\
 E_X & E_1(X)\Phi_0(Y)\\
 E_Y & \Phi_1(X)E_0(Y)\\
 O &\Phi_1(X,0)\Phi_0(Y,0)
\end{array}
$$
The first three vanish at odd sizes, the last at even sizes. Here $O$ designates the odd functional. A factor such as $Z_* L$ multiplies the value on the indicated basis element. The first row is precisely the stable expectation by (5).

For $g(z)$ of [the recursion](STABLE.md#recursion-which-determines-the-average) write $w=\sqrt t z$, $A(z)=(tz^2;q)_\infty/(z^2;q)_\infty$. For any functional $M$ and input $f=P_\lambda$ abbreviate
$$
 M^+=M(g(z)f),\qquad M^-=A(z)M(g^\perp(z)f),\qquad
 L^+=L^-=L_* .
$$
The functionals of interest are
$$
\begin{aligned}
 F &= E_X-E_Y-\frac{Dh}{1+s}Z_*L+
          \frac{D(1+qs^2)}{1+s}L,\\
 S &= E_X+E_Y+Dr L .
\end{aligned}
$$
Let $\eta_0$ denote the [Macdonald operator](COMMUTATOR.md#macdonald-operator). Its eigenvalue is $q^d+Dq^{d-1}W_*$ by summing the column contents. Write
$$
 N^\pm=(L\eta_0)^\pm,\qquad N^{\rm in}=L(g(z)\eta_0 f).
$$
Then the two extra entries imply
$$
\begin{aligned}
 (1-w^2)F^+&=(1-s^2w^2)F^-,\\
 (1+w^2)O^++w S^+&=(1+s^2w^2)O^-+sw S^-,\\
 (1+w^2)S^++4wO^+&=(1+s^2w^2)S^-+4swO^-\\
 &\quad-\frac{h q^{1-d}}{1-s}
 \left( 2(1-sw^2)N^{\rm in}-(1-w^2)N^+-(1-s^2w^2)N^-\right).
\end{aligned}
\tag{10}
$$
The initial values are
$$
 F(1)=q^{-d}\frac{1-r^2}{1+s},\qquad
 S(1)=q^{1-d}(1-r),\qquad O(1)=0
$$
by (8). Equations (10) determine all three functionals through degree $d$. In every positive coefficient of $z$ the highest-degree unknowns occur only in the unweighted $M^+$ term of the respective equation. The $g_k$ generate.

## Expansion of the shift identity

In (3) take the generating series with variable $w/t$. An original choice of $k$ entries then has multiplier $w^k$ at plus or $(sw)^k$ at minus. Multiply by the initial $V/\Phi_1(S_d)$. As in the stable proof this converts the sums into $M^\pm$ on the original entries. All coefficients used have enough padding. When the integrand additionally has a factor depending on the chosen subset, use brackets $[\cdot]^\pm$ for the corresponding sum including the final stable functions and the same normalization.

For a list $A=X,Y$ let $a_*$ be its original inverse sum and $I_A$ the inverse sum of its chosen entries in their original positions. Write $B$ for the other list and $\ell_A^\pm$ for the linear coefficients of the four [one-variable weights](SHIFTS.md),
$$
 \ell_X^+=q-t-r,\quad\ell_Y^+=q,\quad
 \ell_X^-=-1,\quad\ell_Y^-=qs^2 .
$$
Adjoin $\epsilon,0$ to $A$ and use (7). The two leading residues agree by (3) on the original lists. At constant order we obtain
$$
\begin{aligned}
 E_A^++w^2 E_B^++2wO^+
 &+Dh[(1-w^2)I_A+w^2 a_*]^+
   +D s w^2\ell_A^+ L_*\\
 = E_A^-+s^2w^2 E_B^-+2swO^-
 &+Dh[(t-sw^2)I_A+sw^2 a_*]^-
   +D s w^2\ell_A^- L_* .
\end{aligned}
\tag{11}
$$
Indeed, if neither extra entry moves, the interactions with the chosen original entries give linear coefficient $hI_A$ at plus and $thI_A$ at minus. With both moving, the new pole is $D/(t\epsilon)$ or $tD/\epsilon$. Its interactions have linear coefficients $th(a_*-I_A)$ and $h(a_*-I_A)$, respectively, in addition to the indicated $\ell_A^\pm$. With just one moving there is one zero in each output list and both choices have weight one before the generating variable.

Instead adjoin $\epsilon$ to $X$ and zero to $Y$. At constant order, neither or both moving gives $(1+w^2)O^+$ or $(1+s^2w^2)O^-$. One moving gives
$$
 w(E_X^++E_Y^+)+Dw(h x_*+s\ell_X^+)L_*,
 \qquad sw(E_X^-+E_Y^-)+Dw(h x_*+\ell_X^-)L_* .
$$
The coefficients of $1/\epsilon$ on both sides are $D(1+s)wL_*$. Using $s\ell_X^+-\ell_X^-=r(1-s)$ proves the middle line of (10).

For the difference and sum of (11) use the inverse sums after the move,
$$
\begin{aligned}
 Z_*'&=Z_*-(1+t^{\mp1})(I_X-I_Y),\\
 W_*'&=W_*-(1-t^{\mp1})(I_X+I_Y).
\end{aligned}
$$
In the difference, the input $Z_*$ cancels, and the constant uses
$$
 s(\ell_X^+-\ell_Y^+-\ell_X^-+\ell_Y^-)=-(1-s)(1+qs^2).
$$
In the sum the bracket difference is
$$
 \frac{2(1-sw^2)W_* L_*-(1-w^2)(W_*L)^+-
 (1-s^2w^2)(W_*L)^-}{1-s}.
$$
Use the eigenvalue of $\eta_0$ above and
$$
 hq(1-s)-Ds(\ell_X^++\ell_Y^+-\ell_X^--\ell_Y^-)
 +Dr(1-s^2)=0 .
$$
This gives the remaining lines of (10).
