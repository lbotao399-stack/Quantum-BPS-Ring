# Reducing four distinct columns to a paired endpoint

[Five paths and notation](PATHS.md) · [Last two residues](TERMINAL.md) · [Integer polynomial checks](CERTIFICATE.md)

## One moving column

Put
$$
 e=\frac{1-q}{t-1},\qquad h=(1-t/q)e,\qquad
 E_+(x,a)=\frac e{x-ta},\qquad E_-(x,a)=-\frac{e/t}{x-a/t}.
$$
Use a rational function $P(x)$ decaying at infinity with these simple partial fractions,
$$
 P(x)=\sum_{a\ \mathrm{centres}}
       \big[\rho_+(a)E_+(x,a)+\rho_-(a)E_-(x,a)\big].
$$
For an odd list $E$ containing $1$ we have
$$
 \begin{aligned}
 &\sum_{x\in E}\Phi(E\setminus x)
 \left[U(x)P(x)\prod_{i\in E\setminus x}H(i/x)
 -D(x)P(x/t^2)\prod_{i\in E\setminus x}H(x/i)\right]\\
 &=\sum_{a\ \mathrm{centres}}\left[
  D'(a)\rho_-(a)\Phi(E,a)-U'(a)\rho_+(a)\Phi(E,t^2a)\right].
 \end{aligned}
 \tag{10}
$$
Take the residues in $w$ of $P(w)\Phi(E,tw)/(1-qw)$. At $w=x,x/t^2$ the [pair residue](../FUSION.md) gives the two summands on the left multiplied by $e/\sqrt t$. The additional pole at $1/q$ disappears by $\Phi(E,t/q)=0$. The residue at infinity vanishes. The poles of $P$ give the right side after moving them across.

When $E=X\setminus S$ multiply by $\mu_S$ and sum over paired bases. In the second term of the left side write the old moving entry as $t^2x$. By (3), for $P$ depending only on the indicated moving argument and the fixed columns $S$, the resulting summand at $x$ is
$$
 \mu_{S\cup x}\Phi(E\setminus x)
 \left[\prod_{i\in S}H(x/i)-s_x\prod_{i\in S}H(i/x)\right] P(x).
 \tag{11}
$$
The [boundary prescription](PATHS.md#changing-the-summation-variables) applies at each change.

## Four different columns

Use the rational function $P(x;Y)$ of [the certificate](CERTIFICATE.md), with $Y$ a list of three entries. Its poles in $x$ are as in (10), with centres $Y$. For any four entries $S$ it satisfies the following identity, verified by clearing denominators
$$
 \begin{aligned}
 &F^\uparrow_{1111}(S)O_T(S)
 -u^2\left(\prod_{x\in S}R(x)\right)F^\downarrow_{1111}(S)O(S)\\
 &=\sum_{x\in S}
 \left[\prod_{i\in S\setminus x}H(x/i)
       -s_x\prod_{i\in S\setminus x}H(i/x)\right]
 P(x;S\setminus x).
 \end{aligned}
 \tag{12}
$$
Thus (11) and (10) convert (5) into terms on three columns. For $Y=\{a,y,z\}$ let $\rho_\pm(a)$ be the two coefficients in the expansion of $P(x;Y)$ at centre $a$. In (6) replace $G_+$ and $-G_-$ by
$$
 L_+(a)=G_+(a)-\rho_+(a),\qquad
 L_-(a)=-G_-(a)+\rho_-(a).
$$

## What the double pole fixes

Write $A=ta$ and define
$$
 K(A,o;x)=
 \frac{\displaystyle\lim_{v\to ta}(v-ta)^2 P(x;a,v,o)}
 {A h e\,s_a H(o/a)H(x/a)}.
$$
The [coefficient calculation](CERTIFICATE.md) gives
$$
 K(A,o;x)=k_+(A,o)E_+(x,o)+k_-(A,o)E_-(x,o).
 \tag{13}
$$
For the ordered choices $(x,o)=(y,z),(z,y)$ put
$$
 \begin{aligned}
 J(A;y,z)=
 \sum_{(x,o)\in\{(y,z),(z,y)\}} K(A,o;x) H(A/x)
 \left[H(x/A)H(x/o)-s_x H(t^2x/A)H(o/x)\right].
 \end{aligned}
$$
Then
$$
 L_+(a)+s_a L_-(ta)=s_a J(ta;y,z).
 \tag{14}
$$

To see this take the double pole of (12) on $S=\{a,v,y,z\}$ at $v=ta$. Divide by $Ahe H(y/a)H(z/a)$. In the upward path $v$ must come strictly after $a$ to contribute a pole. The residue of $H(v/a)$ is $Ah$. Contracting the two positions gives the upward $211$ evaluation, since its ordered groups keep these positions in strict sequence. Downward motion gives the opposite order and the pair starts at $A$. The determinant residue of $O$ is $eH(y/a)H(z/a) O(y,z)$. For $O_T$ the low entry $a$ belongs to $J$ in the determinant splitting and supplies an extra $R(a)$. This gives $G_+(a)-s_aG_-(ta)$ on the left. On the right the terms distinguished by $v,a$ give $\rho_+(a)-s_a\rho_-(ta)$. The other terms give $s_a J(ta;y,z)$ by $H(x/a)=H(A/x)$ and $H(a/x)=H(t^2x/A)$. This proves (14).

## Using the second partial fraction identity

Write $L_-(A)=J(A;y,z)-L_+(A/t)/s_{A/t}$. To sum the $J$ term use (10) with
$$
 E'=X\setminus o,\qquad P(x)=K(A,o;x),\qquad
 \text{multiplier } \mu_{A,o}D'(A).
$$
In particular $A$ is in the list $E'$. After (3), moving any $x\ne A$ on the left of (10) gives precisely the two products in $J$ multiplied by $\mu_{A,o,x}D'(A)\Phi(E'\setminus x)$. For the first product the extra interaction is $H(x/A)$. For the second it is $H(t^2x/A)$. Consequently the $J$ contribution equals the right of (10) **less** the terms with $x=A$.

With $E=X\setminus\{A,o\}$ the right side contributes
$$
 \mu_{A,o}D'(A)
 \left[D'(o)k_-(A,o)\Phi(E,A,o)
 -U'(o)k_+(A,o)\Phi(E,A,t^2o)\right].
 \tag{15}
$$
The subtracted terms at $x=A$ contribute
$$
 \mu_{A,o}\Phi(E)
 \left[\frac1t S_E(A)K(A,o;A/t^2)-S_E(tA)K(A,o;A)\right].
 \tag{16}
$$
These formulas count ordered choices of $A,o$.

## The remaining double column

Use $y,z$ for the two columns moved once. For $E=X\setminus\{y,z\}$ and $i\in E$ write
$$
 A_i^+=S_{E\setminus i}(i),\qquad
 A_i^-=S_{E\setminus i}(ti).
$$
Both depend on the current list $E$. Define
$$
 F(t^2a)=-\frac{L_+(a)}{s_a H(y/a)H(z/a)}.
$$
After changing to the final even entries, the rest of (6) is
$$
 \mu_{y,z}\Phi(E)
 \sum_{i\in E}\big[A_i^- F(ti)-A_i^+ F(i)\big].
 \tag{17}
$$
Indeed for the upward move $i=t^2a$, (3) changes the factor $\mu_{a,y,z}U'(a)$ into $\mu_{y,z} A_i^+/(s_a H(y/a)H(z/a))$ at the new base. For the downward move $i=a$ and $\mu_{a,y,z}D'(a)=\mu_{y,z} A_i^-/(H(a/y)H(a/z))$. Apply (14) and $H(t/v)=H(v)$.

The [exact denominator calculation](CERTIFICATE.md) shows that $F(w)$ is bounded at zero and infinity with at most simple poles in
$$
 \mathcal P=\{y,ty,t^3y,z,tz,t^3z\}.
$$
Write
$$
 v_b=\frac1h\operatorname{Res}_{w=b} F(w)\frac{dw}{w},\qquad
 h_0=\frac{F(\infty)/r-F(0)}h .
$$
The residues of $S_E(w)F(w)\,dw/w$ give
$$
 \sum_{i\in E}\big[A_i^- F(ti)-A_i^+ F(i)\big]
  =h_0-\sum_{b\in\mathcal P}v_b S_E(b).
 \tag{18}
$$
At $w=i,ti$ the residues of $H(w/i)\,dw/w$ are $-h,h$. The pole at $1/r$ is killed by $1\in E$, and $S_E(0)=1,\ S_E(\infty)=1/r$.

## Three moves in one column

Combine (18) with (7) and (16). For the triple in $y$ the three coefficients of $S_E(y),S_E(ty),S_E(t^3y)$, after removing $\mu_{y,z}\Phi(E)$, are
$$
 \begin{aligned}
 d_0(y,z)&=(K(y,z;y/t^2)-J_-(y,z))/t-v_y,\\
 d_1(y,z)&=-K(y,z;y)-v_{ty},\\
 d_3(y,z)&=tJ_+(y,z)-v_{t^3y}.
 \end{aligned}
$$
The certificate proves $d_1=0$. Group the $d_0$ term at $t^2y$ with the $d_3$ term at $y$. By (3) the ratio of the two weights including $S_E$ is
$$
 \frac{t s_y H(z/y)}{H(t^2y/z)}.
$$
Indeed $C(t^2y)U(t^2y)/D(t^2y)=t C(t^3y)$. The exact check gives
$$
 \begin{aligned}
 &d_3(y,z)+\frac{t s_y H(z/y)}{H(t^2y/z)}d_0(t^2y,z)\\
 &= H(z/y)\big[H(z/(t^2y))-s_z H(y/z)\big]
 \big[p_+(y)E_+(z,y)+p_-(y)E_-(z,y)\big] .
 \end{aligned}
 \tag{19}
$$
Here $p_\pm(y)$ are the two partial fraction coefficients of the quotient in the second variable.

Apply (10) on $X\setminus y$ with the last bracket as kernel and multiplier $\mu_y S_{X\setminus y}(t^3y)$. When moving $z$ the extra factor in the multiplier is $H(t^3y/z)=H(z/(t^2y))$ upward and $H(ty/z)=H(z/y)$ after the downward change. Thus (19) gives exactly the left side. Use (3) on the upward term on the right. With $A^\pm$ now taken on the full paired list $X$, the result divided by $W(X)\Phi(X)$ is
$$
 \sum_{x\in X}\left[
 p_-(x) A_x^- S_{X\setminus x}(t^3x)
 -\frac{p_+(x/t^2)}{s_{x/t^2}}A_x^+ A_x^-\right].
 \tag{20}
$$

## The constant term in (18)

The last [partial fractions](TERMINAL.md) determine a scalar $m$ and a function $n(a)$. The [polynomial calculation](CERTIFICATE.md) checks
$$
 h_0(y,z)=
 \sum_{(x,a)\in\{(y,z),(z,y)\}}
 \big[H(x/a)-s_x H(a/x)\big]
 \big[m s_a E_+(x,a)+n(a)E_-(x,a)\big].
 \tag{21}
$$
Apply (10)–(11) with the single fixed entry $a$. After division by $W(X)\Phi(X)$ this contributes
$$
 \sum_{x\in X}[-m A_x^+ + n(x) A_x^-].
 \tag{22}
$$
The only other contributions still to be added to (20) and (22) are (8), (9) and (15).
