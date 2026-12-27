# Two final residues

[Path factors](PATHS.md) · [Moving-column identities](TRANSPORT.md) · [Certificate](CERTIFICATE.md)

Use the final paired list $X$ throughout, with $A_x^+=S_{X\setminus x}(x)$ and $A_x^-=S_{X\setminus x}(tx)$. All formulas below omit the common $W(X)\Phi(X)$. The equality is obtained before specializing to any rank at which a common factor might vanish.

## Two different columns

Associate $z=x$ to a plus sign at $x$, $z=tx$ to a minus sign. For the other column $y$ do the same with $w$. For an unordered pair of distinct columns the terms (8) and (15) sum to
$$
 \sum_{\sigma,\tau\in\{+1,-1\}}
 \sigma\tau A_x^\sigma A_y^\tau M_{\sigma\tau}(z,w),
$$
where $M_{+-}(z,w)=M_{-+}(w,z)$. Using $M(a,b)=H(a/b)H(b/a)$, the three functions are
$$
 \begin{aligned}
 M_{++}(z,w)&=\frac{F^\uparrow_{22}(z,w)}{u^2 M(z,w)^2},\\
 M_{-+}(z,w)&=\frac{k_+(a,b)}{s_b H(t^2b/a)H(a/b)},
 \qquad a=z/t,\quad b=w/t^2,\\
 M_{--}(z,w)&=\frac{k_-(a,b)+k_-(b,a)}{M(a,b)}
 -\frac{R(a)R(b)F^\downarrow_{22}(a,b)}{M(a,b)^2},
 \qquad a=z/t,\quad b=w/t.
 \end{aligned}
 \tag{23}
$$
For two upward moves use (3) twice. The mutual factors from raising both columns cancel and the two $s$ factors leave $1/u^2$. The two copies of $M$ in the denominator come from (8) and the mutual factors in $A_x^+ A_y^+$. For the mixed term raise $b$ alone in (15). The uncancelled factors are $s_b H(t^2b/a)H(a/b)$. The minus-minus term uses the two ordered choices in (15) without raising.

Define $A(z,w)$ and $B(z,w)$ by partial fractions. For $A$ use the following expansion in $w/z$, matching the three indicated residues of $M_{++}$. For $B$ take $M_{-+}(z,w)-A(w,z)$.
$$
 \begin{aligned}
 A(z,w)&=\sum_{\alpha\in\{q,1/r,t^{-2}\}}
             a_\alpha\frac{w-z}{w-\alpha z},\\
 B(z,w)&=\sum_{\alpha\in\{1/q,r,t^2\}}
             b_\alpha(z)\frac{w-z}{w-\alpha z}.
 \end{aligned}
$$
For example $a_\alpha=\operatorname{Res}_{w=\alpha z} M_{++}(z,w)\,dw/((\alpha-1)z)$. The certificate checks that they are independent of $z$, that the indicated expansion of $B$ is exact and that
$$
 \begin{aligned}
 M_{++}(z,w)&=A(z,w)+A(w,z),\\
 M_{-+}(z,w)&=B(z,w)+A(w,z),\\
 M_{--}(z,w)&=B(z,w)+B(w,z).
 \end{aligned}
 \tag{24}
$$
The constants for (21) are
$$
 m=\frac{A(x,0)-A(x,\infty)/r}{h},\qquad
 n(x)=\frac{B(tx,0)-B(tx,\infty)/r}{h}.
$$

## The diagonal

By (24) the pair sum equals the following expression with the restriction $y\ne x$ in the two inner sums,
$$
 \begin{aligned}
 &\sum_{x\in X} A_x^+\sum_{y\in X}
        [A_y^+ A(x,y)-A_y^- A(x,ty)]\\
 &\qquad-\sum_{x\in X} A_x^-\sum_{y\in X}
        [A_y^+ B(tx,y)-A_y^- B(tx,ty)].
 \end{aligned}
 \tag{25}
$$
For the unrestricted sums as printed, the correction to recover the pair sum is
$$
 +\sum_{x\in X} A_x^+ A_x^- M_{-+}(tx,x)
 =+\sum_{x\in X} A_x^+ A_x^-\frac{p_+(x/t^2)}{s_{x/t^2}},
$$
using $A(x,x)=B(tx,tx)=0$ and the verified identity
$$
 p_+(a)=s_a M_{-+}(t^3a,t^2a).
 \tag{26}
$$
This cancels the second term in (20).

## Two poles left

Apply the residue argument of (18) with the signs reversed. For $L(w)=A(x,w)$ or $B(tx,w)$ the inner sum in (25) is
$$
 \frac{L(0)-L(\infty)/r}{h}
 +\frac1h\sum_{\beta\ \mathrm{poles\ of}\ L}
 S_X(\beta)\operatorname{Res}_{w=\beta} L(w)\frac{dw}{w}.
 \tag{27}
$$
The first terms cancel (22). In both applications $H(w/x)$ in $S_X(w)$ kills the poles at $qx,x/r$. For the first sum the only remaining pole is $x/t^2$. For the second it is $t^3x$. At a pole $w=\alpha z$ the residue of $(w-z)\,dw/((w-\alpha z)w)$ is $1-1/\alpha$.

Transforming the first term in (9) by (3) twice, the entire single-column contribution of (9) becomes
$$
 \sum_{x\in X}\left[
 \frac{F^\uparrow_4}{u^2}A_x^+ S_{X\setminus x}(x/t^2)
 -R(x)R(t^2x)F^\downarrow_4 A_x^- S_{X\setminus x}(t^3x)
 \right].
$$
Add the first term in (20) and the two residues of (27). Their two coefficients vanish by the last two polynomial checks,
$$
 \begin{aligned}
 \frac{F^\uparrow_4}{u^2}
 +H(t^{-2})a_{t^{-2}}\frac{1-t^2}{h}&=0,\\
 p_-(x)-R(x)R(t^2x)F^\downarrow_4
 -H(t^3)b_{t^2}(tx)\frac{1-t^{-2}}h&=0.
 \end{aligned}
 \tag{28}
$$
This exhausts all five multiplicity patterns.

## Specialization of the pair sums

At a coincidence such as $y=qx$ do the partial fractions in free variables first. In (25) each pole of $A(x,w)$ or $B(tx,w)$ at $qx,x/r$ is cancelled by the factor $H(w/x)$ of the inner weight, before taking any limit. The two other possible poles in (27) require equal powers of $q$ for distinct indices, which never occurs. The mixed diagonal used in (26) is regular. Thus this use of (27) is valid also at equal heights on the partition lattice.
