# Every quadratic plane relation, with all remaining columns

[Terminal result](README.md) · [Test](../ORDER_BOUND_TEST.md) · [Higher labels](SHEARS.md) · [Independent checks](CHECKS.md)

Let $N=2r+1$ or $2r$ and work in the reflection-even part of the orthogonal theory. Write $\hbar$ for the ordered parameter in the [native orthogonal convention](../../orthogonal_descent_20261219/RESOLVENT.md). In a homogeneous equation count each power of $\hbar$ as one letter. A class *of length at most* $b$ below is a polynomial in $\hbar$ whose coefficient at order $i$ has at most $b-i$ letters. We can separate the homogeneous lengths and the physical weights. This convention also applies to expressions with exterior markers.

## Plane assignments

On a plane write $x_1,x_2,x_3$ for the three scalar coordinates and $L,M$ for its two odd coordinates. Use independent exterior coefficients where needed to make a polynomial $f$ even in statistics. Take positive even **word lengths**. Write $E_p(f)$ for the degree-$p$ elementary symmetric expression in the values of $f$ on separate planes, before imposing a bound on the number of planes. Its trace representative in classical ordered words is given by
$$
 \sum_{\substack{p\ge0\\\mathrm{occupied\ planes}}} z^p E_p(f)
 =\exp\!\left(\tfrac12\operatorname{Tr}_N\log(1+zf)\right).             \tag{1}
$$
In (1) order each nonconstant monomial inside each trace by graded symmetrization. The one half compensates the two eigenlines. This definition uses **no** empty trace on the right. Evaluating at arbitrarily many planes separates stable ordered monomials by descending in the number of occupied planes. In a coefficient of $E_p$ every labelled slot sits on a different plane. These coefficients, polarized in the input labels, span all assignments to $p$ distinct planes.

The necessary vanishing at $p>r$ is immediate on Cartan. It does not in general hold in the classical quotient of matrix words by commutators. We prove a corrected vanishing in the terminal quantum equations. For a leading expression to be a relation of order at most $b$ means that it admits a regular lift annihilated by $\hbar^b$ in that quotient. A classical split boundary counts as a relation with $b=0$, using its full quantum boundary as lift.

## A row for every number of mixed paths

Use the [paired-resolvent identity (3)](../../orthogonal_descent_20261219/RESOLVENT.md#the-orthogonal-reversal-term) in the quotient by the one-second-jet equations. Only those equations, [including multiplication by invariant spectators](WICK.md#all-equations-ending-at-left-weight-zero), are needed in its derivation. In particular the residue argument does not require an assumption of independence of stable equations. We recall the precise version used here.

Write $X$ for the **three-by-three marker matrix** in this calculation. Its three columns give combinations of $x_i$ in the traceless auxiliary basis $H,E,F$ of [the original pencil](../../orthogonal_descent_20261219/FIRST.md#pfaffian-hessian). Add the six independent odd markers for $L,M$ in that basis. Call this linear part $B$. With spectral variable $v$ and mixed marker $t$ the normalized Pfaffian is
$$
 P(v,t)=\exp\!\left(\tfrac12\operatorname{Tr}_{2N}
 \log(v\,1+B+t\,1_2\otimes(LM-ML))\right).
$$
The trace-log denotes its expansion with leading $v^N$. The alternating auxiliary form times the pencil is skew. In finite dimension this is an ordinary Pfaffian over the even coefficient ring, so there are **no negative powers of $v$**. A mixed insertion is $2LM$ under the exact exchanges. For $K=LM$ and $g_v$ the defining trace with $K$ of the auxiliary half trace of $(v\,1+B)^{-1}$, take
$$
 v=u+2\hbar(\det X)a,\qquad
 g_v=a(u+\hbar(\det X)a),\qquad
 P(v,t)\,dv=H(u)\exp(2t g_v)\,du.                                    \tag{2}
$$
Here $a$ is the even Laurent series of the paired resolvents, starting at $\operatorname{Tr}_N(K)/u^2$, and $H(u)=v'P(v,0)$ satisfies $H(-u)=(-1)^N H(u)$. In the cited proof the two values $v(u),v(-u)$ are chosen so $v^2+4z g_v$ agrees, with $z=-\hbar\det X$. The cut with $K$ gives the second equation in (2), the single-gaugino cut equates the two single resolvents, and the unmarked cut including the reversal gives the parity of $H$. The odd shifts leave $a$ unchanged. The identity holds **before** extracting any of the six markers.

Fix $p=r+1+l$ with $l\ge0$, and $0\le m\le p$. Use $m$ mixed factors in the target. Set
$$
 d=2p-N,\qquad c=m-d+1,\qquad n=2(p-m).
$$
In particular $d\ge1$. Square brackets with a degree subscript below take the homogeneous degree in all **linear** markers together, including the six odd ones. Write
$$
 C_s(p,m)=
 \left[[u^{-1}]\, H(u)a^{m-s}u^{d+s-1}\right]_{n+3s}
 \qquad(s\le m).                                                     \tag{3}
$$
Use zero at negative marker degree. Parity in $u$ gives zero for odd $s$. Every term has length $2p+s$ with the convention above. This follows also by assigning one letter to $u,v,\hbar$ and zero to $a$, as $g_v$ has length one and $H$ has length $N$.

Take row $0\le j\le m$ with $\delta=2j-c\ge0$. Extract linear degree $n+3j$, mixed power $m-j$ from $v^\delta P$ and take the residue $[v^{-1}]$. The number of paths is $2p-m+2j=N+1+\delta$. The result is zero at finite colour. Multiply by $(m-j)!/2^{m-j}$. The change of variables (2), with $x=\hbar(\det X)a/u$, gives the complete identity
$$
 0=\sum_{\substack{1-d\le s\le j\\s\ \mathrm{even}}}
 (\hbar\det X)^{j-s} C_s(p,m)
 [x^{j-s}](1+2x)^{2j-c}(1+x)^{m-j}.                                 \tag{4}
$$
Indeed the unexpanded power of $u$ is $\delta+m-j=d+j-1$, and removing a determinant removes three linear slots. The degree of the coefficient polynomial is $j+d-1$. This explains the lower endpoint $1-d$. For instance the column $s=-2$ can enter at $p=r+2$. Discarding negative columns would generally give an invalid relation.

## Elimination

If $c>0$ put $a_0=\lceil c/2\rceil$ and $R_c=2a_0-1$. The rows $a_0\le j\le R_c$ exist since $R_c\le c\le m$. Multiply row $j$ by $(\hbar\det X)^{R_c-j}$. The matrix on $s=0,2,\ldots,2a_0-2$ is exactly the [invertible binomial matrix](../../orthogonal_descent_20261219/ALL_POWERS.md#two-adjacent-determinants) with parameters $c,d$, because $m=c+d-1$. For completeness the change $x=t/(1-t)$ realizes its entries as the indicated coefficients in $(1+t)^{2j-c}(1-t)^{-d-s}$. The [reciprocal-basis proof](../../orthogonal_descent_20261219/ALL_POWERS.md#one-odd-determinant-for-each-pair) works for every positive $c,d$, including one-row matrices. If $c\le0$ put $R_c=0$ and use row zero alone. Thus in both cases for rational row coefficients $\beta_s$,
$$
 \hbar^{R_c} C_0(p,m)
 =\sum_{\substack{1-d\le s<0\\s\ \mathrm{even}}}
 \beta_s\,\hbar^{R_c-s}(\det X)^{-s}\, C_s(p,m).                      \tag{5}
$$
The common power of the marker determinant was cancelled **in the polynomial markers**, where multiplication is injective even with module coefficients. No cohomology class or loop parameter was inverted in deriving (5).

The remaining columns are themselves smaller targets with all quantum terms retained,
$$
 C_s(p,m)= C_0(p+s/2,m-s).                                          \tag{6}
$$
The new plane number is at least $r+1$. A nonzero linear degree requires $m-s\le p+s/2$. For $l=0$ no negative even column occurs. Induction on $l$ therefore proves that **every** $C_0(p,m)$ is annihilated by some power of $\hbar$. The exponent can already be bounded uniformly by the maximum of $R_c$ for $c\le N-r$, since $c\le N-p+1$. We sharpen it below.

## What the leading column represents

At $\hbar=0$ the symbol of $P(u,t)$ on arbitrarily many planes, with the empty trace retained as $N$, is
$$
 u^N\prod_{\text{planes }i}
 \left(1-\frac{\operatorname{tr}_2 B_i^2}{2u^2}+
             \frac{4tL_iM_i}{u}\right).
$$
Here $B_i$ is the traceless auxiliary linear form evaluated on that plane. The identity follows by pairing opposite eigenlines and using $(L_iM_i)^2=0$. Write $q_B=-\operatorname{tr}_2 B^2/2$ on one plane. At order zero $g_u=u a$, and extracting the homogeneous coefficient gives
$$
 C_0(p,m)\big|_{\hbar=0}
     =2^m m!\,[t^m]E_p(q_B+tLM)                                     \tag{7}
$$
modulo classical split equations. Indeed $P(u,0)(u a)^m$ is $m!/2^m$ times $[t^m]P(u,t)$. In that coefficient the $m$ mixed slots supply $4^m$ and the other $p-m$ slots supply precisely the required linear degree. Arbitrarily many planes are only used to identify a stable trace polynomial.

## Saving three mixed paths

For fixed $p\ge3$ the coefficients in (7) with $0\le m\le p-3$ already span every $E_p(q)$ with $q$ any quadratic in the three even and two odd variables. To prove this, let a linear functional vanish on those coefficients. Evaluate it on $E_p(q)$ with independent even and odd coefficients of $q$. This is a homogeneous degree-$p$ superpolynomial $F$ in the coefficients. Denote the coefficient of $LM$ by $t$. For the Gram forms $q_B$ one has
$$
 (\partial_t^m F)(q_B)=0\qquad (0\le m\le p-3).
$$

First, no nonzero polynomial of degree at most three vanishes on these Gram forms. Over the complex numbers the auxiliary form is nonsingular, so it supplies sums of three squares of independent even linear forms with exterior coefficients. Polarize using an independent ordinary multiplier for each square, absorbing a square root in its linear form. The resulting multilinear test detects every component. One square spans the entire quadratic space coefficientwise, including the two odd slots by using distinct exterior coefficients. Distinct squares use disjoint exterior alphabets, so a test on up to three slots loses no odd tensor coefficients.

Apply this fact to $\partial_t^{p-3}F$, of degree three. It vanishes identically. Now $\partial_t^{p-4}F$ is independent of $t$ if $p\ge4$. The coefficients of the scalar quadratic and its six scalar-odd cross terms range freely on the chart of a nonsingular scalar quadratic. Factor it with the auxiliary form, then solve the invertible linear system for the odd markers. A polynomial independent of $t$ and vanishing there is identically zero, coefficientwise in the exterior algebra. Iterate down to $F$. This proves the span. For $p=3$ only the first step is needed.

For these sufficient rows,
$$
 c\le N-p-2\le N-r-3,\qquad
 R_c\le R=\max(0,2\lceil (N-r-3)/2\rceil-1).                        \tag{8}
$$
The negative columns in (5) need not satisfy the same three-marker condition. The [length induction](SHEARS.md#closing-the-length-induction) uses (6) for those columns and proves the bound $R$ on the **entire** terminal kernel.
