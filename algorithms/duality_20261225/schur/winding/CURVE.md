# Algebraic evaluation of the period coefficients

[Period recursion](README.md) · [Curve arithmetic](curve.py) · [Polynomial comparison](verify.py) · [Checks](CHECKS.md)

Use $U_0=\log u/2$ and periods $2\pi\mathrm i,P=\log p$. For the two ranks every constant produced by [the period shifts](periods.py) has argument
$$
 jU_0+bP/2+h\pi\mathrm i,\qquad j,b,h\in\mathbb Z .
$$
Reduce $b,h$ modulo two. For the value of $L$ at this argument add $b/2$ **before** reducing, recording the subtracted number separately. For the regular term at a pole use the same rule. The centred value is odd in $j$ and vanishes at $j=0$, since twice the remaining displacement is a period. The Laurent coefficient of order $k$ changes sign by $(-1)^k$ for $R$ and $(-1)^{k+1}$ for $L$ when $j$ is reversed. This applies also to the positive derivatives of $L$, whose constant shift has disappeared.

## Rational coordinates

Write $e_1,e_2,e_3$ for the values of $\wp$ at $\pi\mathrm i,P/2,P/2+\pi\mathrm i$ in that order. Put $\Lambda^2=\wp(U_0)-e_3$ and use
$$
 a=\frac{\wp(U_0)-e_1}{\Lambda^2},\qquad
 b=\frac{\wp(U_0)-e_2}{\Lambda^2},\qquad D=ab .
$$
Here $b$ is a curve coordinate, independent of the integer specifying a period above. At argument $x$ put
$$
 X=\frac{\wp(x)-\wp(U_0)}{\Lambda^2},\qquad
 Y=\frac{\wp'(x)}{2\Lambda^3\sqrt D}.
$$
Choose the square root so that $Y(U_0)=1$. For generic parameters
$$
 DY^2=(X+a)(X+b)(X+1)=X^3+m X^2+lX+D,\qquad
 m=a+b+1,\qquad l=ab+a+b .
$$
These are auxiliary coordinates to prove vanishing of coefficients. No physical measure is changed. Write $Z$ for the centred value of $L$ divided by $\Lambda\sqrt D$. At $U_0$ the triple $(X,Y,Z)$ is $(0,1,z)$ with $z=L(U_0)/(\Lambda\sqrt D)$. The three half periods have triples $(-a,0,0),(-b,0,0),(-1,0,0)$.

For addition of two points write $d=(Y_2-Y_1)/(X_2-X_1)$, or $d=(3X_1^2+2mX_1+l)/(2D Y_1)$ on doubling. Then
$$
 X_3=Dd^2-m-X_1-X_2,\qquad
 Y_3=d(X_1-X_3)-Y_1,\qquad
 Z_3=Z_1+Z_2+d .
$$
The first two are the chord law. The third follows from the Weierstrass zeta addition rule. Indeed $L(x)-\zeta(x)$ is linear, since its derivative is elliptic without poles, and both functions are odd. The period contributions in the centred value add. Starting with multiples of $U_0$ and adding a half period at the end uses no ambiguous lift of a two-torsion point. Only generic parameters are needed in these calculations.

## Derivatives and clearing factors

Use the scaled local variable $w=\Lambda\sqrt D\,\delta x$. Write $e=L'(U_0)/\Lambda^2$, which accounts for the additive constant in $L'+\wp$. In the local variable,
$$
 \frac{dX}{dw}=2Y,\qquad
 \frac{d^2X}{dw^2}=\frac{6X^2+4mX+2l}{D},\qquad
 \frac{dZ}{dw}=\frac{e-X}{D}.
$$
For $R$ take the Laurent coefficients of $1/(X-X(2U_0))$. At the origin the required series of this reciprocal starts with
$$
 \frac{w^2}{D}+\frac{X(2U_0)+m/3}{D^2}w^4 .
$$
Indeed $e_1+e_2+e_3=0$ implies $\wp(U_0)/\Lambda^2=m/3$. The regular linear coefficient of $Z$ there is $(m/3+e)/D$. Its pole coefficient in the scaled variable remains one. The period recursion extracts the original pole coefficient one directly, before this rescaling. At $2U_0$ the reciprocal has a simple pole. Divide the Taylor series starting with the linear term, retaining its regular coefficients when the pole is multiple in the full product.

To return to unscaled Laurent coefficients of order $k$ the factors for $R,L$ are $\Lambda^{-2}(\Lambda\sqrt D)^k$ and $(\Lambda\sqrt D)^{k+1}$ respectively. Each term contains exactly $r^2$ factors of $R$ with multiplicity. Separate terms by
$$
 \sum_{\substack{\text{factors }R\\\text{with multiplicity}}}(k-2)
 +\sum_{\substack{\text{factors }L\\\text{with multiplicity}}}(k+1).
$$
Thus each group of terms has a common nonzero scale. No independence of scales is assumed.

### Integer polynomial identities

Collect the difference in (3) of [the period proof](README.md), including the common clearing factor. Sort by the four exponents of $u^{n/2},p^{n/2},(-1)^n,n$ and by the scale degree. First treat each commutative monomial of constant Laurent coefficients as a formal basis vector. Row reduction over the rationals gives the following finite test.

| Rank | Nonzero terms | Coefficient rows | Independent rows | Distinct Laurent coefficients | Largest cleared degree |
|---|---:|---:|---:|---:|---:|
| 3 | 3,012 | 190 | 20 | 47 | 170 |
| 4 | 36,132 | 498 | 51 | 100 | 675 |

For each independent row substitute the rational functions of $a,b,z,e$ above. Treat all four as indeterminates. Factor the polynomials involving only $a,b$ and check each factorization by multiplication. In each term collect the signed powers of all factors. Subtract the minimum power of each factor over the row and clear the rational integer denominators. This yields a polynomial over $\mathbb Z$. Evaluate it by repeated common-factor extraction and addition of integer polynomials. **Every one of the 71 polynomials is zero.** The [transcript](verified.txt) records both group calculations and the coefficient counts. The proof uses no numerical values of a modular function and no test of approximate vanishing.
