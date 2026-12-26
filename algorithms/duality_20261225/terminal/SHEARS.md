# From quadratic forms to arbitrary word lengths

[Quadratic calculation](PENCIL.md) · [Direct diagonal map](WICK.md) · [Checks](CHECKS.md)

Use the terminal quotient and its regular parameter $\hbar$. For integer $b\ge0$ let $\mathcal L_b$ consist of classical terminal classes admitting regular lifts killed by $\hbar^b$. Thus $\mathcal L_0=0$. These are linear spaces and ideals by [the equations](WICK.md#all-equations-ending-at-left-weight-zero). The leading class is defined modulo all split boundaries. One can change a lift to have any specified cochain representative of its leading class by adding the divided charge of the corresponding primitive. The total of length and loop order and the physical charges are homogeneous. We may project the lift and the primitive onto the required degrees. The diagonal map of (2) in [the root calculation](WICK.md#the-finite-formula) kills the lifts and their classical reductions vanish under ordinary restriction.

## A nonlinear operation on the actual equations

Consider $X\mapsto X+f(Y)$ with $f(Y)=tY^{2d-1}$ for any integer $d\ge2$ and ordinary marker $t$. All other fields are unchanged. Odd powers of a skew matrix are skew for the same form. This is a polynomial substitution on the finite cochains, preserving matrix identities, the exchange ideal and the reflection sign. We prove that it preserves terminal boundaries **without** assuming a contour action on cohomology.

Write $P=Df_Y$ for the derivative on the Lie algebra. It is self-adjoint in the trace pairing, since
$$
 P(U)=t\sum_{\substack{0\le i\le 2d-2\\\mathrm{word\ positions}}}
             Y^i U Y^{2d-2-i}
$$
and cyclic rotation exchanges the two powers. The sum is skew when $U$ is skew. Modulo gaugino exchanges, $P$ commutes with the two gaugino adjoint actions, hence with the symmetric pair tensor with one index raised. These statements use the original defining form. In particular the twisted term of the skew completeness tensor is retained.

Use $R_X(A)$ for the left side of [equation (1)](WICK.md#all-equations-ending-at-left-weight-zero) and $R_Y,R_Z$ for its cyclic versions. Write $A'$ for substitution in the coefficient. Under substitution $R_X(A)$ and $R_Z(A)$ go to $R_X(A')$ and $R_Z(A')$, since $[f(Y),Y]=0$. The remaining equation goes to
$$
 R_Y(A')-R_X(P A').                                                   \tag{1}
$$
Indeed $[Z,f(Y)]=P([Z,Y])$ gives the minus sign. The extra derivative of $A'$ in $Y$ is $D_X A'$ composed on the right with $P$, whereas the corresponding $X$ derivative of $P A'$ composes on the left with $P$. Their contractions agree by self-adjointness and the commutation just proved. This verifies (1) for arbitrary equivariant coefficients, including those with multiple traces. Taking coefficients of the marker acts on $\mathcal L_b$. At marker degree one it replaces one $X$ by $Y^{2d-1}$.

The [two linear Taylor operations](../../n4_d2_20261219/WARD.md#the-line-integral) act on the same leading relations. The forward replacement is strict. For the reverse use $\bar P_0+\hbar\bar P_1$, with the same coefficient of the pair in both Ward identities. Both preserve the excess of Taylor degree over length, so they act on the terminal equations with every homogeneous correction allowed. At leading order these operations replace a scalar by a gaugino and conversely. Even changes of scalar or dotted frame preserve the leading relation space as well. For a determinant rescaling compensate by rescaling $\hbar$ by a nonzero constant, or use homogeneity for the two centres. It follows that the space is invariant under the linear changes on the three-even two-odd **letter** space, with exterior coefficients for odd substitutions. This is the parity convention on letters, opposite to that on Taylor arguments.

Consequently on one diagonal plane one may use the infinitesimal substitutions
$$
 v^{\,2d-1}\partial_u,\qquad v(u)=0,                                 \tag{2}
$$
where $v$ is an even linear form and $u$ an even direction over an exterior coefficient ring. The action on assignments is the sum of the same substitution on the individual planes. Indeed for independent nonzero bodies of the source form and target direction in the incidence condition, use a linear change of coordinates on the displayed shear. More explicitly choose a basis starting with $u$ and a vector on which $v$ is one, with the remaining vectors in the kernel of $v$. This can be done on that chart by ordinary elimination with units. Polynomial coefficient identities extend there by varying the free entries. Equivalently one may work throughout with $v$ having nonzero even body and $u$ spanning its kernel, testing odd components with independent odd parameters. No transformation involving an inverse power of $\hbar$ is required.

## The missing direction at each degree

Fix a quadratic $q$ with nonsingular symmetric body on the three scalar slots and nonsingular skew body on the two odd slots. For degree $2d\ge4$, the polynomials $v^{2d-1}\partial_u q$ from (2) together with $q^d$ span **all** polynomials of degree $2d$, with the indicated exterior coefficients. Here is a proof that keeps the two odd directions.

Pair the degree with its dual by ordinary polarization, with left derivatives on odd coefficients. A dual functional is determined by the homogeneous polynomial $F(v)$ it evaluates on $v^{2d}$, including independent exterior parameters. If it kills the substitutions on $q$, the derivative of $F$ vanishes along every direction $\partial_u q$ tangent to the levels of the dual quadratic. This follows by differentiating $v^{2d}$, with factor $2d$. The condition $v(u)=0$ is precisely this tangency. Thus $F$ is a multiple of the dual quadratic to power $d$. For details, divide by that power on the open set where the scalar body of the dual quadratic is nonzero. The quotient has zero tangential derivatives and zero Euler derivative by homogeneity. These directions span there since the radial derivative of the quadratic is twice its nonzero value. All ordinary and odd partial derivatives therefore vanish. A rational function with this property is constant in characteristic zero. Clearing the even denominator loses no exterior coefficient.

The remaining functional detects $q^d$. In auxiliary coordinates take
$$
 q=x_1^2+x_2^2+x_3^2+2LM,\qquad
 \Delta=\partial_1^2+\partial_2^2+\partial_3^2+2\partial_L\partial_M .
$$
This is a calculation of a dual pairing, with no change of gauge or jet units. The two odd derivatives are left derivatives, so $\partial_L\partial_M(LM)=-1$. In the expansion $q^d=(x_1^2+x_2^2+x_3^2)^d+2dLM(x_1^2+x_2^2+x_3^2)^{d-1}$ direct differentiation gives
$$
 \Delta q^d=2d(2d-1)q^{d-1},\qquad
 \Delta^d q^d=(2d)! .
$$
Thus the missing direction is supplied. Nonsingular forms over exterior extensions reduce to this one by splitting off the invertible scalar body, shifting its linear cross terms, and reducing the remaining alternating block. Alternatively the spanning minors remain units after nilpotent perturbation.

## Why the last direction is allowed

Suppose $E_k(q)\in\mathcal L_b$ for $r<k\le P$, simultaneously for every quadratic. In the following, retain only total word length through $2P$. If $\phi(z)=z+\sum_{d\ge2}a_d z^d$ is a scalar series with commuting coefficients and zero constant term, then
$$
 E_k(\phi(q))\in\mathcal L_b\quad(k>r)
$$
degree by degree in this range. In the symmetric functions of the individual $q$ values the indicated component vanishes on $r$ variables. The elementary functions are free generators, with precisely those of indices greater than $r$ killed under this specialization. Hence the component is a sum of multiples of $E_j(q)$ for $r<j\le P$ by symmetric functions, expressed in traces by Newton's identities. This is an identity in stable ordered polynomials and descends to the classical quotient.

Apply finite products of exponentials of (2) to these relations, truncated in word length. They act by the same substitutions on $\phi(q)$ on every plane. Every even-statistics polynomial $f$ of positive even lengths and quadratic part $q$ can be obtained to the required order. Inductively at degree $2d$ choose the coefficient $a_d$ and a sum of degree $2d-1$ substitutions to supply the discrepancy, using the preceding spanning result. These choices leave all earlier degrees unchanged. Changing $a_d$ before the earlier substitutions still changes degree $2d$ by exactly $q^d$. This proves the assertion without invoking a formal coordinate classification theorem. Polynomiality in the scalar and exterior coefficients then removes the nonsingularity condition on $q$. In particular all polarized assignments to more than $r$ planes of total length at most $2P$ belong to $\mathcal L_b$.

## Closing the length induction

Use
$$
 R=\max(0,2\lceil(N-r-3)/2\rceil-1)
$$
with $N=2r+1$ or $2r$. We prove simultaneously that every classical class of length $D$ vanishing on the diagonal is in $\mathcal L_R$ and that **every regular terminal class of homogeneous length $D$ with zero corrected restriction is killed by $\hbar^R$**. The length is the word length plus power of $\hbar$. At length zero the claim follows from evaluation of constants.

Assume both claims at all smaller lengths. At odd $D$ there is no classical reflection-even class, by signed reversal. At $D=2p$ the classical kernel is spanned by the assignments to $k>r$ distinct planes described in [the classical trace argument](README.md#the-classical-quotients). For $p\le r$ there are none. For $p>r$ the preceding steps need only the new quadratic tests $E_p(q)$, because all those with smaller plane number are known at their own quadratic degree. In [equation (5)](PENCIL.md#elimination) each negative $s$ gives a term of length $2p+s<D$. Its corrected restriction vanishes since (6) already proved that it is annihilated by **some** power, and the diagonal target is free. The second induction hypothesis therefore kills it by $\hbar^R$. On the sufficient rows $m\le p-3$ we have $R_c\le R$. Multiplying (5) by $\hbar^{R-R_c}$ proves $\hbar^R C_0=0$, retaining every negative column. The [loss of three markers](PENCIL.md#saving-three-mixed-paths), followed by the substitutions above, proves the first claim at length $D$.

For the second, take a representative $V$ of that length with zero corrected restriction. Its classical reduction is in $\mathcal L_R$. Subtract a lift $U$ killed by $\hbar^R$, choosing the same leading cochain by removing a full boundary. Then $V-U=\hbar V'$ on cochains. The corrected value of $V'$ is zero since the target has no torsion. Its length is one less, so $\hbar^R[V']=0$. This proves the second claim without adding one to the exponent. The induction includes all positive even lengths and arbitrary gaugino powers.

At fixed physical charges one can remove the homogeneity restriction. Polynomial representatives split into the homogeneous problems. For power series, each coefficient of the target has the matching homogeneous length, including the power of $\hbar$. In sufficiently large lengths every input has a common positive factor because the number of letters is bounded at those charges. Remove it before solving and restore it afterwards. The resulting primitives converge in the formal topology, or use closedness of the image of a matrix between finite free power series modules. Thus the bound is uniform in charges.
