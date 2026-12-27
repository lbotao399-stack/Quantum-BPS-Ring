# The full rank dependence of every even-size moment

[Prediction](DET_TEST.md) · [Stable formula](STABLE.md) · [String limit](STRING.md) · [First wrapping](RESPONSE.md) · [Checks](DETERMINANT_CHECKS.md)

Let $B_\lambda(T)$ be the virtual odd orthogonal Macdonald average on the defining alphabet, including the entry one. At $T=t^N$ it is the normalized $SO(2N+1)$ average. Write $B_\lambda=B_\lambda(0)$. Let $\lambda$ have even size and column heights $h_j$. Write $\nu=(\lambda_2,\lambda_4,\ldots)$ and
$$
 C=\{q^{j-1}t^{1-h_j}:h_j\ \mathrm{odd}\},\qquad
 R_\nu(z)=\prod_{(i,j)\in\nu}\frac{1-z q^{j-1}t^{2-2i}}{1-z q^j t^{1-2i}}.
$$
Then for arbitrary size and arbitrary number of odd columns,
$$
 \boxed{\displaystyle
 B_\lambda(T)=B_\lambda R_\nu(T^2)
 \left\langle\prod_{x\in I}\frac{1-T^2 x}{1-(q/t)T^2 x}
 \right\rangle_C .}
 \tag{16}
$$
Here $\langle\cdot\rangle_C$ is the sum over equal splittings $I\sqcup J=C$ with the [determinant weights](DET_TEST.md), divided by their sum. This sum is [nonzero at generic weights](NONZERO.md). At special parameters take the expression after cancellation with the stable factor. For $C=\varnothing$ the bracket is one. This includes the [paired theorem](../macdonald/ZEROS.md) and proves the [two-odd-column formula (I)](PIERI.md) without rank interpolation at fixed size. Differentiating gives [the separate first-wrapping result (12)](RESPONSE.md).

## The finite group from a large rectangle

Fix $M=2N+1\ge\ell(\lambda)$, and let $(2k)^M$ denote the rectangle of width $2k$ and height $M$. We first show
$$
 B_\lambda(t^N)=\lim_{k\to\infty}
 \frac{B_{\lambda+(2k)^M}}{B_{(2k)^M}} .
 \tag{17}
$$
Here addition extends each of the $M$ rows on the left by $2k$ boxes, with zero padding as necessary.

Use the [unitary parent integral](../parent/README.md#type-a-projection) at $p=0$ with the upper alternating weight set to zero **after** this specialization. Keep the upper symmetric tensor at weight $b$. Insert $P_\lambda(Z^{-1})$ on the $SU(M)$ torus. Divide by the vector vacuum. In the symmetric-tensor Cauchy expansion the term indexed by $\mu$ has coefficient $b^{|\mu|/2} b_\mu B_\mu$, where $b_\mu$ is the reciprocal stable squared norm. On projection, type A orthogonality up to a determinant power forces $\mu=\lambda+(l)^M$. As $M$ is odd and the two sizes are even, $l=2k$. Thus the coefficient at $b^{|\lambda|/2+kM}$ for $k\ge0$ is
$$
 R^A_{\lambda+(2k)^M}(t^M)\,B_{\lambda+(2k)^M},\qquad
 R^A_\mu(v)=\prod_{(i,j)\in\mu}
 \frac{1-v q^{j-1}t^{1-i}}{1-v q^j t^{-i}} .
$$
There may be finitely many negative values of $k$, irrelevant to the limit.

At each fixed order in $q,t$ the only freely repeated upper letter is the undifferentiated symmetric tensor $S$. Its invariant ring is polynomial on $\det S$ of degree $M$ in $b$. As in [the symmetric Higgs residue](../parent/HIGGS.md#taking-the-residue-on-polynomials), the covariants for each finite coefficient representation are finite over this polynomial ring. Multiplication by $1-b^M$ therefore takes a finite difference with polynomial output. On putting $b=1$ this telescopes to the large-$k$ coefficient. Equivalently the output is the character on $\det S=1$. The centre of $SU(M)$ allows only this one residue class of exponents, also in the presence of the insertion. One can first use monomial insertions and then take the rational linear combination for $P_\lambda$.

The stabilizer of $S=1$ is $SO(M)$. The character of the quotient of the two Lie algebras is the traceless symmetric square. Its letter cancels because
$$
 \frac{t-q}{1-q}+\frac{1-t}{1-q}=1 .
$$
The trace gives the same singlet factor with or without insertion. Dividing by the vacuum therefore leaves the normalized odd orthogonal average of $P_\lambda$, since the restricted alphabet is invariant under inversion. Finally
$$
 \frac{R^A_{\lambda+(2k)^M}(t^M)}{R^A_{(2k)^M}(t^M)}
 = R^A_\lambda(q^{2k} t^M)\longrightarrow 1 .
$$
The limiting vacuum has nonzero constant term. This proves (17).

## Separating the new columns

For each $k$ choose an even $d$ large enough to apply [the stable theorem](STABLE.md) to $\lambda$ and the empty shape at width $d$ and to both shapes of (17) at width $d+2k$. These widths may grow. The old variables $w_j=q^{d-j}t^{h_j}$ do not change, since the old positions increase by $2k$ as well. The new entries are all odd and form $a S_{2k}$ with $a=q^d t^M$. Denote the old odd list by $Y$.

All one-column factors from the rectangle cancel in the ratio, as do the interactions within it. The even-list factor is precisely the one in the stable moment at width $d$. Write $R(b)=(1-b)/(1-(q/t)b)$. In the product $V$ of (5) the old column $j$ shortens the new cross products by
$$
 N-\left\lfloor\frac{M-h_j}{2}\right\rfloor=\lfloor h_j/2\rfloor
$$
factors for each rectangle column. At the $i$th such pair from the top set $b=q^{j-1}t^{M+1-2i}$. The surviving product is
$$
 \prod_{\ell=0}^{2k-1} H(q^{\ell+1}b)
 =\frac{R(b)}{R(q^{2k}b)}
$$
by $H(qb)=R(b)/R(qb)$. Multiplication over the complete pairs gives $R_\nu(t^{2N})/R_\nu(q^{2k}t^{2N})$.

Consequently (17) before passage to the limit has the exact right-hand expression
$$
 B_\lambda\,
 \frac{R_\nu(t^{2N})}{R_\nu(q^{2k}t^{2N})}
 \frac{\Phi_0(Y,a S_{2k})}{\Phi_0(a S_{2k})\Phi_0(Y)}.
 \tag{18}
$$
One cancels $\Phi_0(Y)$ in (5) first. The last quotient is invariant under common rescaling of all entries. Divide by $a$ to replace the moving width by the fixed arguments $q^{-j}t^{h_j-M}$ and the fixed scale one. Equivalently take any fixed even $d_0\ge|\lambda|$ for the last quotient, with $Y$ and $a$ formed at that width. Homogeneity and the stable theorem give the same expression.

Apply [the string limit (15)](STRING.md). For $y=w_j\in Y$ the argument $a/(qy)$ equals $t^{2N}q^{j-1}t^{1-h_j}$. Inversion interchanges the two halves of the splitting, as seen by transposing the determinant,
$$
 W(I^{-1},J^{-1})=W(J,I)
 \prod_{y\in I\sqcup J} y^{-(4m-3)},\qquad |I|=|J|=m .
$$
Thus the fixed-scale endpoint factor in (15) is precisely the bracket of (16).

For a common interpretation of the two limits one may take $q=Q z,\ t=U z$ with independent nonzero indeterminates $Q,U$ and use formal Laurent series in $z$. The projection in (17) stabilizes at every total order. In (15) each product over the string telescopes, the upper endpoint ratios have the factor $q^{k-1}$ times an expression of bounded order, and all remaining arguments are fixed nonzero Laurent monomials at each induction step. This gives the same limit coefficient by coefficient. The substitution is injective on rational functions of $q,t$.

Finally each side of (16) is rational in $T$ by [virtual Koornwinder continuation](../macdonald/POLES.md) and the finite determinant sum. They agree at infinitely many distinct $t^N$, proving (16) identically, including the finite-rank vanishing for shapes too long for the alphabet. The proof uses only the symmetric endpoint of the parent and its type A projection. It assumes no S-duality.
