# No stable zero at generic weights and even size

[Stable formula](STABLE.md) · [Finite rank](RANK.md)

For $2m$ odd columns the stable moment of the monic polynomial has order **exactly $m$ in $1-q$** at $q=1$ with generic $t$. In particular the sum of weights used in the [finite-rank formula](RANK.md) is not identically zero.

First take $2m$ independent variables $A$. For $\Phi_0$ use the [residue (1)](FUSION.md) and decay in each variable. Induction from the empty list shows divisibility by $(1-q)^m$, since every pair residue introduces $1-q$. The quotient at $q=1$ is
$$
 \left.\frac{\Phi_0(A)}{(1-q)^m}\right|_{q=1}
 =
 \sum_{\mathcal P\ {\rm perfect\ matchings\ of}\ A}
 \prod_{\{x,y\}\in\mathcal P}
 \frac{x+y}{(x-ty)(x-y/t)} .
$$
Indeed $H(u)=1$ at $q=1$ for independent arguments, and the two-variable kernel has residue $t/(t-1)$ at $x=ty$. This determines the whole function by its residues and decay. Divisibility holds in the polynomial numerator after clearing the pair factors, so the identity can be specialized even when entries coincide.

For $\Phi_1$ on $2l$ entries the original determinant formula is regular at $q=1$ for generic arguments. All pair residues vanish there. Separate boundedness gives a constant, evaluated at $S_{2l}$ by [(2)](FUSION.md#consecutive-powers),
$$
 \left.\Phi_1\right|_{q=1}=\left(\frac{t-1}{t}\right)^l .
$$
The Vandermonde and diagonal factors have been cancelled before specializing.

Now choose $-1<t<0$ to test nonvanishing. At $q=1$ the odd list $Y$ of (5) consists of negative numbers $t^{h_j}$, and the even list $X$ of positive ones. No pair denominator vanishes on either list. In the displayed matching sum on $Y$ every term has the same sign $(-1)^m$. All factors of $V$ are finite and nonzero, since the one-column exponents that occur as $h_i-2$ for odd heights are never zero, and the pair arguments in $H$ have even exponent at least two. This proves the order assertion. Inverting and scaling the odd list gives the unmatched contents and preserves nonvanishing of the sum of weights.
