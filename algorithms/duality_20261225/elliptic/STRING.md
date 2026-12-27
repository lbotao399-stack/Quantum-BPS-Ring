# Adding a long geometric progression

[Pair residue](FUSION.md) · [Finite rank](RANK.md)

Use $S_n=(1,q,\ldots,q^{n-1})$, $r=q/t$ and $H,\Phi_0$ from [the determinant calculation](FUSION.md). For an even list $Y$ and a scale $a$ we prove
$$
\boxed{\displaystyle
 \lim_{k\to\infty}\frac{\Phi_0(Y,a S_{2k})}{\Phi_0(a S_{2k})}
 =
 \Phi_0(Y)\left\langle\prod_{y\in J}
 \frac{1-a/(qy)}{1-a/(ty)}\right\rangle_Y .}
 \tag{15}
$$
The right side means the [weight formula](DET_TEST.md) for $\Phi_0(Y)$ with the extra factor **inside** the sum. It requires no division by the sum of weights. Take generic arguments, $0<|q|<1$. The same calculation works in formal Laurent series in one parameter with $q$ of positive order, as used [at the Higgs residue](RANK.md).

## The two endpoints of the progression

For $n$ of the same parity as $|Y|$ normalize $\Phi_0(Y,a S_n)$ by dividing by
$$
 Z_{2k}(a)=\Phi_0(a S_{2k}),\qquad
 Z_{2k-1}(a)=q^{1-k}\Phi_0(a S_{2k-2}).
$$
The odd case is needed even for (15). We prove convergence of the normalized functions by induction on $|Y|$, starting with the empty list. View one free variable $x$ as the argument of a partial fraction expansion. There is no polynomial part. Besides the simple poles with another free variable the only possible poles are
$$
 x=ta q^{n-1},\qquad x=a/t.
$$
Every interior pole is killed by the next or preceding power of $q$ in [the residue (1)](FUSION.md). With $Y'=Y\setminus x$ and $c=t(1-q)/(t-1)$, the residues at these two ends are respectively
$$
\begin{aligned}
 &c A_{n-1}
 \prod_{u\in Y'}H(u/(a q^{n-1}))
 \frac{\Phi_0(Y',a S_{n-1})}{Z_{n-1}(a)}
 \frac{Z_{n-1}(a)}{Z_n(a)},\\
 &-\frac{c}{t} A_{n-1}
 \prod_{u\in Y'}H(tu/a)
 \frac{\Phi_0(Y',aq S_{n-1})}{Z_{n-1}(aq)}
 \frac{Z_{n-1}(aq)}{Z_n(a)},\qquad
 A_j=\frac{(1-q^{j+1})(1-t)}{(1-q)(1-tq^j)}.
\end{aligned}
$$
To see which pole survives, put
$$
 b_k=q^{2k-2}\frac{\Phi_0(S_{2k})}{\Phi_0(S_{2k-2})}.
$$
By [evaluation (2)](FUSION.md#consecutive-powers), $b_k$ tends to $t/(t-q)$. Homogeneity gives
$$
\begin{array}{c|cc}
 n&Z_{n-1}(a)/Z_n(a)& Z_{n-1}(aq)/Z_n(a)\\ \hline
 2k & a q^{k-1}/b_k & a/b_k\\
 2k-1 & q^{k-1} & 1 .
\end{array}
$$
Thus the residue at the pole moving to zero vanishes in the limit. The one at the fixed endpoint converges. For a pair of free entries $x=tb$ the multiplier from the string is
$$
 \prod_{i=0}^{n-1} H(aq^i/b)
 =\frac{(1-a/(qb))(1-aq^{n}/(tb))}
        {(1-aq^{n-1}/b)(1-a/(tb))}.
$$
Induction applies with the two entries deleted. This proves convergence of every term of the partial fraction expansion. It also shows that in the limit only the free pair poles and the fixed pole at $a/t$ can remain. The limit decays in each free variable separately, since it is a sum of simple fractions in that variable.

## Identification of the limit

At $x=tb$ the determinant sum on the right of (15) selects $x\in I,\ b\in J$, giving the same extra multiplier $(1-a/(qb))/(1-a/(tb))$. Apparent diagonal poles cancel by symmetry. The free pair residues of the two sides therefore agree by induction, starting with value one at $Y=\varnothing$. Since both decay separately, the difference must be a scalar times
$$
 \prod_{y\in Y}(y-a/t)^{-1}.
$$
At nonempty even size take one residue at $a/t$ and put a second entry equal to $a/q$. In the left residue $H(t/q)=0$. In the right residue the first entry must be in $J$. The second cannot be in $J$ since its numerator would vanish. If in $I$ the cross factor $a/t-r a/q$ vanishes. The scalar is therefore zero. This proves (15).
