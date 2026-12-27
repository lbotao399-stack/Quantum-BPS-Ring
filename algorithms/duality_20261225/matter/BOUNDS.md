# Which flavour modules can occur?

[Question](../MATTER_ALGEBRA_TEST.md) · [Strong generators](OPEN.md) · [Construction](TOWER.md) · [Pairings](PAIRING.md)

Use the relative Schur algebra of $SU(N)$ with $2N$ full flavours, $N\ge3$. The currents are the traceless flavour matrix and its trace current $J$ in [Beem et al.](https://arxiv.org/abs/1312.5344), (5.27)–(5.29). Their levels are $-N$ for $\mathfrak{sl}_{2N}$ with the defining trace, and $-2N^2$ for $J$. Write $B_+$ for the determinant of the charge $+1$ letters, $B_-$ for the opposite determinant. Both have weight $N/2$ and transform as the middle exterior power of the defining flavour space. Use $\omega_i$ for the $i$th fundamental weight. An affine primary means a finite irreducible flavour multiplet annihilated by every strictly positive mode of both current families. Multiplicities refer to actual subspaces of primaries before any assumption of complete reducibility.

## The allowed rectangles

Use the stress-tensor and traceless quadratic relations (5.32)–(5.35) of the cited paper. These are cohomological identities. The stress tensor equals the sum of the affine and abelian Sugawara tensors. The traceless part of the symmetrized square of the traceless current matrix vanishes. Only those two equalities are needed. Equivalently take the traceless part of the gauge moment map between a quark and its dual. Applying the residue to the same expression with that moment replaced by the antighost gives the traceless symmetrized square, with the normal-product derivatives from the second contraction.

Take a finite highest vector with decreasing traceless weight entries $\lambda_1,\ldots,\lambda_{2N}$. Applying the weight-preserving quadratic mode to the top leaves the symmetrized products of horizontal generators alone. The diagonal entries
$$
 \lambda_i^2+
 \tfrac12\sum_{\substack{j<i\\\text{positive roots ending at }i}}(\lambda_j-\lambda_i)
 +\tfrac12\sum_{\substack{j>i\\\text{positive roots starting at }i}}(\lambda_i-\lambda_j)
$$
must all agree. Subtracting neighbours gives
$$
 (\lambda_i-\lambda_{i+1})(\lambda_i+\lambda_{i+1}+N-i)=0 .
$$
At a strict drop the sum equals $i-N$. This cannot hold at two drops since the required sum increases while the entries decrease. For one drop of size $m$ at $i$ the sum is $m(1-i/N)$, giving $i=N$. Thus only $m\omega_N$ with $m\ge0$ occurs, including the singlet at zero.

The gauge centre forces the charge to be $Nn$ for an integer $n$. The flavour centre then gives $m=n\bmod 2$. For the standard form on the flavour weights, $(\omega_N,\omega_N)=N/2$ and $(\omega_N,\rho)=N^2/2$ with $\rho$ the half sum of positive roots. The two Sugawara terms give
$$
 h=\frac{m^2 N/2+mN^2}{2N}-\frac{n^2}{4}
   =\frac{mN}{2}+\frac{m^2-n^2}{4}.
$$
The elementary letter bound $h\ge N|n|/2$ implies $m\ge |n|$. Hence there are nonnegative integers $a,b$ with
$$
 a=(m+n)/2,\qquad b=(m-n)/2,\qquad
 h_{a,b}=\frac N2(a+b)+ab .
$$
Denote the multiplicity space of these primary copies by $U_{a,b}$. Absent negative labels mean zero. The vacuum gives $\dim U_{0,0}=1$.

## Lowest powers and a common kernel

The tensor product of the middle exterior power with the rectangle $m\omega_N$ has only the two possible rectangles $(m\pm1)\omega_N$, each once when dominant. Indeed add a vertical strip of size $N$ to $N$ equal rows. To stay rectangular modulo full columns of height $2N$ one must fill either the entire upper or entire lower half.

Act on the entire primary multiplet by the whole family $B_+$ or $B_-$. The lowest nonzero power of the insertion coordinate $z$ in this collection has primary coefficients by the current Ward identity
$$
 [J_j,B(z)]=z^j(J_0 B)(z)
$$
and its traceless counterparts. Here the currents have expansions in powers $z^{-j-1}$. The tensor rule and weight differences leave two powers in each case.

| Insertion | Smaller rectangle | Power | Larger rectangle | Power |
|---|---|---:|---|---:|
| $B_+$ | $(a,b-1)$ | $-N-a$ | $(a+1,b)$ | $b$ |
| $B_-$ | $(a-1,b)$ | $-N-b$ | $(a,b+1)$ | $a$ |

Take the lowest flavour component of each determinant acting on a highest vector at the more singular power. Call the two multiplicity maps $D_+,D_-$. These components detect the unique smaller channels, since their dual finite coupling is the highest Cartan product. The two maps have zero common kernel for $a+b>0$. To see this suppose a nonzero top vector lies in it. The whole corresponding multiplet then has products starting at least at powers $b,a$. Choose two components $A,B$ of opposite charge with nonzero vacuum pairing. In the notation $A_{(t)}=[z^{-t-1}]A(z)$ the commutator on this vector $v$ is
$$
 [A_{(t)},B_{(N-2-t)}]v
  =\sum_{\substack{0\le j<N\\\text{singular coefficients}}}
     \binom tj (A_{(j)}B)_{(N-2-j)}v .
$$
Taking the first component of positive charge, the left side vanishes for $-b\le t\le N-2+a$. The right side is a polynomial of degree $N-1$ with nonzero top coefficient from the vacuum. There are $N-1+a+b$ roots, which is impossible.

## Two successive lowerings

For $a,b>0$ take the two lowest flavour components at $z,w$ in the order $+,-$, on the same highest vector. Project to weight $h_{a-1,b-1}$. All singular and constant terms at $z=w$ vanish in this projection. Indeed they are [current polynomials](OPEN.md#why-no-extra-baryonic-strong-generators-are-required), whose modes cannot take an affine primary to a lower weight. Reorder the currents with positive modes to the right to see this last assertion.

Multiply the projected function by $z^{N+a}w^{N+b}$. It is regular at $w=0$ by the pole bound and at $z=0$ by locality in the reverse order. With no diagonal pole it is a polynomial of total degree
$$
 2N+a+b+h_{a-1,b-1}-h_{a,b}-N=1.
$$
It vanishes on the diagonal. At $w=0$ and $z=0$ its coefficients are the two successive lowerings, with the same exchange sign because the baryons are even. Consequently
$$
 D_+D_-=-D_-D_+ .
$$
Any two paths to the vacuum agree up to sign after commuting adjacent unlike steps. By the common-kernel result, the collection of paths is injective by induction. There is at most one independent path, so $\dim U_{a,b}\le1$. This includes the axes. For comparison the [orthogonal fermionic calculation](../../quantum_fortuity_20261224/tower/PROOF.md#two-successive-lowerings-commute) has the opposite exchange sign. Existence and nondegenerate pairing still have to be proved.
