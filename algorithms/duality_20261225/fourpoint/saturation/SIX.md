# Two individual weights at dimension six

[All scalar eigenvalues](README.md) · [Reflection signs](../FLAG.md) · [Cut and join check](six.txt)

Take $p=2$, $n=6$ and any $r\ge2$. In the reflection-odd sector the two one-loop eigenvalues of $D_2$ and their shares of the leading charge-one dimension trace **within this sector** are
$$
 \begin{array}{c|cc}
 D_2&16(r+1)&24(r+1)\\ \hline
 \text{share}&3(r+2)/(5(r+1))&(2r-1)/(5(r+1)).
 \end{array}
$$
The sector total is $-1/8$ of the signed trace [(5)](../LOG.md) at $n=6$. Thus at rank two the shifts are respectively $14/5$ and $7/10$, the even sector contributes $-63/2$ and the total is $-28$. As usual a shift is summed within the corresponding one-loop cluster if other field contents coincide.

## Two trace words

Take the unnormalized alternating sum over the five distinct flavours $(X,\Phi^{13},\Phi^{14},\Phi^{23},\Phi^{24})$. Denote those five slots by numerals 1 through 5 and an extra $X$ by 0. Let $U,V$ be the alternating sums of
$$
 \operatorname{tr}(012)\operatorname{tr}(345),\qquad
 \operatorname{tr}(012345)
$$
respectively. The simultaneous evaluation of (6) at the identity gives $(-24,12)$. Cutting and joining gives
$$
 D_2 U=24(r+1) U,\qquad D_2 V=4U+16(r+1)V .
$$
All coefficients are affine in rank before using any identities. The [two constant and linear rows](six.py) are checked explicitly. The two independent vectors are $U$ and $V-U/(2(r+1))$, distinguished by the eigenvalues. The [multiplicity calculation](counts.py) gives dimension two already at rank two and at stability.

## The upper weight

With $C=2(r+1)$ and $D=r(2r+1)$ the squared free norm of $U$ is
$$
                 108 C^2D(D-3).
$$
To see this use a trace-orthonormal basis with structure constants fixed by $[T_i,T_j]=\mathrm i f_{ij}{}^k T_k$, the imaginary unit on the right. Lower the last index with the trace form. Each three-trace is $\mathrm i f_{ijk}/2$ since its reversal is negative. The alternating sum reduces to $-6$ times the three signed pairings of the four transverse fields, with an $X$ in each structure constant. For a square of one pairing the two Wick assignments of $X$ give $C^2D^2+C^2D$. For distinct pairings they give $-2C^2D$ including the permutation sign, by contracting the one common transverse slot and the paired $X$ in each structure constant. There are three diagonal and six ordered off-diagonal terms. This gives the stated answer.

The normalization in [(7)](../LOG.md) supplies $2^{-6}$ relative to the unnormalized matrix trace evaluation. With the first four colours of flavours 1 and 2 and the first two of 3 and 4, the top coefficient of $\det T\det(T_{12})$ is 1,512. For example the generating function with symmetric source $H$ on this subspace is $\det H\det(H_{12})$. Acting by $\det(2\partial_H)$ leaves $252\det(H_{12})$ by direct expansion of the four by four determinant. Acting by $\det(2\partial_{H_{12}})$ gives a further factor six. Hence
$$
 |\langle F_-|U\rangle|=24\cdot1512/64=567,\qquad
 \|F_-\|^2=\frac{59535}{16r(r-1)(r+1)(2r-1)(2r+1)(2r+3)}
$$
by [(11)](../FLAG.md). The fraction in the upper eigenline is therefore
$$
 \frac{567^2}{108C^2D(D-3)\|F_-\|^2}
 =\frac{2r-1}{5(r+1)}.
$$
The other share is the complement. At rank two [direct component multiplication](krylov.txt) gives the normalized resolvent $(x-336/5)/((x-48)(x-72))$ with exactly these two residues.
