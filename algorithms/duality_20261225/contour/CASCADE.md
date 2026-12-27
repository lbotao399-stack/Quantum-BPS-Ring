# Two successive restrictions of the marked products

[Questions](../CASCADE_TEST.md) · [Constant term](CONSTANT_TEST.md) · [Physical restriction](VACUUM.md) · [Rational matrices](cascade.py) · [Checks](CHECKS.md) · [Application](MIXED.md)

Separate one signed plane, retaining all its free letters. Use the defining even traces and their short descendants at $SO(2r+1)$ and $Sp(r)=USp(2r)$. These calculations are identities of **recipes modulo specified relations**. They describe the corresponding physical maps under [the partial-vacuum hypotheses](VACUUM.md) and the dimensions used in [the marked comparison](RELATIONS.md). For the ordered relative complex use [corrected restriction](../../centralizer_20261222/RANK.md).

## Coordinates

Let $j=2(E+J_L)$ and $e=2J_L$, with radial energy $E$ and left spin weight $J_L$. In transposed Taylor diagrams use $A=1,B=2,\ldots$ and a subscript for the letter count. Evaluate redundant recipes on seven planes, select independent columns and solve for the full list in these coordinates over the rationals. Compare with the character dimension of the universal input. Lower evaluations use the **same columns**.

In the following table take the kernel of full diagonal evaluation on this universal input, then divide out the relations at the given rank. Call the resulting space the zero-Cartan multiplicity. The columns for $EDCB,FCCB$ are exactly the last two of the [rank-three comparison](../../so7_sp3_mixed_20261223/README.md#coordinates-for-the-18-products). All 67 recursive recipe lists agree. At $FECB$ use the two [rank-four axes](../mixed/line/basis.txt). In the other spaces take the first independent columns of the diagonal kernel after the relations, in the order of [the elimination](cascade.py). At $DCC$ these are columns 0 and 2, starting at zero.

| Rank | Input | Universal | Diagonal kernel | Relations | Zero-Cartan |
|---:|---|---:|---:|---:|---:|
| 2 | $DCC_8$ | 7 | 7 | 5 | 2 |
| 3 | $FCC_{10}$ | 30 | 10 | 9 | 1 |
| 3 | $EDCB_{12}$ | 69 | 57 | 55 | 2 |
| 3 | $FCCB_{12}$ | 77 | 59 | 57 | 2 |
| 3 | $FDCA_{12}$ | 161 | 107 | 105 | 2 |
| 4 | $FECB_{14}$ | 322 | 133 | 131 | 2 |

For rank two use the [weak spectrum](../../sp2_window_20261221/PHYSICAL.md) and the [first division](../../sp2_window_20261221/PRODUCTS.md#first-division) with the [current and common preprojection assumption](../RANK3.md#protecting-a-divided-product-before-deciding-survival). Through $j=26$ at $e\le2$ the scan of 142 nonempty classical diagram and length positions gives just two multiplicities in excess of the marked Cartan rank, one each at $DCC_8$ and $CBBB_7$. Their lowest labels agree at $j=20$. At either end a classical product gives the first copy and a first divided product gives the second. There is no third copy by the state bound. Only $DCC_8$ is an even-length marked lowest input at these labels. Five propagated relations attain the bound $7-2=5$. In particular no zero-Cartan coefficient with $e\le2$ is available below 20.

## Removing symmetric singletons

The plane power of even degree $m$ is $\operatorname{Tr}X^m/2$. After separation it gains one free power $x^m$, where $x$ is the separated coordinate. In particular the defining quadratic $L$ itself gains $2x^2$. In a polarized expression a free singleton means either a scalar or one of the two odd dotted letters. The symmetric power of singletons is graded symmetric, so the two distinct dots may occur once each.

For a diagram $t$ obtained by appending a horizontal strip of $n$ boxes to $s$, the Taylor embedding has coefficient sum one and the dual projection has all entries one in the [path convention](../../g2_d2_20261219/FRAMES.md#the-remaining-letters). A box in column $j$ and row $i$ has content $j-i$. To choose the first box of content $c$ use
$$
 \frac1n\prod_{\substack{b\ne c\\\text{other strip contents}}}
             \left(1+\frac1{b-c}\right)
$$
and recurse. A choice preceded by another box in the same row has zero coefficient. All contents are distinct. The sum is one by the coefficient of $1/z$ at infinity in the partial fractions of the product of $(z-b-1)/(z-b)$ over the strip. For a consecutive pair with content difference $d$ the exchange has diagonal $1/d$ and swapped coefficient $1-1/d$ when the swap is allowed. The two step orders above have ratio $(d+1)/(d-1)$, giving the invariant vector. This fixes the embedding also on the super space by the same permutation idempotents.

To remove a strip with lower diagram $w$, follow the last step of the recipe.

* When the last power is put on the free plane, remove that entire power and recurse to $w$ on the parent. A simultaneous translation cannot give free singletons.
* When the last step stays on the lower block, recurse on the parent to each predecessor of $w$ for that step, then append the step there. Interchange the removed strip and the last step by adjacent exchanges. The component on the new intermediate diagram is obtained by the dual projection above.

These are all terms because the separated power adds, and the supersymmetries act on each factor. A slot appended by a translation on a free letter gives a nonsingleton. At each stage verify that applying the result to **every** redundant input recovers its directly computed column. At the end check that every relation maps into the lower relations, and solve modulo those relations. The degree-four projection therefore keeps both successive quadratic removals and removal of an entire quartic.

## Matrices and exchange

In the table below the middle column maps from rank four at $FECB_{14}$ to the indicated rank-three type. The last maps from that type to rank two at $DCC_8$. Columns are input coordinates. At $FCC$ the two removed degrees are four and two, respectively. At the other three types they are two and four.
$$
\begin{array}{c|c|c}
 &4\longrightarrow3&3\longrightarrow2\\ \hline
 FCC_{10}&\begin{pmatrix}0&375/29\end{pmatrix}
           &\begin{pmatrix}8/45\\256/45\end{pmatrix}\\[2pt]
 EDCB_{12}&\begin{pmatrix}0&-20480/29\\0&-7680/29\end{pmatrix}
           &\begin{pmatrix}0&1/12\\1&0\end{pmatrix}\\[2pt]
 FCCB_{12}&\begin{pmatrix}0&4480/87\\0&560/29\end{pmatrix}
           &\begin{pmatrix}0&1/12\\1&0\end{pmatrix}\\[2pt]
 FDCA_{12}&\begin{pmatrix}0&0\\0&150/29\end{pmatrix}
           &\begin{pmatrix}-1/4&2/9\\0&64/9\end{pmatrix}
\end{array}
$$
In particular
$$
 \begin{pmatrix}0&1/12\\1&0\end{pmatrix}
 \begin{pmatrix}8\\3\end{pmatrix}
 =\begin{pmatrix}1/4\\8\end{pmatrix},
 \qquad
 \det\begin{pmatrix}0&1/12\\1&0\end{pmatrix}=-1/12 .
$$
Every nonzero two-step image is on the line $(1,32)$.

As an independent consistency test exchange the two free planes before taking any quotient. In the order $(ECCA,EDC,FCC)$ for intermediate length ten and $(EDCB,FCCB,FDCA)$ for length twelve the exchange from the first list to the second is
$$
 \begin{pmatrix}
 -16/35&-3/5&-48/5\\
 -1/10&-7/20&7/10\\
 -9/14&1/4&1/2
 \end{pmatrix}.
$$
The reverse exchange gives its inverse. The direct two-step matrices agree in all $3\cdot7\cdot322=6762$ entries. After quotienting only the last column on the length-ten side contributes. For example $(-48/5)(8/45)(375/29)=-640/29=(-7680/29)/12$.

## What one plane cannot see

Every positive free degree has even free length. With at least two letters, a nonsingleton on the free plane leaves interacting excess at most one. There the marked restriction to the full diagonal is injective in the required range. For singletons use horizontal-strip removal at fixed excess two. Among the [lower types](labels.txt), $GDC,HCC,GCCA$ have first row too long to occur. The four types in the table exhaust nonzero possibilities. This argument uses that the coefficients have zero Cartan value separately in each free monomial. Thus **all positive free degrees kill the first axis**.

For free degree zero one must work at level 34 at rank three. Propagate only the relations already proved through level 30, without filling any higher parent by its diagonal kernel. The rational ranks are
$$
\begin{array}{c|rrr}
 &\text{universal}&\text{diagonal}&\text{generated relations}\\ \hline
 EECB_{14}&19&0&19\\
 FDCB_{14}&54&0&54\\
 FEBB_{14}&47&0&47\\
 FECA_{14}&68&5&63\\
 FECB_{14}&322&24&298
\end{array}
$$
At every row the last two ranks add to the first. Both axes, the 131 rank-four relations and both products from $FCCB_{12}$ vanish modulo the 298 generated relations. Therefore the **full** one-plane map has rank one on the two rank-four axes. It cannot distinguish two lines with nonzero second coordinate if the scale is free.
