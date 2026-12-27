# Two electric insertions distinguish every nonisomorphic signed pair

[Prediction at large winding](HAAR_TEST.md) · [Lower range](BLOCK_TEST.md) · [All weights for one line at ranks three and four](README.md)

Take $B_r=SO(2r+1)$ and $C_r=USp(2r)$. At zero Schur weight only Haar probability remains. Let $\chi_n(U)=\operatorname{Tr}_{\rm adj} U^n$ and use $\mathbb E$ for Haar expectation. For every $n\ge1$,
$$
 \mathbb E_{B_r}\chi_n=\mathbb E_{C_r}\chi_n=\min\{r,\lfloor n/2\rfloor\},\qquad
 \boxed{\displaystyle
 (\mathbb E_{B_r}-\mathbb E_{C_r})\chi_n^2=
 \begin{cases}
  2\lfloor(2r-n)/2\rfloor,& r<n\le 2r,\\
  0,&\text{otherwise}.
 \end{cases}}
$$
Thus the two-point electric comparison already fails at $n=r+1$ for every $r\ge3$, by $2\lfloor(r-1)/2\rfloor$. This difference cannot be repaired by any local operator lift preserving the index. S-duality transports electric to magnetic charges, so a general identity between electric products on both sides is not required.

## Projection

Use the positive roots in [the period computation](README.md#an-elliptic-integral-with-one-fourier-mode). The half sum of positive roots has coordinates $\rho_i=r-i+1/2$ in $B_r$ and $r-i+1$ in $C_r$. Write $W$ for the signed permutations. For a Weyl invariant Laurent polynomial $f$ in torus variables $x$, Weyl integration and the denominator identity give
$$
 \mathbb E f(U^n)=
 \sum_{\substack{w\in W\\\text{signed permutations}}}
   \det(w)\,[x^{(\rho-w\rho)/n}]f(x) .
 \tag{1}
$$
A nonintegral exponent has coefficient zero. For our two insertions the exponent must lie in the root lattice, which in type $C$ requires even coordinate sum. If the exponent is a root $\alpha$, preservation of the norm of $\rho$ forces $n=\langle\rho,\alpha^\vee\rangle$ and $w$ is its reflection by regularity. Here $\alpha^\vee$ is the coroot. The heights of the positive coroots are the union of the integer intervals $[1,2j-1]$ for $1\le j\le r$, with multiplicity. Indeed at each rank the new roots involving the first coordinate have these heights from one to $2r-1$ once each. Subtracting their count at $n$ from the constant $r$ proves the first formula.

## Above the rank

Suppose $r<n\le 2r$. All listed coordinates are positive, distinct and less than $n$. The signed permutations preserving their residues in (1) are independent exchanges with both signs reversed on pairs summing to $n$, and the possible sign reversal at $n/2$. The latter alone gives a unit coordinate, so it is excluded in type $C$ even when composed with any of the pair exchanges. Let
$$
 a=\lfloor(2r-n)/2\rfloor,\qquad m=\lceil(2r-n)/2\rceil .
$$
In $B$ there are $a$ pairs and $m-a$ singletons of this kind. In $C$ there are $m$ pairs. The selected coordinates are disjoint. Each exchange contributes a positive root with two unit entries and each singleton contributes one unit entry.

The constant coefficient of $\chi_1^2$ is $r^2+2r^2=3r^2$. At a root the coefficient is $2r$ plus the number of ordered decompositions into two roots.

| Exponent | Two-root decompositions | Coefficient |
|---|---:|---:|
| $B$ pair | $4(r-2)+2$ | $6r-6$ |
| $B$ singleton | $4(r-1)$ | $6r-4$ |
| $C$ pair | $4(r-2)+4$ | $6r-4$ |

For the pairs an unused coordinate can cancel in two signs and two orders. Two short roots in $B$ supply two more choices. In $C$ a doubled root at either occupied coordinate and the compensating difference supply four. In $B$ a singleton requires an extra coordinate splitting it into a pair and a singleton. For two selected exchanges the four unit entries have six ordered splittings into two pairs. For a selected singleton and exchange the three entries have six ordered splittings into one singleton and one pair. Three selections cannot contribute. Including the signs gives
$$
 \mathbb E_{C_r}\chi_n^2=3r^2-(6r-4)m+3m(m-1),\qquad
 \mathbb E_{B_r}\chi_n^2=\mathbb E_{C_r}\chi_n^2+2a .
$$
For $n>2r$ only the identity contributes. For example at $r=3,n=4$ the two answers are $15,13$. At $r=4,n=6$ they are $30,28$.

## At and below the rank

Use the power-map decomposition of [Rains](https://arxiv.org/abs/math/0008079v1). Here is a derivation from (1) specifying the end blocks. Group the coordinates by residues modulo $n$ up to sign. The remaining signed permutations preserve these blocks. At a pair of distinct opposite residues orient the coordinates to the same residue. After division by $n$ they form a consecutive string up to a common translation and permutation. Indeed the original list runs from its least positive value in unit steps, so the two oriented halves have adjacent endpoints. The stabilizer is the permutation group and the shift disappears in (1). This gives the Haar projection of a unitary group of the block size. Each such block has size at least two for $n\le r$.

At a self-opposite residue, the positive coordinates divided by $n$ are either $1,\ldots,d$ or $1/2,3/2,\ldots,d-1/2$ at block size $d$. Their signed permutations give the $C_d$ and $B_d$ projections respectively. In the latter case in type $C$, (1) includes the entire signed group. The odd-sum terms vanish against the actual integrand. The $d$ torus pairs from this half-integer block have the defining character of $B_d$ **minus one**. This subtraction matters even when the block is large.

Write $k=\lfloor n/2\rfloor$. A generic residue block contributes $W_i=V_i+V_i^*$, with $V_i$ the unitary defining representation and star its dual. Use $Z$ for an odd orthogonal defining representation and $A$ for a symplectic one. Each occurrence belongs to the block in that row. The original adjoint characters on the projected variables are

| Theory and parity | Apply | Input character |
|---|---|---|
| $B$ even $n$ | $\Lambda^2$ | $1+\sum_{\substack{1\le i\le k\\\text{residue blocks}}}W_i$ |
| $B$ odd $n$ | $\Lambda^2$ | $Z+\sum_{\substack{1\le i\le k\\\text{residue blocks}}}W_i$ |
| $C$ odd $n$ | $\operatorname{Sym}^2$ | $A+\sum_{\substack{1\le i\le k\\\text{residue blocks}}}W_i$ |
| $C$ even $n$ | $\operatorname{Sym}^2$ | $A+(Z-1)+\sum_{\substack{1\le i\le k-1\\\text{residue blocks}}}W_i$ |

The sums in the table range over the distinct generic residue blocks. The square operations act on characters, using the second power operation on the same torus element. All displayed signed blocks have positive rank.

Every unitary square contributes one singlet and three inequivalent nonsinglets of multiplicity one, by separating $V_i V_i^*$ and the two charged squares. Two different blocks give four distinct charged terms. In the first three rows the singlet multiplicity is $k$ and the cross terms with the first summand add $2k$. At odd $n$ the square of the signed block adds its adjoint. The squared character norm, equal to the second moment by reality, is
$$
 k^2+3k+4\binom{k}{2}+2k+\mathbf1_{n\ \mathrm{odd}}
 =3k(k+1)+\mathbf1_{n\ \mathrm{odd}} .
$$
For the last row $\operatorname{Sym}^2(Z-1)=\operatorname{Sym}^2 Z-Z$. This gives one singlet and two nonsinglets with coefficients $1,-1$. The square of $A$ gives one more nonsinglet and $A(Z-1)$ gives two. The products of a generic block with $A+Z-1$ give six. The different blocks or their central charges distinguish all these summands. Thus the norm is
$$
 k^2+3(k-1)+4\binom{k-1}{2}+6(k-1)+5=3k(k+1).
$$
This proves the remaining equality. The [independent character calculation](series.py) checks both individual moments for every winding through $2r+2$ at each rank from three to twelve.
