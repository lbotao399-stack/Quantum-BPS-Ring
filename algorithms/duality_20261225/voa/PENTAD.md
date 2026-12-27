# A five-point difference that disappears on the Schur locus

[Prediction](../SCHUR_PENTAD_TEST.md) · [Contractions](ribbons.cpp) · [Exact polynomials](pentad.py) · [Independent colour bases](matrices.py) · [Reproduction](CHECKS.md)

At each separated point use the scalar quartic $\operatorname{Tr}X^4$ in the defining representation. The polarization can vary with the insertion. Put $w_{ij}=w_{ji}$ for the scalar coefficient of the propagator between points $i,j$, with the inverse defining trace form on the two colour slots. There are no self-contractions. Compare the Wick sums in $SO(2r+1)$ minus $USp(2r)$ under this scalar identification.

At two, three and four points the difference is zero for every propagator monomial. At five points let $P$ be the alternating pentad
$$
 P(w)=\sum_{\substack{(i_1,\ldots,i_5)\\\text{undirected five-cycles}}}
 \operatorname{sgn}(i_1,\ldots,i_5)\,
 w_{i_1 i_2}w_{i_2 i_3}w_{i_3 i_4}w_{i_4 i_5}w_{i_5 i_1}.
$$
Each of the twelve cycles occurs once. Rotation and reversal are even permutations. The full difference, also the connected difference since all lower ones vanish, is
$$
 \boxed{-128r(r-1)(r+1)(2r-1)(2r+1)(2r+3)\,P(w)^2.}
 \tag{1}
$$
In particular equality of the two quartic metrics and their three- and four-point Wick functions does not imply equality of every Wick network. The statement is about the specified polynomial in the propagators at the two free ends. General separated half-BPS functions at finite coupling need additional dynamical data.

## Two matrix projectors

At $v$ vertices assign nonnegative edge multiplicities $m_{ij}$ with incident sum four at each vertex. A fixed graph gives the monomial with those powers and Wick multiplicity
$$
 \frac{(4!)^v}{\prod_{i<j}m_{ij}!}.
$$
The multilinear tensor of the quartic is averaged over three unoriented cyclic orders, since transposition reverses a trace of four letters with positive sign for either form. At each of the $2v$ propagators use the projection
$$
 Z\longmapsto \tfrac12(Z-J^{-1}Z^{\mathsf t}J)
$$
with the symmetric identity matrix or the standard real alternating matrix $J$. For rows and columns $(i,j),(k,l)$ on two matrix entries the exchange term identifies $i=l,j=k$. In the orthogonal twisted term take $k=i,l=j$ and sign minus. In the symplectic twisted term take $k=\bar i,l=\bar j$ and sign $-s_i s_j$, where $\bar i$ is the partner of $i$ and $s_i=J_{i\bar i}=-s_{\bar i}$. These follow directly from the second term of the projection paired by the trace.

Identify each column with the next row at its vertex. Propagate the identifications around the resulting closed colour paths. An inconsistent flip or a sign odd in one free choice gives zero. Each remaining path gives the matrix size, with the propagated sign retained. [The integer enumerator](ribbons.cpp) sums these coefficients before division by $3^v2^{2v}$. It computes the two polynomials independently. They also satisfy the negative-size relation with sign $(-1)^v$. [The comparison](pentad.py) substitutes sizes $n+1,n$ with $n=2r$ by the binomial formula and restores the Wick multiplicities.

For five points the ten digits below give the edge powers in lexicographic order starting with $12,13,14,15$. Divide each difference by the coefficient in (1). The two numerical columns give the actual coefficients at $r=3$.

| Powers | Labelled graphs | $SO(7)$ | $USp(6)$ | Factor |
|---|---:|---:|---:|---:|
| 0004220200 | 10 | 61,182,576 | 61,182,576 | 0 |
| 0013211200 | 60 | 23,307,648 | 23,307,648 | 0 |
| 0013310101 | 15 | 36,970,752 | 36,970,752 | 0 |
| 0022202200 | 12 | 18,569,376 | 19,537,056 | 1 |
| 0022211110 | 30 | 40,139,904 | 38,204,544 | $-2$ |
| 0112121110 | 30 | 50,819,328 | 52,754,688 | 2 |
| 1111111111 | 1 | 112,315,392 | 100,703,232 | $-12$ |

The polynomial for the doubled five-cycle in increasing powers of $n$ has coefficients
$$
 (0,-192,-64,240,80,-48,-16).
$$
It is $-16n(n-2)(n-1)(n+1)(n+2)(n+3)$. The factors in the table agree on all 158 labelled graphs with direct multiplication of the twelve-term pentad. The [separate calculation](matrices.py) uses explicit skew matrices and symplectic block matrices. It takes a trace of the fifth power of the quartic on symmetric pairs of adjoint indices. The test uses dimensions 231 and 666 at ranks three and four, respectively. The rank-four values are $91\,459\,584$ and $96\,781\,824$, with difference $-5\,322\,240$.

## Why Schur data do not see (1)

Use $a_i X+b_i Y$ at distinct holomorphic coordinates $z_i$. Then
$$
 w_{ij}=\frac{a_i b_j-b_i a_j}{z_i-z_j}.
$$
For generic data interpolate $b_i/a_i=U(z_i)/V(z_i)$ by two polynomials of degree at most two. Five homogeneous linear equations in six coefficients suffice. Generically the denominator is nonzero at every point and the solution is unique up to scale. For example choose the data of a coprime quadratic pair with neither denominator nor common factor vanishing at the points. Any second solution has the same cross product by its five zeros and degree at most four.

The antisymmetric numerator $V(z_i)U(z_j)-U(z_i)V(z_j)$ divided by $z_i-z_j$ is bilinear in $(1,z_i),(1,z_j)$ for a symmetric two-dimensional form. Reinstating the row factors $a_i/V(z_i)$ gives a Gram completion of rank at most two. The pentad evaluated on such a Gram matrix is an alternating multilinear function of five **symmetric squares** of two-vectors. Those squares lie in a space of dimension three. Thus $P=0$. Polynomial continuation after clearing the point differences proves the result for all polarizations. This independent Wick test agrees with the [global current comparison](GLOBAL.md) and exhibits a cancellation that is invisible in separate colour graphs.

For generic four-dimensional null scalar polarizations the five off-diagonal propagator rows are not so constrained. At fixed distinct Euclidean points, prescribe the complex symmetric Gram matrix with diagonal zero and off-diagonal entries equal to the desired weights times the corresponding scalar propagator denominators. It is realized in the complex six-dimensional scalar space by congruence, since its rank is at most five. Taking unit weights along one cycle and zero elsewhere gives $P^2=1$. This is an explicit free-end difference outside Schur kinematics. It is not by itself a violation of inverse-coupling duality.
