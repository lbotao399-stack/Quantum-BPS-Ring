# How many scaling dimensions have a charge-one correction?

[Stress singlet](../SINGLET.md) · [Logarithm](../LOG.md) · [Norm](../FLAG.md) · [Analytic odd weights](SIX.md) · [Tests](../TRACE_TEST.md)

For $USp(2r)$ take the internal highest weight $[0,n-4,0]$ on scalar words of length $n=2p+2$ with $1\le p\le r$. The leading coefficient in the first instanton sector has power $g_{\rm YM}^{2(r-p)}$. The logarithm has rank one, yet projecting it on distinct one-loop eigenvalues gives many nonzero shifts. In the following cases **every scalar-word eigenvalue is simple, nonzero and detected**. Even and odd mean reflection parity of the internal invariant tensor. The last column counts distinct eigenvalues. At degeneracies with nonscalar operators, the result refers to the sum of shifts in the corresponding one-loop cluster.

| $n$ | Symplectic rank $r$ | Even dimension | Odd dimension | Eigenvalues |
|---:|---|---:|---:|---:|
| 4 | $r\ge2$ | 4 | 0 | 4 |
| 6 | 2 | 17 | 2 | 19 |
| 6 | $r\ge3$ | 21 | 2 | 23 |
| 8 | 3 | 71 | 9 | 80 |
| 8 | $r\ge4$ | 76 | 9 | 85 |
| 10 | 4 | 199 | 30 | 229 |
| 10 | 5 through 10 | 204 | 30 | 234 |
| 12 | 5 | 476 | 75 | 551 |
| 14 | 6 | 1,007 | 172 | 1,179 |

The [four-scalar proof](../CYCLIC.md) also applies to all other simple types, with two invisible directions in $D_4$. The remaining rows use the exact calculations below. No assertion about eventual simplicity is based on extrapolating these numbers.

## An independent count with every finite-colour identity

Let $\pi$ be a cycle type of $S_n$, with $m_j$ cycles of length $j$. Use the [internal multiplicities](../FLAG.md#counting-the-reflection-signs) as permutation modules. The even character counts unordered sets of two disjoint pairs fixed by the permutation. It equals
$$
 3\binom{m_1}4 +m_2\binom{m_1}2+3\binom{m_2}2+m_4 .
$$
For the odd character start from five alternating inputs and quotient by the six-slot relation with the null vector. This is the image of the boundary on oriented five-element subsets, given by contraction with the sum covector. It is $\wedge^4$ of the standard $(n-1)$-dimensional permutation representation after removing the constant line. Its character is
$$
 [t^4]\frac{\prod_{j\ {\rm cycles\ of}\ \pi}(1-(-t)^j)}{1+t}.
$$

On the colour side the adjoint is the symmetric square. In $V^{\otimes 2n}$ take partitions of $2n$ with even columns and at most $2r$ rows. These are exactly the Schur functors admitting a symplectic invariant, with invariant dimension one. Project to symmetry in each of the $n$ pairs. On the corresponding permutation character each cycle of length $j$ on the pairs gives two $j$-cycles or a single $2j$-cycle with weights one half. This follows by the parity of the independent swaps around the cycle. [counts.py](counts.py) evaluates the resulting symmetric group characters by rim hooks. Multiply by either internal character, divide by $\prod_{j\ {\rm lengths}}j^{m_j}m_j!$ and add over cycle types. These dimensions increase weakly with rank since each allowed shape contributes a nonnegative multiplicity, and stabilize by $r=n$. Equality with that upper bound at smaller rank suffices. See [counts.txt](counts.txt), [six.txt](six.txt) and [eight.txt](eight.txt).

## The row and the operator without a basis of independent traces

[traces.py](traces.py) uses the full spanning list of cycles in fundamental indices. The even sector labels two metric pairs and fills the remaining slots with $X=\Phi^{12}$. The odd sector antisymmetrizes the five flavours other than $\bar X=\Phi^{34}$, with the remaining slots again filled by $X$. Cyclic shifts, reversal with sign $(-1)^{\rm length}$, trace permutations and the two kinds of flavour symmetry give the reduced list. It can still contain both internal and gauge relations. Evaluate the [instanton row](../LOG.md#which-fields-attain-the-bound) at the identity symmetric matrix, using **minus** a four-dimensional trace for each defining trace. The unknown common factor is nonzero by (11).

Apply the [one-loop vertex](../SINGLET.md#a-small-matrix-for-all-types) by inserting commutators in the two acted-on slots. The explicit colour completeness identities with a trace-orthonormal Lie basis $T_i$ are
$$
 \begin{aligned}
 2\sum_{i\ {\rm generators}}\operatorname{tr}(T_i A T_i B)
     &=\operatorname{tr}A\,\operatorname{tr}B+
           \operatorname{tr}(A^t B),\\
 2\sum_{i\ {\rm generators}}\operatorname{tr}(T_i A)\operatorname{tr}(T_i B)
     &=\operatorname{tr}(AB)-\operatorname{tr}(A^t B).
 \end{aligned}
$$
The transpose is symplectic, hence reverses the word with one minus sign per letter. An empty trace is $2r$. A flavour contraction joins the two old partners and creates a new metric pair. A contracted metric pair gives six, two identical null vectors give zero, and every contraction on the alternating tensor vanishes. This constructs an integer matrix for $2D_2$, affine in $r$.

If $u$ is the instanton row, every row $u(2D_2)^j$ descends through **all** relations because it is evaluation of an actual invariant after a well-defined action. Pullback of the dual of the true space to functions on a spanning list is injective. Thus with true dimension $b$, finding rank $b$ on the powers $1,\ldots,b$ proves simultaneously that there is no zero eigenvalue and that the row is cyclic. A nonzero minor over a prime gives this rational lower bound. Self-adjointness makes the spectrum simple in the scalar-word space and the row nonzero on each eigenline. Each eigenline has definite reflection parity, so no cancellation in the first shift on that line is possible by (9).

At the five threshold ranks [two primes](traces.txt) give the entire independently counted dimension. Through rank four the minimal polynomials are also recovered by exact annihilation of the row on the spanning list. The two parity polynomials at rank three are irreducible of degrees 71 and 9. Those at four are irreducible of degrees 199 and 30.

## Uniform proofs at six and eight

For length six above rank two there are exactly 23 independent columns. [six.py](six.py) interpolates the determinant of the row powers zero through 22, with degree bound $23\cdot22/2$. Its degree is 231. Its only integral roots are $0,-1,-2,-4,2$ by exact factorization. The separate determinant of the operator has only negative integral roots. See [the factors](six.txt).

For length eight above rank three there are 90 columns and 85 independent ones. Use the fixed minor discarding zero-based columns $83,85,86,88,89$ from the joint even-then-odd list sorted as in the code. Rows are the powers **one through 85**. The determinant has degree at most $85\cdot86/2=3655$. [eight.py](eight.py) evaluates it exactly at the 3,656 consecutive integers from 4 to 3,659 and tests each for nonvanishing. At the last point the backward differences of orders 0 through 3,404 are strictly positive, with 251 further zeros. The bound makes the last difference constant. Each next step adds the newly advanced higher difference to the current difference, in descending order. Induction shows the determinant stays strictly positive at **all** larger integers. This proof uses exact signs of full integers. The [printed residues and bit lengths](eight.txt) serve to compare replays.

## Independent component calculation and reproduction

[fock.py](fock.py) works directly in 60 symmetric-field components at $r=2,n=6$, without trace cutting. The diagonal covariance is one and the off-diagonal covariance is one half. The exterior functional becomes a Pfaffian followed by averaging two copies of the plane volume. In symplectic coordinates with form $J$ the average for an ordered pair of increasing component pairs is
$$
 \frac{2J_{ij}J_{kl}+J_{ik}J_{jl}-J_{il}J_{jk}}{r(2r+1)} .
$$
Indeed the invariant tensor has one coefficient on the product of forms and one on the crossed antisymmetric pair. Vanishing of the exterior square of a plane volume fixes the ratio to two, and contraction with the form fixes the scale. The [direct Wick norms](fock.txt) reproduce (11). [krylov.py](krylov.py) computes integer moment matrices of repeated component interactions. A zero explicit norm of the polynomial residual proves annihilation. The [two polynomials and relative resolvents](krylov.txt) agree with the trace spectra. The odd residues are also computed [without diagonalization](SIX.md).

The [exterior check](bulk.py) independently verifies the eight-mode action, the scalar characteristic formula, the mode integrals and the free Gaussian norms. The [singlet code](singlet.py) uses Weyl characters and the published unitary matrices. [classical.py](classical.py) works over the polynomial ring in the dual Coxeter number and compares separate stress residues. These are the [bulk](bulk.txt), [singlet](singlet.txt) and [polynomial](classical.txt) outputs.

Run from this directory with Python 3.13 and python-flint 0.9, assertions enabled. The longest check is the all-rank argument at eight. Its clean replay used one processor and a peak of 58,654,720 bytes.

~~~sh
set -eo pipefail
for name in bulk singlet classical counts fock krylov traces six eight
do
    python3 -B "$name.py" | diff -u "$name.txt" -
done
cd ..
python3 -B cone.py | diff -u cone.txt -
~~~
