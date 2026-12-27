# Reproducing the tensor and chain comparisons

[Unitary parent](README.md) · [Two chains](QUIVERS.md) · [Lift question](RANK_TEST.md) · [First arrows](BARYON.md) · [All Schur points](JACK.md)

## Three different series

The [fixed-vector-scalar proof](README.md) holds with $p=0$ at independent $t,q$ and chiral weights. The ordinary $\mathcal N=2$ Macdonald index keeps $w=pq/t$ fixed as $p$ tends to zero. Both chiral halves then remain, at weights $\sqrt w$ times opposite flavour monomials. The full index keeps both derivative weights. The tests below keep the same integral within each comparison.

### Independent derivative expansion

[pencil.py](pencil.py) performs the exact projection on the coefficient with total hyper charge $mk$, so that the determinant power is $2k$. Keep the exponent of the alternating letter separately. Normalize by the vector vacuum at $p=0$. To compute the stable orthogonal coefficient $B_\lambda$, remove the first column of height $l$, leaving $\sigma$. In the stable Gaussian of the [Macdonald calculation](../macdonald/README.md#the-insertion-uses-the-opposite-average) denote expectation by $L$ and elementary symmetric functions by $e_i$. Wick pairing between the two factors gives
$$
 L(e_l P_\sigma)=
 \sum_{\substack{0\le j\le l\\\text{cross degree}}}
 L(e_{l-j})L(e_j^\perp P_\sigma),\qquad
 L(e_{2h})=\prod_{i=1}^h\frac{t-q t^{2i-2}}{1-t^{2i}},\quad
 L(e_{2h+1})=0 .
$$
Here $\perp$ is the stable Macdonald adjoint. The first formula follows by translating the Gaussian with $\prod(1+z x_i)$, since the covariance is the Macdonald power-sum norm. For the second, its expectation is $(q z^2;t^2)_\infty/(t z^2;t^2)_\infty$. Expand the left by the vertical Pieri rule. The coefficient of $P_\lambda$ is one. The other terms have more rows at the same size, whereas all moments on the right use smaller size, apart from the empty case. This gives the recursion $\mathrm{stable}$. Projection of a signature then uses the [torus norm](README.md#type-a-projection) and a rectangular complement.

At positive order use Newton's identities to multiply by defining power sums, using $e_j(Z^{-1})=e_{m-j}(Z)/\det Z$ for inverse entries. For $X$ the character of the two weighted upper tensors and $V$ the traceless adjoint, the extra logarithm of the integrand above order zero is
$$
 \sum_{\substack{l\ge1\\\text{Adams powers}}}
 \frac{p^l}{l(1-p^l)}
 \frac{1-t^l}{1-q^l}
 \left[X^{(l)}+(q/t)^l(X^*)^{(l)}
 -(1+(q/t)^l)V^{(l)}\right].
$$
Superscript $(l)$ raises every weight to the $l$th power. Equating coefficients after logarithmic differentiation gives the factor $h$ at order $hl$ in the recursion, followed by division by the output order. With $j$ orders left at most $2j$ boxes can be removed. This bounds the excess above the final rectangle. For the initial repeated rows the largest allowed part is therefore $2k+j$.

[The receipt](pencil.txt) compares 382 complementary labels and 781 nonzero coefficients, 622 at positive order, in the two rational specializations shown. The largest order is eight and the largest unitary size is fifteen. Multiplying the dual tensor weights by two in the extra logarithm gives four unequal entries at size five. [direct.py](direct.py) separately sets $t=q^d$, for which $h(x)$ is the inverse product of $d$ theta functions $\theta(q^i x;p)$ for $0\le i<d$. It multiplies the Laurent series on the original gauge torus including the roots and toral factor. The three [direct cases](direct.txt) agree including their vacuum normalization. The finite comparisons leave the full elliptic transformation open.

### Weyl projection with every flavour

[quiver.py](quiver.py) uses twice the Weyl-shifted highest weight. Add the weights of each letter multiplied by the Adams degree, reflect into the dominant chamber with the Weyl sign, discard singular weights, and remove determinant shifts at the special unitary nodes. Accumulate complete powers by logarithmic differentiation with a separate variable for the number of letters. At a link, the two actions of the same Adams power are simultaneous. Once a node has no further letters, project it to the trivial representation.

The distance used to discard unreachable weights is the sum of the absolute defining coordinates for the signed groups and the minimum of that sum over determinant shifts for the unitary group. It is subadditive under tensor products by the highest-weight bound. A link can change either distance by at most one and costs one hyper letter. At two active nodes the remaining cost in letters is at least the old distance plus half the positive excess of the new distance over the old. At one node each tensor letter changes distance by at most two. These are lower bounds also for the Adams terms since they occur in the corresponding tensor powers.

The mode $\mathrm{full}$ assigns degrees three to each derivative and two to the adjoint scalar and upper hyper letters. It retains derivative imbalance, adjoint scalar degree and all hyper charges. The mass deformation specializes the scalar to $(pq)^{1/2}$. The test gives each derivative degree two and each hyper degree one. Indeed it uses the vector $(-p-q+2pq)/((1-p)(1-q))$ with hypers of coefficient $((pq)^{1/4}-(pq)^{3/4})/((1-p)(1-q))$. Equal derivative weights give the unrefined Schur series. The ordinary Macdonald and Schur tests retain twice the Schur weight. The former also retains the derivative degree including positive ghosts. See the [charge dictionary](QUIVERS.md#charge-convention) and [choice of sign](SIGN.md#what-this-proves-about-lifts).

[The charge receipt](quiver.txt) records nonzero counts, the charged subset, digests of the complete sorted tables and sums by degree. Every comparison is made before summing. For each Macdonald block $\mathrm{chains}$ also computes the Laurent polynomial in ghost number, retaining both ghost species. After undoing the exterior signs, let the total be $c$ and the absolute Euler coefficient be $h$. The [sign theorem](SIGN.md) proves that $h$ is the surviving dimension, so the sum of the ranks of the single-contraction differential is $(c-h)/2$. The table counts **pairs removed**, summed over charges at the displayed weight. For the unitary self-comparison the totals agree automatically, but the distribution over reflected charges can change.

| Theory or chain $(r,L)$ | Weight | Free dimensions | Ranks | Survivors | Blocks of unequal rank at this weight |
|---|---:|---:|---:|---:|---:|
| $SU(5)$ | 5 | 10,187 and 10,187 | 4,868 and 4,868 | 451 | 80 |
| $(3,1)$ | 6 | 53,187 and 52,835 | 26,352 and 26,176 | 483 | 51 |
| $(4,2)$ | 6 | 104,645 and 104,245 | 52,048 and 51,848 | 549 | 19 |
| $(5,3)$ | 6 | 195,584 and 195,464 | 97,252 and 97,192 | 1,080 | 17 |

For example at $SU(5)$ the ordinary weight-five trace is 43, while the inserted one is 451. At weight $7/2$ and charges $(-4,-1)$, zero derivative grade, the block is $1\to3$ versus $0\to2$. The ranks are one and zero. [baryon.py](baryon.py) checks [the formulas at every power](BARYON.md) for 64 choices of side, rank, length and power. It enumerates the extra letter at fixed charge and uses the multiplicity-one symmetric or alternating Littlewood expansion at the final node. It shares the elementary Weyl action with the complete series. [Fixed-charge dimensions](baryon.txt).

## Clean replay

Run in this directory with Python 3.13 and python-flint 0.9.0, assertions enabled. These commands reproduced all eight recorded outputs in a clean Git archive of `8ae62f1`. The largest measured resident size was 198,410,240 bytes. The last command is the [independent rank derivative test](../elliptic/COMMUTATOR.md).

~~~sh
set -eo pipefail
for name in verify_jack density six baryon direct pencil quiver
do
    python3 -Bu "$name.py" | diff -u "$name.txt" -
done
(cd ../elliptic && python3 -Bu commutator.py 6 | diff -u commutator.txt -)
~~~

For the correlation checks see [the independent polynomial comparison](SIX.md), [Jack and graph controls](verify_jack.txt) and [the two-slot matrices](CYCLE.md#the-odd-orthogonal-spectrum).
