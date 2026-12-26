# Independent terminal tests

[Theorem](README.md) · [Raw output and input hashes](checks.txt) · [Charge counts](counts.py) · [Matrix contraction](wick.py) · [Pencil](pencil.py) · [Shear ranks](shears.py)

## Comparison with the cochain calculations

The direct count uses ordered species $(n_+,n_-;\theta_1,\theta_2,\theta_3)$. Here $n_\pm$ count the gauginos and $\theta_i$ the three scalars. The physical projection at terminal length is
$$
 2R_i=2\theta_i+n_++n_-,\qquad
 2J_R=n_+-n_-,\qquad j=2(R_1+R_2+R_3).
$$
The tables compare the full dimension of a position, without a fermion sign. The counts include the vacuum in every trivial sector. The column of incoming states counts only the terminal members of the removed pairs. A positive position has at least one survivor, and a hit position has at least one removed state.

| Group | Through $j$ | Positive magnetic positions | Surviving components | Hit positions | Incoming states |
|---|---:|---:|---:|---:|---:|
| $SO(7),Sp(3)$ | 30 | 2,382 | 256,901 | 54, 0 | 64, 0 |
| $SO(9),Sp(4)$ | 34 | 4,043 | 2,086,887 | 1,060, 0 | 6,864, 0 |
| $SU(3)$ | 36 | 4,875 | 147,736 | 0 | 0 |
| $SU(4)$ | 31 | 3,739 | 621,271 | 0 | 0 |
| $SU(5)$ | 27 | 2,529 | 586,544 | 0 | 0 |
| $SO(8)$ positive | 24 | 1,137 | 55,424 | 1 | 1 |
| $SO(8)$ negative | 24 | 1,113 | 48,965 | 0 | 0 |

For the signed comparison the orthogonal rank-four classical dimension in this sector is $2\,086\,887+6\,864=2\,093\,751$. Through 33 the comparison uses every individual species count. At 34 the separate table gives all physical positions, including zero ranks, after adding lengths at identical charges. The primitive negative component $(3,3)$ in eight colours has 92 first-jet entries including 10 scalar components. Every one of its native multiplicities modulo products agrees with the two-row character $S^3V\otimes S^3V-S^4V\otimes S^2V$. The verification uses the saved cochain tables as inputs. It does not recompute their full differentials.

For the independent construction, list all one-plane monomials of the allowed lengths. At most one copy of any odd monomial can occur in a multiset of plane labels. In the negative sector every plane must be occupied. In the unitary case use all monomials and divide out the five centre coordinates. As a check of this construction, [counts.py](counts.py) also averages permutation cycles on the whole tensor power. In a cycle of length $s$, a repeated odd label has sign $(-1)^{s-1}$. The two unsigned answers agree for eight choices of rank and sign through 36. At much larger charges, predictions for a **single** level from the theorem and the cycle calculation are

| Signed rank | $j=60$ | $j=90$ | $j=120$ |
|---:|---:|---:|---:|
| 3 | 8,623,314 | 342,891,847 | 2,421,355,454 |
| 4 | 167,904,678 | 13,694,493,958 | 340,803,953,916 |
| 5 | 1,124,163,583 | 240,395,723,765 | 14,384,974,654,755 |
| 8 | 9,560,047,890 | 30,741,942,415,883 | 15,715,816,237,923,847 |

## Checks on the proof

* [wick.py](wick.py) builds defining matrices for $A_3,B_3,C_3,D_4$ and contracts the pair with the trace-dual metric. It verifies the signs of the tensor and the derivative of each skew odd power from three to nine. At a regular diagonal first scalar with the other two Cartan scalars zero it expands each pairing on the scalar commutator and each derivative in the quantum equation separately. Through three contractions for the first three groups and two for the fourth there are 156 tests. In 102 of them the pair is nonzero, so flipping its sign would fail. Exactly 76 need the term where both commutator entries contract with the coefficient. For the native $SO(7)$ word $XXYXZYZ$ the split gives $-1\,326\,080$ and the pair gives $1\,326\,080$. The double contribution to the split is $284\,160$. The contractions use the full matrix product, without reducing by the three-root cancellation.
* [pencil.py](pencil.py) tests all $N=5,7,8,\ldots,81$ and the first ten forbidden plane numbers per dimension. It expands the binomial factors by direct multiplication, compares their coefficient sums, inverts 930 distinct systems over the rationals and follows 65,268 nonzero negative terms to the smaller targets. For example at $N=13,p=9,m=6$, (5) of [the residue proof](PENCIL.md#elimination) is $\hbar C_0(9,6)=-2\hbar^3(\det X)^2 C_0(8,8)$. A separate exterior calculation on three to six planes compares the plane-wise Pfaffian expansion against the power of the classical resolvent for every mixed order, keeping both dotted species and all six markers.
* [shears.py](shears.py) polarizes the replacements with independent odd parameters. It checks divergence and computes the ranks by fraction-free elimination. At degrees $4,6,8,10$ the ranks on a quadratic are $40,84,144,220$, each missing exactly one direction. In every even degree through 20 the radial column completes the span. Direct left differentiation gives the factorial in [the dual test](SHEARS.md#the-missing-direction-at-each-degree).

## Replay

From a clean archive of [6e7c62b](https://github.com/lbotao399-stack/quantum-lifts-results/tree/6e7c62b1c85f87d174fc42fff673bdd6cc3e937d/algorithms/duality_20261225/terminal) with its seven compressed table inputs, run the following in this directory with Python 3.13 and python-flint 0.9.0.

~~~sh
set -e
for file in wick.py pencil.py shears.py counts.py
do
    python3 -B "$file"
done > /tmp/terminal-replay.txt
shasum -a 256 /tmp/terminal-replay.txt
~~~

All four programs exited zero. The concatenated output has SHA-256 $\mathtt{50b88337c0f76644f00756bfaeea80be8127ede5666c100d3610ffe8802e8e4b}$. The tests check finite identities, classes and lower bounds. The arguments for arbitrary rank, length and the physical Ward assumptions are separate.
