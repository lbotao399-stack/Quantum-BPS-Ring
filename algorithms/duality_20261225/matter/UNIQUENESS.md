# Which operator data force the unitary algebra?

[Electric calculation](OPEN.md) · [Current modules](BOUNDS.md) · [Argyres–Seiberg test](MAGNETIC.md)

Let $N\ge3$. Use a conformal vertex superalgebra with half-integral nonnegative weights, finite-dimensional weight spaces, vacuum line at weight zero and nondegenerate conformal pairing. Assume the current and operator data below.

1. There are commuting $\mathfrak{sl}_{2N}$ and trace currents at levels $-N,-2N^2$. The trace charge is in $N\mathbb Z$. The conformal vector is their total Sugawara vector and the traceless symmetric current-square field in [the electric calculation](BOUNDS.md#the-allowed-rectangles) is zero.
2. There are even flavour multiplets of charges $+N,-N$ in the middle exterior power, of weight $N/2$, with nonzero mutual vacuum coefficient.

Then the entire algebra is isomorphic to the electric relative algebra, preserving the currents. One normalization of the opposite pair fixes the comparison up to reciprocal rescaling. There is no hypothesis on generation, character, simplicity of the current subalgebra or an ambient free-field realization.

## Removing the letter bound

Every affine primary has type $m\omega_N$ by the traceless relation, and for trace charge $Nn$ its weight is
$$
 h=mN/2+(m^2-n^2)/4 .
$$
Half-integrality forces $m,n$ to have the same parity. This time initially allow either of $a=(m+n)/2,b=(m-n)/2$ to be negative. At fixed trace charge, any lowest nonzero weight has affine primaries by the positive-mode condition and horizontal reductivity.

At charge $\pm N$ the smallest possible weight is $N/2$, so the two given multiplets are affine primaries. At charge $\pm2N$ the candidate $m=0$ has negative weight and the next is $m=2$ of weight $N$. Thus like-charge baryons have no singular products. At charge zero the only possible affine primaries through weight $N$ are the vacuum. Every state of those weights and charge zero is a current descendant. Indeed the orthogonal complement to negative current descendants at positive weight consists precisely of primaries there. With no such primaries, the descendants span. This also proves **nondegeneracy of the current space** at each of these neutral weights, since the full neutral weight space pairs with itself.

## A common multiplication law

Use the vacuum coefficient to match one opposite pair of multiplets with the electric pair. The finite pairing is unique up to scale. All singular coefficients of opposite fields, and their constant terms, are fixed by the current Ward identities. To verify this pair each coefficient with arbitrary current descendants of the vacuum. Moving positive modes onto the two fields leaves only the known finite flavour action and vacuum pairing. At the weights in question the current pairing is nondegenerate. Even the relations among current words are determined by the same rule, since a relation there is exactly a vector in the radical of the current-word matrix. This argument does not extend that nondegeneracy to the full affine vacuum representation by assumption.

Consequently all sphere vacuum coefficients of words in these generators agree with the electric ones. In a fixed coordinate use the singular parts on the other insertions, with no polynomial ambiguity by decay at infinity for a positive-weight generator on the vacuum bra. A baryon-baryon pole replaces the pair by current fields. A pole involving a current reduces the number of generator insertions. Current normal products can be evaluated as successive modes by nested contours. Induct first on the number of baryons and then on the number of currents. This establishes equality of pairings of arbitrary mode words, including the projected pairings in [the determinant calculation](EXACT.md). No use has yet been made of absence of new states at higher weights.

## Excluding extra modules

Apply the two lowerings of [the multiplicity argument](BOUNDS.md#lowest-powers-and-a-common-kernel). Only the charge-zero constant and singular coefficients of the opposite baryons are needed for the order comparison. The two powers for each insertion still occur in their displayed order, since their separation is $N+a+b=N+m>0$. Even for negative $a$ or $b$ the commutator polynomial in the common-kernel argument has $N-1+m$ roots. For $m>0$ the vector is forced to vanish if both lowerings vanish. Repeated lowerings reduce $m$ by one at each step. At $m=0$ only the vacuum is possible by nonnegativity of $h$. A path with a negative initial label cannot reach the vacuum, since both steps only decrease their respective labels. This proves $a,b\ge0$ and the same multiplicity bound of one.

Finally one must ensure that the electric primary expressions actually give primary vectors in this possibly larger algebra. An equality of generator correlation functions alone would only compare the words modulo their radicals. Proceed instead by induction on weight. Below the current weight assume the generator words span and the identification there is an isometry. Every positive current mode on the proposed primary lands at a smaller weight and pairs to zero with all generator words there by the electric identities. It therefore vanishes. The finite highest-weight and charge conditions already hold by the zero modes acting on the formula. The nonzero opposite pairing now supplies every possible primary at that weight by the multiplicity bound. These primary spaces are nondegenerate and the remaining current descendants come from lower weights. This proves spanning at the next weight, starting at the unit. The equal word matrices and nondegenerate pairings then identify all relations there. Induction gives the claimed isomorphism, including all parities and products. If a further grading vanishes on the indicated generators and is preserved by their modes, it vanishes on the whole space.
