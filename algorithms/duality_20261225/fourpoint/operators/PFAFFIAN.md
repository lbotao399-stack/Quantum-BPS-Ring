# A Pfaffian insertion and a scalar contact term at every charge

[Prospective test](PFAFFIAN_TEST.md) · [Geometric normalization](NASH.md) · [Triality](CONTACT.md) · [Contour calculation](pfaffian.py) · [Results](pfaffian.txt)

In $\mathfrak{so}(2r)$, $r\ge3$, take a single Pfaffian times any fixed polynomial in even defining traces. Use the oriented Cartan coordinate $\operatorname{Pf}(u)=\prod_{j=1}^r u_j$. The following result distinguishes two prescriptions for the integrated response.

* The [geometric prescription](NASH.md) gives the operator in [the lattice calculation](README.md), now including the odd part under reversal of the colour orientation.
* A direct extension of the Euler ratio in the auxiliary contour, defined below, gives that same operator **plus** a scalar on the odd part. For each positive charge $k$ it adds
  $$
       \sigma_{-1}(k)=\sum_{\substack{j\mid k\\\text{positive divisors}}}\frac1j
                                                               \tag{21}
  $$
  times the free pairing. The conjugate orientation gives its conjugate. The statement refers to the connected second mass derivative, with the conventional vacuum denominator. It is before the coupling Laplacian.

The distinction is visible already at charge one.

| Algebra and generator | First weak coefficient of the raw response | Geometric coefficient | Independent symmetry test |
|---|---:|---:|---|
| $D_3$ Pfaffian | $-3/16$ | $-19/16$ | defining cubic of $A_3$ |
| $D_4$ Pfaffian | $-25/128$ | $-153/128$ | even trace in the triality doublet |

The geometric answers in both checks are fixed by the [ordinary defining trace calculation](POLES.md) on the indicated partner. The raw insertion would distinguish these representatives even though their separated correlators agree by a gauge-algebra automorphism or isomorphism. Removing (21) yields agreement with the geometric calculation at **every** rank and charge. This fixes a normalization relative to those tests. We do not assume that an arbitrary physical regulator implements that normalization automatically.

## The insertion and its continuation

Write $E=1+e,F=1-e$ and $\mu=i m$ for the continued mass. For the $k$ independent centred auxiliary eigenvalues $x_i$ in the even orthogonal contour insert
$$
        \operatorname{Pf}(u)\prod_{i=1}^{k}
                 \frac{x_i^2-e^2}{x_i^2-1}.                     \tag{22}
$$
This is the Euler ratio of the virtual weights at zero. Each signed pair removes $\pm(x_i+1),\pm(x_i-1)$ and adds $\pm(x_i+e),\pm(x_i-e)$. Evaluate extra defining traces after their polynomial weight substitution as in [(1)](POLES.md). Use just one Pfaffian in this rule. Reduce even powers to traces first. The factor in the denominator cancels a single zero of the contour. Because this takes place on a singular limit, we specify the independent-label prescription as well.

Keep $E,F,\epsilon_3,\epsilon_4$ independent until after the chamber integral. Set $\rho=E+F+\epsilon_3+\epsilon_4$. Retain the variables of [the invariant-character calculation](../REGULAR.md), with symplectic auxiliary space $V$ of dimension $2k$, orthogonal framing $W$ of dimension $2r$, self-adjoint $X_1,X_2$, skew-adjoint $X_3,X_4$ and framing map $I:W\to V$. Introduce one column $p$ of weight $(\epsilon_3+\epsilon_4)/2$. In this paragraph $p$ denotes the column, independent of the later integer side length. Use the following numerator factors, one exterior character for each row.

| Space | Label before restriction |
|---|---|
| skew-adjoint on $V$ | $\epsilon_3+\epsilon_4$ |
| self-adjoint on $V$, twice | $E+\epsilon_4,F+\epsilon_4$ |
| framing map | $\epsilon_4+(E+F)/2$ |
| $V$ | $(E-F)/2$ |
| one choice of a half of the paired framing weights | $\rho/2+u_j$ |

The last row is independent of the integration variables. After $\rho=0$ the first two changes relative to $D$ each contribute $(-1)^k$ from their zero weights, so the signs cancel. Pair weights square away all other sign changes. The last two rows and the denominator of the new column give exactly (22). Already before restriction the double weights of the first row cancel that new column denominator in the rational integral up to a numerical factor. Use the usual overall signed normalization. This specifies which contour is being tested.

## Regularity

Write $*$ for the adjoint with respect to the two bilinear forms and take the column domain to have its ordinary symmetric form. In the [two-list construction](../REGULAR.md#the-matrices-and-the-two-lists-of-equations) choose the first list
$$
 [X_3,X_4]+pp^*,\quad [X_1,X_4],\quad[X_2,X_4],\quad
 X_4 I,\quad X_1p,\quad(I^*p)_+ .
$$
In the last entry choose the isotropic half giving the indicated framing weights. Use the six complementary entries
$$
 [X_1,X_2]+II^*,\quad[X_2,X_3],\quad-[X_1,X_3],\quad
 -2X_3I,\quad-2 X_2p,\quad2(I^*p)_- .
$$
The first three pairings are traces, the next two use the adjoint on the first entry, and the last uses evaluation between isotropic halves. The total pairing vanishes. The commutators cancel by Jacobi. The terms bilinear in one framing cancel against the fourth and fifth pairings, and $\operatorname{tr}(II^*pp^*)=-(I^*p)^*(I^*p)$ cancels the last. Every paired weight adds to $\rho$.

For the first restriction use only the first **four** equations. Set to zero the positive-degree invariants of weight nonzero at generic $\rho=0$. The matrix $X_4$ is nilpotent. Its commutator with $X_3$ has rank at most one and both remaining matrices commute with $X_4$. The [rank-one lemma](../REGULAR.md#a-rank-one-matrix-fact) kills every path from the extra column to itself. A mixed path with one end on $I$ and one on $p$ has nonzero framing weight. For a remaining balanced path from $I$ to itself there must be a factor $X_4$, since the two framing ends have total rotation weight $E+F$. Commute that factor to the end. The commutator terms factor through the vanishing mixed paths and the terminal term vanishes by $X_4 I=0$. A balanced nonconstant trace must also contain $X_4$. Moving it cyclically gives zero by nilpotence on the quotient by the span of column words and on that span, since $pp^*$ maps into the span and vanishes on it. Thus the null cone criterion applies.

In particular the unused fifth exterior label may be changed from $E+(\epsilon_3+\epsilon_4)/2$ to $(E-F)/2$ for the first restriction. For the actual homogeneous list its label is $(E-F)/2+\rho/2$. Before changing the label, apply the null cone argument with an arbitrary exterior power of $V$ as a finite insertion. Each coefficient of that unused exterior polynomial is already regular, so the change before restricting has zero difference on the hyperplane. Restore the homogeneous weight for computing the double complex. This argument would not allow changing one of the first four weights. On $\rho=0$ use the full two lists. The [finite-width spectral sequence](../REGULAR.md#the-second-restriction) works on each half-integral grading coset. On its support the two pairs of matrices commute across pairs, $X_3,X_4$ kill $I$, $X_1,X_2$ kill $p$ and $I^*p=0$. Mixed paths vanish. In traces one can commute the two pairs past one another. Once the pure-pair traces vanish, the two commuting nonempty subwords are nilpotent, so their product has zero trace. Pure-pair traces and paths have strictly positive or strictly negative rotation degree at the round point, apart from the independent framing weights. Thus the characters are regular in the two small variables after the first restriction.

The [finite Fourier transfer](../CHARACTER.md) applies with the additional column and the extra numerator on $V$. They have equal dimension. Keep the half-framing factor and extract the coefficient of $\beta^r$ instead of $\beta^0$, in the notation of the character calculation. Use $2M$ larger than the new total denominator count plus $r$ in its finite Fourier insertion. Each identity vertex has exactly $r$ excess numerator factors after its basis denominators have been removed, so only its leading term enters. The additional anchor labels in the initial torus expansion are positive because $\epsilon_3,\epsilon_4$ have positive real parts there. Near the identity the rational ratio cancels the indicated double weights. This proves regularity for the prescribed contour and justifies the massless-line calculation.

## The central square

At the massless line $\mu=e$, the regular single factors equal the odd orthogonal factors $B$. The [order bound](../GRIDS.md) also agrees with $B$, so only moving and reflected rectangles contribute. But the small linear factors at a central square have to be recomputed **before** the restriction. Use the displacements $\epsilon_4=-E+a,\epsilon_3=-F+b$, $A=a/2,B=b/2$ and shifted variables of [the local integral](../STRIP.md). Here $B$ in formulas denotes the displacement.

In the two noncentral diagonal factors the offsets $0,b$ in the original unshifted coordinates become $-a-b,-a$. In the shifted coordinates both diagonal constants thus reverse sign. In the even-even central square $z_{\rm SE}+(A-B)/2$ becomes $z_{\rm SE}-(A-B)/2$. The denominator chambers stay fixed. Reverse every shifted relative variable in the symmetric chamber average. The noncentral diagonals now give their old product. The translation in a moving rectangle is integrated by its single anchor first. For reflected rectangles with one even side the central denominator changes to the negative of the symplectic one. With two even sides the central numerator becomes the **negative** of the odd orthogonal numerator. The symmetric average is invariant under this reversal by exchange of opposite Fourier chambers. The [wall estimates](../STRIP.md) depend only on linear degrees and still hold.

At $a=1,b=-1$ the mixed-parity coefficient is consequently identical to the odd orthogonal one. The even-even coefficient has the **opposite** sign. This is checked at independent displacements using [affine chamber fractions](pfaffian.py). In [the assembly of doubled areas](../ALL.md#a-residual-integral-for-every-ordered-pair) both parent residues of an even-even rectangle together equal its original odd orthogonal fixed term. They now cancel it. Mixed parities still cancel. Thus there is no axial response, including at even instanton charge. The moving integral with the negative fixed poles, $J_-$ of (21) in that assembly, remains, with parameter $\gamma=3/2$.

The pair-root polar terms are exactly those of the shifted Pfaffian. For a pair root $\alpha$ the ratio of the $B$ and $D$ discriminants at shifted and original arguments gives
$$
  W^B_\alpha(s)\operatorname{Pf}(u)
       =W^D_\alpha(s)\operatorname{Pf}(u+s\alpha^\vee).
$$
Additional defining trace factors agree on each collision by the [four-weight substitution](POLES.md#signed-rectangles). The parent and fixed contributions also have the same additional factors since they use identical four endpoints. At common framing infinity the additional changes lower degree by two. After removing lower polynomials, the only discrepancy is therefore the change $\gamma=-1/2\to3/2$ in $J_-$. Its coefficient, in the normalized mass response, is
$$
 \sum_{\substack{p,q>0,\ pq=k\\\text{ordered divisors}}}
       \frac{1/(qF)-1/(pE)}{2e}
       =\frac{\sigma_{-1}(k)}{EF}.
$$
The round limit is (21).

## Removing the term and checking the result

In the positive variable $q=e^{2\pi i\tau}$ the complete discrepancy is
$$
  \sum_{k\ge1\ {\rm charges}}\sigma_{-1}(k)q^k
          =-\log\prod_{j=1}^\infty(1-q^j).
$$
It multiplies the free pairing on the orientation-odd polynomials. Subtract this function at the active pole and its conjugate at the other. Equivalently multiply the odd pole insertion by $1+\tfrac12m^2\log\prod_{j\ge1}(1-q^j)$ through second order in mass. Since the massless nonzero sectors and first derivatives vanish, the change in the second derivative is exactly the required subtraction. This is an insertion correction. No change of the instanton action or of the local BPS supercharge is made.

The [independent checks](pfaffian.txt) include the trace identity, 129 uncombined chamber calculations and direct one-variable Pfaffian residues at two rotation choices for each of ranks three, four and five. At these ranks 3,342 products of unsimplified factors reproduce the complete polar and scalar parts through charge 18. The [charge-one coefficients](contact.txt) also follow independently by the two gauge algebra identifications in [the contact calculation](CONTACT.md#oriented-orthogonal-insertions). In that normalization the ordinary perturbative part and the full instanton series obey the same duality law.
