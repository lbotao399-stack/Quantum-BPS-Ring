# The first lifts at two different weak cusps

[Forecast](WEIGHT_TWO_TEST.md) · [All weights](MAGNETIC.md) · [Reproduction](CHECKS.md) · [Counts](gauging.txt) · [Ranks](lifts.txt)

Compare the relative Schur complexes of $SU(3)$ with six massless full flavours and of the simple affine $E_6$ matter algebra at level $-3$ gauged on its $\mathfrak{sl}_2$ factor with one extra full doublet. Use the baryon-number current in [the unitary calculation](BOUNDS.md). The electric quark has charge one and the magnetic quark has charge three. The ghost numbers in the three cochain columns are $-1,0,1$. All entries are dimensions over characteristic zero.

| Frame and charge at weight two | Matter singlets | Incoming | Middle | Outgoing | Left rank | Right rank | Cohomology |
|---|---:|---:|---:|---:|---:|---:|---:|
| Electric, 0 | 738 | 36 | 739 | 36 | 36 | 36 | 667 |
| Magnetic, 0 | 670 | 2 | 671 | 2 | 2 | 2 | 667 |
| Magnetic, $+6$ | 2 | 1 | 2 | 1 | 1 | 1 | 0 |
| Magnetic, $-6$ | 2 | 1 | 2 | 1 | 1 | 1 | 0 |
| Magnetic, all | 674 | 4 | 675 | 4 | 4 | 4 | 667 |

In particular the two extra charged complexes are acyclic. Dropping charged cochains in the magnetic count would preserve the final dimension while losing half the incoming states. The raw middle counts differ by 64. The respective rank subtractions are $72$ and $8$. In both cases the extra neutral middle line is the contraction of the antighost $b$ with $p=\partial c$. At lower positive weights both sides have 36 neutral currents at weight one and two groups of 20 baryons at weight $3/2$. There is no other relative cochain there.

## Counting before the differential

On the electric side the 36 mesons have $36\cdot37/2=666$ independent symmetric products before the differential. The first rank minor requires four mesons. Differentiating either of the two letters gives another $2\cdot36$ matter singlets. Each of the 36 flavour pairs also has one colour-adjoint component. It can pair with either odd letter. The antisymmetric square of the adjoint has no singlet.

On the magnetic side the affine vacuum at grade two before the simple quotient has
$$
 78+78\cdot79/2=3159
$$
states. To compute its radical take a root basis, Cartan included, with basic form $(\ ,\ )$ and use the currents $J^U$ of level $k$. On the ordered pair of grade-one currents with inputs $U,V$, the positive modes of $J^Z$ of numbers one and two give respectively
$$
 [[Z,U],V]+k(Z,U)V+k(Z,V)U,\qquad k([Z,U],V).
$$
On a single mode of number $-2$ they give $[Z,U]$ and $2k(Z,U)$. These are simultaneous tests against the full lower space, which has nondegenerate form. Their common kernel is exactly the grade-two radical. [Direct elimination](exceptional.py) in 1135 root-weight blocks gives 650 null vectors at $k=-3$ and none at $k=-2$. Under the gauge Cartan the quotient has weight-zero and weight-two dimensions $843,212$. The number of singlets is therefore $843-212=631$. The discarded singlets number 225.

The exceptional currents give one gauge triplet, 35 singlets and 20 doublets. The free hyper gives three triplets at weight one, of charges $0,6,-6$, and one singlet. At weight two the free hyper alone gives the square of its singlet and four pairings of a derivative with an undifferentiated letter. Two are charged. The cross terms therefore give $35+3$ singlets. Thus the matter count is $631+5+38=674$. The independent [gauge character integral](gauging.py) includes both odd statistics, all derivative positions and all charges.

## Ranks without assuming duality

For the electric incoming map contract $b$ with the traceless colour part of a flavour pair. The four-letter projection of its image replaces $b$ by the traceless gauge moment map. With $M$ the matrix of the 36 mesons these 36 expressions are, up to an overall sign,
$$
 (M^2)^i{}_j-\tfrac13\operatorname{Tr}(M) M^i{}_j .
$$
They are independent. The map from flavour matrices to these polynomials is equivariant and nonzero on both the singlet and the irreducible adjoint, as one sees by setting just one diagonal entry of $M$ equal to one and the others to zero. The direct colour expansion, multiplied by three, has row rank 36 in 2601 monomials.

On the magnetic side let $J^E,J^H$ be the two gauge currents, of levels $-3,-1$. Let $A_+,A_-$ be the charge $+6,-6$ triplets in the hyper. Use the basic-form contractions of $J^E$ with $J^E,J^H,A_+,A_-$ as four inputs in the middle. Take their images on the contractions of $p$ with the same four triplets. Only the positive gauge mode of number one contributes. Its action on the quadratic Casimir from the first factor gives $2(-3+2)=-2$ by the current commutator. On the cross terms it acts on either tensor factor. The hyper current has zero double pole with the charged triplets by charge. In this order the minor is
$$
 \begin{pmatrix}
 -2&-1&0&0\\
 0&-3&0&0\\
 0&0&-3&0\\
 0&0&0&-3
 \end{pmatrix},\qquad \det=54 .
$$
For either complex the two maps are transposes up to sign and charge reversal for the perfect relative pairing. Thus the opposite ranks are fixed too. Both outer groups vanish and the middle dimension is the alternating sum. As a further check the common current space at this weight has $36+666-35=667$ components after the traceless quadratic relation.

The rank comparison uses the first gauging residue on each side. It does not require a second induced state differential or a conjectural instanton cancellation. In particular one cannot compare the middle spaces by treating the two frames as successive pages of one spectral sequence.
