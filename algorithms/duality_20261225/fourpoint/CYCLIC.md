# The one-loop orbit in the dimension-four singlet

[Dimension shifts and definitions](SINGLET.md) · [Independent character check](saturation/singlet.py) · [Polynomial calculation](saturation/classical.py)

Let $t=h^\vee$ be the dual Coxeter number, $C=2t$ and $D=\dim\mathfrak g$. In addition to the singlet $-C$ and the highest-root square $2$, the other eigenvalues of the colour operator $L$ are as follows. Repetitions in type $D_4$ are kept separate.

| Algebra | $t$ | Other eigenvalues |
|---|---:|---|
| $\mathfrak{su}(N),\ N\ge4$ | $N$ | $-2,-t$ |
| $\mathfrak{so}(M),\ M\ge7,\ M\ne8$ | $M-2$ | $-4,2-t$ |
| $\mathfrak{usp}(2r),\ r\ge2$ | $r+1$ | $-1,-t-1$ |
| $\mathfrak{so}(8)$ | 6 | $-4,-4,-4$ |
| $\mathfrak{su}(3),\mathfrak g_2,\mathfrak f_4,\mathfrak e_6,\mathfrak e_7,\mathfrak e_8$ | $3,4,9,12,18,30$ | $-2-t/3$ |

Here is one derivation. For the unitary series take the symmetric square of the defining representation times its dual, separating symmetric and alternating pairs on the defining slots. Remove the extra adjoint and singlet from squaring $1+\mathrm{ad}$. One gets a singlet, the adjoint, the Cartan square and the traceless endomorphism tensor on exterior pairs with all one-slot traces removed. The last representation vanishes for three colours. In the orthogonal series the symmetric square of exterior pairs gives the algebraic curvature tensors and the four-forms. Removing traces of the former gives the Weyl tensor, the traceless symmetric two-tensor and a scalar. At eight the four-form splits into two. In the symplectic series the symmetric square of symmetric pairs gives the fourth symmetric power and the two-row square $(2,2)$. Contracting symplectic traces of the latter gives one primitive exterior pair and a scalar besides its traceless part. These decompositions have multiplicity one. The eigenvalues follow by applying $(\lambda,\lambda+2\rho)/2-C$ to each highest weight $\lambda$, with $\rho$ half the sum of positive roots.

For exceptional types the [finite character calculation](saturation/singlet.py) starts with all unordered pairs of adjoint weights including repeated zeroes. Multiply by the alternating Weyl numerator of the trivial representation. Equivalently add $\rho$, reflect into the positive chamber with sign, discard wall terms and subtract $\rho$. The resulting shapes have multiplicity one and dimensions

| Type | Highest-root square | Other nonsinglet |
|---|---:|---:|
| $G_2$ | 77 | 27 |
| $F_4$ | 1,053 | 324 |
| $E_6$ | 2,430 | 650 |
| $E_7$ | 7,371 | 1,539 |
| $E_8$ | 27,000 | 3,875 |

The same computation independently checks all the classical rows in [the receipt](saturation/singlet.txt). Dimensions for distinct eigenvalues can also be recovered from
$$
 \sum_{i\ {\rm sectors}}d_i=\frac{D(D+1)}2,\quad
 \sum_{i\ {\rm sectors}}\ell_i d_i=\frac{CD}2,\quad
 \sum_{i\ {\rm sectors}}\ell_i^2 d_i=\frac{3C^2D}4,
$$
and the known singlet dimension. These follow from the symmetric projector on two slots and $\sum_{j\ {\rm orthonormal\ generators}}T_j T_k T_j=C T_k/2$ in the adjoint. At eight the three equal sectors have dimension 35 each.

## Four distinct eigenvalues

Use the metric product $D_0^{\rm col}$ of [the singlet calculation](SINGLET.md) in the basis
$$
 (I,\ D_0^{\rm col},\ L,\ L^2).
$$
It is a basis by the three distinct nonsinglet eigenvalues. Crossing gives $K L^2=L^2+C L/4$ by applying the identity for $K L K$ to the vector $L$. Self-adjointness and $K L=-L/2$ then give $\operatorname{Tr}L^3=-C^3 D/8$. The four columns of $D_2$ in (13) are
$$
 2C D_0^{\rm col}-10L,\quad 12C D_0^{\rm col}-12L,\quad
 6CL-10L^2,\quad -16L^3-C L^2-C^2L .
$$
For the two remaining eigenvalues $v,w$ use
$$
 (L-2I)(L-vI)(L-wI)=\frac{(-C-2)(-C-v)(-C-w)}D D_0^{\rm col}.
$$
The instanton row $u$ is $(1,0,2,4)$. The determinant of the four rows $u D_2^j$, $0\le j\le3$, is

| Series | Row determinant | $\det D_2$ |
|---|---|---|
| Unitary | $983040t(t-3)(t-2)^2(12t^2+43t+15)$ | $-122880t^2$ |
| Orthogonal | $983040(t-6)^2(t-2)^2(12t^2+59t-49)$ | $-245760t(t-2)$ |
| Symplectic | $491520(t-2)^2(t+1)(t+3)(2t-3)(12t+23)$ | $-61440t(t+1)$ |

The [polynomial identity check](saturation/classical.txt) operates over $\mathbb Q[t]$. Both determinants are nonzero throughout the stated four-sector domains. Since $D_2$ is self-adjoint in the free metric, cyclicity proves a simple scalar spectrum with a nonzero weight on **each** of its four eigenvalues.

## Three distinct eigenvalues and triality

For $SU(3)$, the five exceptional algebras and the triality-invariant part of $SO(8)$ put $v=-2-t/3$. Use the first three columns above and
$$
 L^2=(2+v)L-2vI+\frac{(C+2)(C+v)}D D_0^{\rm col}.
$$
The two determinants of the three-dimensional calculation are

| Type | Row determinant | Operator determinant |
|---|---:|---:|
| $A_2$ | 41,472 | $-34,560$ |
| $D_4$ | 308,736 | $-92,160$ |
| $G_2$ | 106,752 | $-51,200$ |
| $F_4$ | 790,272 | $-172,800$ |
| $E_6$ | 1,486,080 | $-276,480$ |
| $E_7$ | 3,520,512 | $-552,960$ |
| $E_8$ | 10,160,640 | $-1,382,400$ |

At $D_4$ the differences of the three projectors of dimension 35 give the remaining two directions. Formula (14) gives $K=1$ there. They have $L=-4$ and are orthogonal to the vector $L$. Thus $D_2=64$ on this doublet and $u=0$ there. It contains the polarized Pfaffian direction. This is the complete lost subspace, as also seen by cancellation of $(x-64)^2$ in the [resolvent](saturation/singlet.txt).
