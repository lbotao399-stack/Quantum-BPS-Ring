# Signed norm of the instanton functional

[Logarithm and notation](LOG.md) · [Orientation test](PARITY_TEST.md) · [Flag test](FLAG_TEST.md) · [Components](saturation/fock.py) · [Numerical checks](saturation/README.md)

Let $n=2p+2$, $1\le p\le r$. We compute the free norm in [(9)](LOG.md) including projection onto gauge singlets. The alternating tensor of $SO(6)$ changes the answer to the trace already at dimension six.

## Conjugation

In the complex scalar convention the dual of $\Phi^{12}$ uses $\Phi^{34}$. The dual of $\Phi^{13}$ uses $-\Phi^{24}$ and that of $\Phi^{14}$ uses $\Phi^{23}$. To put the two site integrals in a common order, interchange $1\leftrightarrow3,\ 2\leftrightarrow4$ on one site. The resulting flavour operation $\mathcal P$ fixes $12,34$, exchanges $13,24$ and negates $14,23$. It has determinant minus one. Reversal of the gauge traces costs the overall sign $(-1)^n=1$. Both exact and residual blocks have even size. Thus the first orientation contains $|\mathcal P F\rangle\langle F|$. The reverse orientation contains its adjoint. Their separate matrices need not be Hermitian.

Write $F_\pm=(F\pm\mathcal P F)/2$. The trace of the outer product is $\|F_+\|^2-\|F_-\|^2$. A projector commuting with the reflection gives this same difference for the projected norms. In particular the one-loop scalar Hamiltonian commutes with the reflection. No reflection invariance of the full interacting theory is needed.

## The scalar and gauge projections

Let $V=\mathbb C^{2r}$ be the colour space and $W=\mathbb C^4$ the internal space. The six scalars per generator are in
$$
 \operatorname{Sym}^2 V\otimes\wedge^2 W\ \subset\ \wedge^2(V\otimes W).
$$
The inclusion [(7)](LOG.md) is isometric with unit exterior monomials. In $\wedge^{2n}(V\otimes W)$ the ordered monomial specifying the functional is the unit highest vector of colour shape $\lambda=(4,4,2^{2p-2})$ and internal shape $\lambda^t=(2p,2p,2,2)$. Indeed moving a filled slot up repeats a filled slot. Skew Cauchy decomposition gives exactly one copy. In the two permutation representations of these shapes the simultaneous sign subspace is one-dimensional. Its unit vector has scalar reduced density by Schur's lemma, namely the identity divided by the Specht dimension
$$
 f^\lambda=\frac{(2n)!(n-1)(n-2)^2(n-3)}
                  {12(n+1)!\,n!}
$$
by the hook formula.

Demanding symmetry on each colour pair is equivalent on this vector to demanding antisymmetry on each internal pair. The latter projects to the six-dimensional vector at each slot. Its rank on the internal multiplicity space is the multiplicity of $[0,n-4,0]$ in $6^{\otimes n}$. Let $K_+,K_-$ be its two reflection multiplicities. Therefore the squared fractions of the initial norm are $K_\pm/f^\lambda$. Interchanging two whole pairs is an even permutation of the original slots, so simultaneous pair symmetry is already imposed. Normalized exterior multiplication of $n$ pairs into $2n$ slots gives squared factor $(2n)!/2^n$, obtained by expanding the normalized alternating tensor. The symmetric tensor scalar norm is multiplied by $n!$ in the Wick norm. For the **dual** vector the net factor is $(2n)!/(2^n n!)$.

The group average acts on the colour highest vector. Its squared projected norm is the integral of its diagonal matrix coefficient. In a Haar symplectic matrix let $\Delta_j$ denote the complex determinant of the leading $2j$ by $2j$ minor in quaternionic order. The coefficient is $\Delta_p^2\Delta_1^2$ by the column lengths of the colour shape. For the first unit quaternionic column let $D_j$ be the squared norm of the projection on the first $j$ quaternionic coordinates. Then $D_p$ has beta parameters $2p,2r-2p$, and the independent ratio $D_1/D_p$ has parameters $2,2p-2$. A vanishing second parameter means a variable fixed at one. These laws follow by normalizing independent real Gaussian coordinates in groups of four. Removing the first projected column in the minor gives $\Delta_p=D_p\Delta_{p-1}'$ with a conditional Haar minor in quaternionic dimension $r-1$. The target plane is the intersection of the old target with the column's orthogonal complement. Thus with $(x)_k=x(x+1)\cdots(x+k-1)$ the average is
$$
 \begin{aligned}
 \int_{USp(2r)}\Delta_p^2\Delta_1^2
 &=\frac{(2p)_4}{(2r)_4}\frac{(2)_2}{(2p)_2}
     \prod_{j=1}^{p-1}\frac{(2j)_2}{(2r-2p+2j)_2}\\
 &=\frac{(2p)_4}{(2r)_4}\frac{3}{p(2p+1)}
       \frac{(2p-1)!(2r-2p+1)!}{(2r-1)!}.
 \end{aligned}                                                       \tag{10}
$$
The measure is Haar probability. For $p=r$ this reduces to $3/(r(2r+1))$.

## Counting the reflection signs

Evaluate the symmetric traceless output using a null internal vector $u$. In the even part there must be two metric pairs among the $n$ inputs and $n-4$ contractions with $u$. These $3\binom n4$ tensors are independent. To isolate one, set the four chosen inputs equal in the desired pairs to two orthogonal transverse unit vectors, and all others to the conjugate null vector pairing to one with $u$.

In the odd part one volume tensor contains $u$ and five inputs. The other $n-5$ inputs pair with $u$. An alternating tensor with no $u$ would leave too few inputs. The identity $u^\flat\wedge\iota_u\mathrm{vol}=0$ for null $u$, with $\flat$ given by the internal metric, expresses every such tensor using a prescribed one of the five slots. Indeed applying the identity to those five plus the prescribed slot moves that slot into the volume factor. To prove independence take four transverse basis vectors in the selected four other slots and the conjugate null vector everywhere else. This isolates each coefficient. The orthogonal invariant theorem and the reduction of two volume tensors to metric contractions prove exhaustion. Thus
$$
 K_+=3\binom n4,\qquad K_-=\binom{n-1}{4},\qquad
 K_++K_-=\frac{(n-1)^2(n-2)(n-3)}6 .
$$
Together these steps give
$$
 \|F_\pm\|^2
  =\frac{(2n)!}{2^n n!}\frac{K_\pm}{f^\lambda}
      \int_{USp(2r)}\Delta_p^2\Delta_1^2 .                       \tag{11}
$$
Substitution in (9) gives [(5)](LOG.md). The even contribution is $3n/(2(n+2))$ times the signed trace, the odd contribution $-(n-4)/(2(n+2))$ times that trace.

At $r=p=2$ the two norms are $1701/32$ and $189/32$. Multiplication by $-2^8/(3!\cdot8\cdot9)$ with their relative sign gives $-63/2+7/2=-28$. Adding the two norms before applying the factor would incorrectly give $-35$.
