# The split and the double contraction have the same harmonic states

[Question](../SCHUR_HODGE_TEST.md) · [Algebra](README.md) · [Four-dimensional comparison](PHYSICAL.md) · [Checks](CHECKS.md)

[Chang, Lin and Wu](https://arxiv.org/abs/2310.20086v2) ask after (3.20) whether the Schur split on words and the two-dimensional BRST residue have isomorphic cohomologies. The answer is **yes as graded vector spaces**. There is a common space of representatives in the relative complex. The two multiplications require separate treatment.

## Conventions

Use the fields, signs and divided jets of [He](https://arxiv.org/abs/2610.24594v1), (2.1)–(2.3), (2.13). Write $\kappa$ for the invariant form on the simple gauge algebra $\mathfrak g$. With the defining trace it is $\kappa(U,V)=\operatorname{Tr}(UV)$. The two even fields $X,Y$ have weight $1/2$. The odd fields $b,c$ have weights $1,0$ and ghost numbers $-1,1$. The singular parts, with the inverse form in the colour slots, are
$$
 X(z)Y(w)\big|_{\rm sing}=\frac{\kappa^{-1}}{z-w},\qquad
 Y(z)X(w)\big|_{\rm sing}=-\frac{\kappa^{-1}}{z-w},\qquad
 b(z)c(w)\big|_{\rm sing}=c(z)b(w)\big|_{\rm sing}=\frac{\kappa^{-1}}{z-w}.
$$
The bracket includes the signs of the coefficient algebra. Use simultaneous Wick ordering in the current
$$
 Q=\operatorname{Res}_{z=0}
 \left(\kappa(c,[X,Y])-\tfrac12\kappa([c,c],b)\right)(z).
$$
On relative cochains impose constant gauge invariance and omit undifferentiated $c$. Put $p=\partial c$ and use $X_m=\partial^m X/m!$ and the same convention for $Y,b,p$, $m\ge0$. Thus $p_m=(m+1)c_{m+1}$. The state space is polynomial in the even creations and exterior in the odd ones, before taking invariants.

Write $Q=q+s$ according to change in letter count $+1,-1$. The two terms are single and double contractions. Three contractions leave a pole of order at least three with no remaining moving field and hence no residue. The affine anomaly cancels. Indeed the matter double contraction of the two gauge currents gives minus the adjoint trace form, and the ghost contraction gives plus that form. The Jacobi identity cancels the remaining gauge variation. Equivalently use the relative BRST calculation of [Beem et al.](https://arxiv.org/abs/1312.5344), (3.48)–(3.59). Thus $Q^2=0$ on these cochains. All three length changes in this square vanish separately.

## Two splits

In formal Taylor series let $c$ have zero constant and let $d$ be the primitive of $b$ with zero constant. This $d$ is a series in the odd letters. Take the coefficient of the required Taylor power after applying each formula. The single contraction is the odd derivation
$$
 q X=-[c,X],\quad qY=-[c,Y],\quad
 qb=[X,Y]-[c,b],\quad qp=-[c,p].
$$
In particular $qc=-[c,c]/2$. Conjugate $q$ by $b\mapsto p,\ p\mapsto-b$ with the even fields fixed. The resulting derivation $q'$ obeys
$$
 q' X=[d,X],\quad q'Y=[d,Y],\quad
 q'b=[d,b],\quad q'p=[X,Y]+[d,p].
$$
The equation
$$
 qd-q'c=-[c,d]
$$
follows by taking the derivative and using the zero constants. It gives $\{q,q'\}=0$. For example the coefficient multiplying the gauge action on $X$ is $qd-q'c+[c,d]$. On $b$ the extra terms are $q'[X,Y]-[d,[X,Y]]=0$, and on $p$ they are $q[X,Y]+[c,[X,Y]]=0$. These calculations work with the individual Taylor letters before taking invariants. The rotations of the two fermions of determinant one act on the span of $q,q'$ as the defining doublet. For example $b\mapsto u b+v p,\ p\mapsto-v b+u p$ with real $u^2+v^2=1$ takes the ordered pair of splits to $(u q+v q',-v q+u q')$.

## Adjoint of the other split

For the positive Hermitian product use a trace-orthonormal Hermitian basis. Distinct letters and Taylor orders are orthogonal. The squared norms for $X_m,Y_m,b_m,p_m$ are $1,1,m+1,m+1$. Extend by the bosonic and exterior Fock products, including the factorials for bosonic powers. This is the oscillator product for divided jets of weights $1/2,1$. The Lie structure coefficients in this basis are imaginary. The bracket on colour inputs $U,V$ is denoted by $[U,V]$. With $U,V$ inserted by the form, the output of the two-contraction operator for the indicated ordered pair is the following letter with colour $[U,V]$. Write $k=m+n+1$.

| Pair | $s$ |
|---|---|
| $X_m,Y_n$ | $p_{k-1}/k$ |
| $b_m,X_n$ | $X_k$ |
| $b_m,Y_n$ | $Y_k$ |
| $b_m,b_n$ | $b_k$ |
| $b_m,p_n$ | $(n+1)p_k/(k+1)$ |

All other pairs follow by graded exchange or give zero. For the first row the two poles have total order $m+n+2$, leaving $c_k=p_{k-1}/k$ at Taylor power $k$. For the last row the differentiated contraction gives pole order $m+n+3$ and factor $n+1$. The two odd contractions in the fourth row cancel the $1/2$ in the current with the sign from moving through the later ghost. The two even contractions in the first row have opposite signs, and reversing the two bracket slots cancels that minus sign.

For the adjoint, the coefficient of $b_m X_n$ in $q'X_k$ has the factor $1/(m+1)$, cancelled by the norm of $b_m$. For $b_m b_n$ the factor is $1/(m+1)+1/(n+1)$, multiplied by $(m+1)(n+1)/(k+1)$. For $b_m p_n$ only the first summand occurs. For $X_m Y_n$ the output of the adjoint has the inverse squared norm $1/k$ of $p_{k-1}$. Complex conjugation reverses the structure coefficients in all rows. The pair table and the extensions by signed pair removal therefore give
$$
 \boxed{s=-(q')^\dagger .}
$$
In a compact real orthonormal basis with real structure coefficients and the corresponding invariant form the sign is plus. In either convention the following argument is identical.

## The common kernel

The length-preserving part of $Q^2=0$ gives $\{q,(q')^\dagger\}=0$ on invariants. Rotate this equation by $u=v=1/\sqrt2$. The rotation is unitary for the stated product. The original equation and its adjoint remove the cross terms, giving
$$
 \Delta=\{q,q^\dagger\}=\{q',(q')^\dagger\}.
$$
For any complex coefficient $t$ of the double contraction the two-split anticommutator gives
$$
 \boxed{\{q+t s,(q+t s)^\dagger\}=(1+|t|^2)\Delta .}
$$
At fixed Schur weight the space is finite dimensional. Each of these complexes has the same representatives $\ker\Delta$. Projection to this space is the identity on it. Indeed the inverse of $\Delta$ on its orthogonal complement, followed by $(q+t s)^\dagger/(1+|t|^2)$, contracts that complement. The identity also works formally with an independent conjugate parameter set to zero. Every split class has a representative killed separately by both contractions. There are no induced higher differentials of the double contraction.

The split Laplacian preserves letter counts and derivative grading in the combination fixed by the split, including the filtration degree with $X,Y,b,p$ assigned $1,1,2,0$. In this filtration the leading multiplication is polynomial and exterior multiplication. Projection gives the split cohomology as the **associated graded** of the residue cohomology for the induced filtration. In particular a vertex normal product can have terms of lower degree. Equality of harmonic spaces does not identify the two products term by term.

## General symplectic matter

The argument uses only a unitary symplectic gauge representation, the quadratic moment map and cancellation of the BRST anomaly. In particular it applies to four-dimensional conformal $\mathcal N=2$ Lagrangian gaugings of free hypermultiplets. For a product of simple factors use the Hermitian convention on each.

Here is the matrix verification. Choose a unitary Darboux frame of the symplectic bosons $Z$, with contraction matrix $J$ in the standard real skew form, $J^2=-1$. For each Hermitian gauge generator let $T$ be its Hermitian matter matrix. Use actual matrices in this frame, with superscript $\mathsf t$ for ordinary transpose. Then $T^{\mathsf t}J+JT=0$. The coefficient matrix $S=-JT$ of the moment map $Z^{\mathsf t} S Z/2$ is symmetric and $J^{\mathsf t}S=-T$. Replace $[X,Y]$ above by this moment map and the action on the two even letters by the action on $Z$. The two-split computation uses only equivariance. For the pair of even letters the two-contraction matrix is
$$
 J^{\mathsf t} S J=-T J=-\overline S .
$$
For the ghost with one even letter the corresponding matrix is $-T$, the negative of the Hermitian adjoint of the matter action in $q'$. The Taylor factors are unchanged. Hence the same Laplacian identity holds. Nilpotence is indispensable here. For a nonzero anomaly the step from the mixed anticommutator to equality of Laplacians would fail.

This result compares the two specified differentials. By itself it does not exclude a new physical differential acting on their common cohomology.
