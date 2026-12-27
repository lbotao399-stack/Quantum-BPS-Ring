# No mixed primary vanishes

[Construction](TOWER.md) · [Upper multiplicity](BOUNDS.md) · [Checks](CHECKS.md)

Consider the [highest determinants](TOWER.md#the-divided-product) in the relative cohomology of $SU(N)$ with $2N$ flavours. They are relative cycles before taking cohomology, and all their mutual products have regular Wick expansions. On the opposite side use the dual determinants on the matching opposite matter letters. Place each bra insertion at inverse coordinate $1/w$ with the primary factor $w^{-N}$. Use the overall sign of each dual species making its elementary determinant pairing at the origin $N!$. Equivalently retain the original signs and take the magnitude of the final coefficient, since the number of each species is fixed.

## Projection of the trace oscillator

First omit the trace-current projection $\Pi$. Let $K_{S,T}(z,w)$ be the resulting kernel between the two families of products before the divided sums, with assignments $S,T$. It is positive semidefinite as a coefficient matrix of power series in independent formal variables. Indeed on the two disjoint species the elementary propagator with its paired inverse insertion, after removal of its fixed sign, is
$$
 (1-z_i w_j)^{-1}=\sum_{\substack{k\ge0\\\text{Taylor orders}}}z_i^k w_j^k .
$$
The matrix-entry labels are paired by the ordinary identity. There are no same-side contractions. Thus $K$ is the Gram series of the two determinant products in a polynomial oscillator space with orthonormal one-particle jet coordinates. This positivity concerns a specific free kernel, without imposing a positive metric on the current algebra. In particular its constant term is independent of the assignments and equals
$$
 C_{a,b}=
 \prod_{j=0}^{N-1}\frac{(a+j)!(b+j)!}{(j!)^2}.
$$
For one matrix this is the Gaussian squared norm of the determinant power. To verify it, orthogonalize successive independent complex Gaussian columns of unit covariance. The squared lengths after projection have gamma moments $(a+j)!/j!$ for the remaining complex dimensions $j+1=N,\ldots,1$. Conditional moments are independent of all previously chosen columns.

On the ket the positive current mode $J_m$ has eigenvalue $N p_m^\sigma(z)$ on the generator product, where $p_m^\sigma$ is the signed sum of powers in [the stress-tensor calculation](TOWER.md#the-stress-tensor-cancellation). On the bra moving $J_{-m}$ to the left gives $N p_m^{\sigma'}(w)$. The minus sign of the commutator cancels the opposite charge. Substituting into the projector at level $-2N^2$ gives the exact projected kernel
$$
 \boxed{
 K_{S,T}(z,w)
 \exp\!\left(
 \frac12\sum_{\substack{m\ge1\\\text{trace oscillators}}}
      \frac{p_m^\sigma(z)p_m^{\sigma'}(w)}m
 \right).}
 \tag{1}
$$
The projector is idempotent and self-transpose for the conformal pairing because the transposed current modes are $-J_{-m}$. Only one copy of the projector is required. The functional $\mathcal L_{a,b}$ on the bra is the transpose construction on the lowest dual determinants. Indeed inversion of each primary of weight $N/2$ gives the stated coordinate factor up to a fixed phase, and the bra reverses a product of mutually regular even fields. The projector and all operations use actual cycles, so the unprojected free contractions compute the cohomology pairing with the inserted current modes.

Each term in the oscillator expansion of (1) multiplies the free kernel by equal real polynomials on the two sides with a positive coefficient. Applying the same real divided functional in both sets of variables gives a sum of nonnegative terms. More concretely one may put $z_i=t u_i$ with fixed distinct real $u_i$ and extract $t^{ab}$ before summing with weights $1/D_S(u)$, and use the same directions on the other side. This uses an ordinary finite matrix in each bidegree.

## A strictly positive term

Take the constant term of $K$ and occupation $ab$ of just oscillator one. Writing $f^{(b^a)}$ for the number of standard tableaux of the $a$ by $b$ rectangle, one has
$$
 \mathcal L_{a,b}(p_1^\sigma)^{ab}=2^{ab} f^{(b^a)},\qquad
 f^{(b^a)}=(ab)!\prod_{j=0}^{a-1}\frac{j!}{(b+j)!}.
$$
Indeed $p_1^\sigma$ is twice the sum of the variables on $S$ minus the total first power. Every term with a positive power of the common total vanishes at zero after the regular sum. Expand the power on $S$ into Schur polynomials by repeated one-box multiplication. On multiplying by the full Vandermonde the divided sum for a partition $\lambda$ is the alternant with exponents $\lambda_i+a-i$ for $1\le i\le a$, followed by $b-1,\ldots,0$. At degree $ab$ the only nonrepeated sequence is the rectangular one and its quotient is one. The factorial formula is the hook-length formula. This also covers a zero side by the empty-tableau convention.

Consequently, with $K_{a,b}$ the magnitude of the two-point coefficient of the constructed primary against its opposite,
$$
 \boxed{ K_{a,b}\ \ge\
 C_{a,b}\frac{2^{ab}}{(ab)!}\left(f^{(b^a)}\right)^2>0 . }
$$
In particular no boundary or zero-norm affine relation removes the primary.

At $a=b=1$ the divided sum before projection is $(\partial B_+)B_- - B_+\partial B_-$ in simultaneous ordering. Let $L=B_+ B_-=\det F$. The projected state is
$$
 v_{1,1}=(\partial B_+)B_- - B_+\partial B_-+\frac1N J_{-1}L .
$$
In the last term the current mode denotes the vertex product, including its single-contraction Taylor terms. Before projection the two differentiated terms contribute $2N(N!)^2$. The occupation-one term in (1) contributes $2(N!)^2$. Thus
$$
 K_{1,1}=2(N+1)(N!)^2 .
$$

## Direct sum

For all $a,b$ the [upper bound](BOUNDS.md#two-successive-lowerings) and the nonzero pairing give exactly one copy, dual to the corresponding copy with $a,b$ exchanged. At each weight the primary subspace is the orthogonal complement of negative current descendants of lower weights for the conformal two-point form, by transposition of the modes. This form is perfect. One can use the usual free contragredient pairing, which pairs equally differentiated oscillators of opposite species, then pass to invariants and cohomology. The current defining the BRST residue has weight one and is primary by absence of a gauge trace. Its zero mode is skew for the conformal pairing on relative cochains, equivalently by moving the residue through the two insertions. One can also pass from [the vacuum pairing](../voa/GLOBAL.md#the-vacuum-pairing) by conformal inversion, using the quasiprimary decomposition there. The primary pairs just computed are nondegenerate, and opposite finite weights or charges pair only in dual representations.

It follows inductively that the current modules of these primaries span. A proper nonzero graded submodule generated above an irreducible finite top would have a first affine primary that is also a negative-mode descendant. This contradicts nondegeneracy on the primary subspace. The same argument excludes any first dependence between the generated simple modules. The resulting [decomposition](README.md#the-unitary-decomposition) is of actual modules, including the trace oscillators. The first mixed neutral copy is new as an affine primary, while already generated as a normal differential expression in the baryons and currents.
