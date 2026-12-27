# Quantum lifts of all relations at the two-scalar edge

[Question](FIRST_JET_TEST.md) · [Pfaffian check](JET_CHECKS.md) · [Hall algebra](HALL.md) · [First derivative](FILTRATION.md)

At fixed Schur weight $h$ put
$$
 t=h-d/2,\qquad d=\#X+\#Y+2\#b .
$$
Here $X,Y,b,p=\partial c$ include all jets. Thus $t$ is the total derivative order on these four letters plus the number of $p$'s. Use the [relative conventions](HODGE.md). A normal product starts at the sum of the two $t$'s. Each Wick contraction raises it by one at fixed output weight relative to the uncontracted degree. The split $q$ preserves $t$ and the double contraction $s$ raises it by one. In particular this $t$ has nothing to do with a coupling.

Use the trace algebra without finite-size identities as in [strong generation](STRONG.md#universal-contraction-identity), specialized in its **empty** loops to the specified matrix size. In the full matrix case include the scalar traces of length one, use the ordinary oriented trace contractions and the free central fields. The same polynomial argument works, by the permutation basis on independent inputs at large matrix size. The associated graded of this universal cohomology is the free supercommutative algebra of the classical towers. Indeed every split generator lifts by current modes. At fixed weight this gives degeneration of the finite filtration, including independence since products of the leading generators are a basis.

**Claim.** For $GL_N$ and for the two signed series of rank $r$, every finite relation between these universal products at $t=0$ lifts to a relation for the quantum vertex product, with all other terms at $t\ge1$. Equivalently it is the leading class of a universal quantum class mapping to zero at finite rank. Only the leading *cohomology class* is prescribed. All the corrections are normal words in the universal short multiplets and their derivatives. For the two signed groups use the same abstract normal words with the same trace powers.

## The mixed quadratic

For the odd orthogonal case put $N=2r+1$. The powers of a single scalar pencil furnish only the rank-one quadratics of two variables. We need also the product of two **independent** linear forms. For skew matrices define
$$
 F_k(U,V)=
 \sum_{\substack{I\subset\{1,\ldots,N\},\ |I|=2k\\
                  \text{principal minors}}}
       \operatorname{Pf}(U_I)\operatorname{Pf}(V_I),\qquad F_0=1 .
$$
Its universal expression is
$$
 \sum_{\substack{k\ge0\\\text{minor sizes}}} a^k F_k(U,V)
 =\exp\!\left(\tfrac12\operatorname{Tr}\log(1-aUV)\right).
$$
In fact replace $z$ in the block Pfaffian of [the two skew factors](HALL.md#two-skew-factors) by $-a$. Selecting the internal pairs in the two diagonal blocks gives precisely the displayed sum. Equivalently at $k=1$ this is $-\operatorname{Tr}(UV)/2$, and distinct two-slot blocks give the same sign per pair. No commutativity of $U,V$ is required.

Take simultaneous Wick ordering, with the formal separation
$$
 F_k(z)=F_k(X(z),Y(0)).
$$
Only the Taylor series in creation letters is used. In particular there is no cross-contraction implicit in this notation. We obtain the universal identity
$$
 \boxed{\displaystyle s F_k(z)=\frac{N-2k+1}{2z}\,q F_{k-1}(z).}       \tag{1}
$$

To verify it write $e_{ij}$ for the elementary skew matrix with entry $+1$ at $(i,j)$. Use oriented entry derivatives $\partial_{U_{ji}}=-\partial_{U_{ij}}$. The trace dual of $e_{ij}$ for $i<j$ is $-e_{ij}/2$. Since $[e_{ij},e_{il}]=-e_{jl}$ for distinct entries, the pair-removal table gives
$$
 s F_k(z)=
 \frac1{2z}\sum_{\substack{i,j,l\ \mathrm{distinct}\\\text{ordered colour slots}}}
  c_{jl}(z)\,\partial_{U_{ij}}\partial_{V_{il}} F_k(U,V)
  \Big|_{U=X(z),\,V=Y(0)} .
$$
The factor $c(z)/z$ follows from $X_m,Y_0\mapsto c_{m+1}$, with zero constant ghost. For fixed $j,l$ in a contributing minor, move the first three entries of its ordered list to $i,j,l$ in that order. This does not change the product of the two Pfaffians. Denote the remaining ordered set of $2k-3$ entries by $L$. The two derivatives leave
$$
 -\operatorname{Pf}(U_{lL})\operatorname{Pf}(V_{jL}) .
$$
There are $N-2k+1$ choices of $i$ outside $j,l,L$. The expression with its minus sign is exactly the coefficient from rotating the $j$ slot to $l$ by $qU=-[c(z),U]$ in the minor $jL$ of $F_{k-1}$. Terms rotating to a repeated slot vanish, and $qV=0$. At $k=1$ both sides vanish. The computation for arbitrarily large $N$ proves the identity of free traces by polynomial continuation in the empty loops, at each Taylor coefficient. This last step matters when the leading minor is already zero in the actual matrices.

For integer $k>r$ put
$$
 \widehat F_k=[z^0]\!
 \sum_{\substack{0\le j\le k\\\text{successive pair removals}}}
 \frac{(-1)^j}{z^j}
 \left(\prod_{a=0}^{j-1}\frac{N-2k+1+2a}{2}\right) F_{k-j}(z).
                                                               \tag{2}
$$
The coefficient at step $j$ has weight $k$ and $t=j$. Adjacent terms cancel in $(q+s)\widehat F_k$ by (1). At the actual size, the terms with $k-j>r$ are zero minors and **the first coefficient reaching size $r$ is zero**, as are all later coefficients. Thus (2) vanishes on finite chains while being closed in the universal complex. Up to $(-1)^k$ its leading class is the elementary function $E_k(xy)$ of the plane values of $xy$. One can also verify the leading class by restricting the stable closed traces at arbitrarily large rank, which separates them.

By a flavour transformation and homogeneity this works for $E_k(u v)$ for any two independent linear forms in $x,y$. Indeed determinant-one changes act on the full complex. A scalar factor on the quadratic is restored by raising it to the $k$th power. This gives every nonsingular binary quadratic. The case of one ordinary eigenline per label starts instead with $E_k(x)$ for $k>N$. The ordinary determinant already gives an exact relation, since $X$ has no self-contractions.

## Changing the function on one plane

Use the free graded algebra at $t=0$. Denote the elementary expressions of [the plane assignment argument](HALL.md#from-the-degree-bound-to-restriction) by $E_k(f)$. The alphabet on one signed plane is $x,y,b$ of even **total word length**, with one exterior letter $b$. For ordinary eigenlines allow either word parity. Give coefficients of terms with $b$ independent odd markers so that $f$ has even statistics. Take no constant term.

Leading relations admitting a lift form an ideal under multiplication by leading normal products. They are also stable under the following Hamiltonian derivations. For a polynomial $H(x,y,b)$ in the allowed alphabet take the trace field of $H$, using symmetric scalar powers with a possible single $b$. Its zero mode on the leading letters is the sum on all planes of
$$
 \{H,\cdot\}=(\partial_x H)\partial_y-(\partial_y H)\partial_x,
 \qquad \{H,b\}=0 .                                                \tag{3}
$$
Indeed on two simultaneous Wick words a simple pole with one contraction gives precisely this derivative, since $b$ has no partner here. Higher contractions give strictly larger $t$. With the full defining trace the two eigenlines on a signed plane cancel the factor two in the Cartan form. The derivative of a symmetrized word in an allowed parity has the required skew projection upon restriction. The formula on the free cohomology follows by evaluation at arbitrarily many planes. The mode preserves the kernel of specialization. Its leading action is a derivation, also directly by the zero-mode identity.

For ordinary eigenlines take a generic nonzero linear part and call it $x$ in a linear symplectic frame. At every higher scalar degree, integrating a polynomial in $y$ supplies the Hamiltonian changing $x$ by that polynomial. Exponentiate these operations successively by increasing degree. Only a finite truncation at each weight is meant. This produces every ordinary polynomial with the prescribed linear part. The Hamiltonians $bG$ then produce arbitrary terms $b f_1(x,y)$. One can first change $x$ by such a term and carry it through the earlier invertible scalar transformations, or use the transformed coordinates. This includes $b$ times a constant.

For the two signed series fix the nonsingular quadratic $u v$. First note that the relations hold also for $E_k(\phi(uv))$, where $\phi(w)=w+\sum_{j\ge2} a_j w^j$. In each homogeneous degree this is a symmetric function of one scalar alphabet which vanishes on $r$ values. Hence it belongs to the ideal generated by the $E_l(uv)$ with $l>r$, by the ordinary polynomial presentation in elementary functions. All those generators have just been lifted. Now the bracket with $uv$ on $u^i v^j$ has eigenvalue $(j-i)\{u,v\}$. At each even degree above two, (3) therefore supplies every correction except the balanced monomial. The corresponding coefficient of $\phi$ supplies exactly that monomial. Making this choice before the lower-degree transformations changes the requested degree by the same monomial and affects no earlier degree. The transformations increase word length above the identity. For the part containing $b$ the scalar degree is odd, so there is **no balanced monomial**. A single Hamiltonian with a factor $b$ suffices in transformed coordinates, as $b^2=0$. This includes linear scalar factors of $b$.

All steps can be taken at a finite word cutoff. The body condition on the initial quadratic or linear term is removed by polynomiality in the independent scalar coefficients. Taking ordered exterior coefficients gives every polarization. Thus for every number of occupied planes exceeding the finite bound **all** distinct assignments lift. They span all the leading relations by [derived restriction](HALL.md). The [all-mode identification](GLOBAL.md#consequence-for-the-dual-pair) carries the resulting normal-word identity from odd orthogonal to symplectic colour and preserves the common tower labels. This proves the claim.

## Generation at the first derivative

Take a finite split class at $t=1$. Lift to a quantum class of filtration $t\ge1$ by [the harmonic theorem](HODGE.md). Express it in normal words by [strong generation](STRONG.md), or by the unitary theorem with its free centre. Use the universal presentation before evaluating the words. Their $t=0$ sum maps to zero as a finite leading class. Subtract its lift just constructed, without changing the finite quantum class. What remains has $t\ge1$ already in universal cohomology. Its $t=1$ class is an ordinary supercommutative product combination of the single traces. This proves **classical** generation in that layer. The argument does not assume that normal generation is automatically strict, or that simultaneous Wick ordering equals iterated normal ordering.
