# Contracting the two open slots

[Pfaffian and link equation](VECTOR.md) · [All insertions](JACK.md) · [Finite tests](SIX.md)

Use (3) of the [vector calculation](VECTOR.md#two-copies-at-each-point). There are equally many plus and minus points, at positions $u_i$ with respective signs $s_i=1,-1$. Put $u_{ij}=u_i-u_j$. The pairing of $H$ with either of the endpoint tensors $P$ below satisfies
$$
 \left(\sum_{i\ \mathrm{points}}s_i\partial_{u_i}^2
 -4\sum_{\substack{i<j\\s_i=s_j}}\frac{s_i}{u_{ij}^2}\right)
 \langle P,H\rangle=0 .
 \tag{1}
$$
The first contraction covers the $\mathcal N=4$ pair and all the chains. The second covers the mixed endpoint of the odd unitary parent.

Evaluate a dual tensor on a square at each point, using a vector $a_i$ at a plus point or a covector $a_i$ at a minus point. Denote canonical pairing of opposite slots by $(ij)$. At the orthogonal endpoint use the supplied form or its inverse for equal signs as well. These quadratics specify the whole tensor by polarization. The transpose action on $P$ is still denoted $t_{ij}$. For equal signs it exchanges one slot in each of the two squares, summed over choices with factor $1/2$. For opposite signs it is $-(ij)/2$ times contraction of the two gradients. These are the matrix-unit formulas in (3). Write
$$
 D_i=\partial_{u_i}+\sum_{\substack{j\ne i\\\text{points}}}t_{ij}/u_{ij}.
$$
Then $\partial_{u_i}\langle P,H\rangle=\langle D_i P,H\rangle$. The operators commute by invariant contraction, in particular $[t_{ij},t_{ik}+t_{jk}]=0$ for distinct points. We show (1) with $D_i$ in place of $\partial_{u_i}$ acting directly on $P$.

## Orthogonal end

Here $P=\prod_i(ii)$. For equal signs the symmetric part under interchange of the two points has $t_{ij}$ eigenvalues $2,-1$. For example, symmetrizing all four slots there gives $(1+t_{ij})/3$, a projector. Thus $t_{ij}^2-t_{ij}=2$ on this part. In the expansion of the squares the double poles give precisely the required potential, since for opposite signs the two weights add to zero.

At three different points, $t_{ij}P$ replaces the two squares by $2s_i s_j(ij)^2$. A further action by $t_{ik}$ produces $4s_j s_k(ij)(ik)(jk)$ in place of the three squares. After multiplying by $s_i$ this coefficient is fully symmetric. The three denominators cancel by
$$
 \frac1{u_{ij}u_{ik}}+\frac1{u_{ji}u_{jk}}+\frac1{u_{ki}u_{kj}}=0 .
$$
This proves the orthogonal assertion.

## One symmetric tensor at each point

Pair the additional symmetric letters by Wick contraction. Up to a common scale their tensor is
$$
 P=\sum_{\pi\ \mathrm{bijections\ from\ plus\ to\ minus}}
 \prod_{i\ \mathrm{plus}}\frac{(i\,\pi(i))^2}{u_{i\,\pi(i)}} .
 \tag{2}
$$
Write $R$ for the result of applying the left side of (1) with $D_i$ to $P$. We prove that it has no poles. This matters because (2) depends on the positions and the derivative terms act on it as well.

### Two equal signs

Take two plus points $i,j$ at $z+u/2,z-u/2$ and set
$$
 t=t_{ij},\quad
 B_i=\sum_{\substack{k\ne i,j\\\text{other points}}}
 \frac{t_{ik}}{z-u_k},\qquad P=P_0+uP_1+\cdots ,
$$
and likewise for $B_j$. The double pole is zero by the symmetric projector above. The first derivative $P_1$ is antisymmetric under the two slots, so $tP_1=0$. Indeed a one-slot exchange averaged over choices is unchanged by following it by the whole-pair exchange. The simple coefficient in $R$ is
$$
 -4P_1+(B_i-B_j)t P_0 .
 \tag{3}
$$
To evaluate it, take the two assignments to minus points $l,h$ together. Set $c_k=(z-u_k)^{-1}$ and
$$
 U=(il),\quad V=(jh),\quad X=(ih),\quad Y=(jl).
$$
Omitting the untouched factors, the three relevant coefficients are
$$
 P_0=c_l c_h(U^2V^2+X^2Y^2),\qquad
 P_1=\tfrac12 c_l c_h(c_h-c_l)(U^2V^2-X^2Y^2),
 \qquad t P_0=4c_l c_h UVXY.
$$
Now $(t_{il}-t_{jl})UVXY=-(U^2V^2-X^2Y^2)/2$ by the gradient rule. The analogous difference for $h$ reverses this sign. These terms give exactly $4P_1$.

For any other plus point $k$ paired to $b$, the action on that pair is invariant under the diagonal general linear group. Thus $t_{ib}=-t_{ik}$ there, and likewise for $j$. The coefficient $(c_k-c_b)/u_{kb}=c_k c_b$ leaves the same factor $c_l c_h c_k c_b$ for all three choices of the minus point assigned to $k$. The remaining monomials from exchanging one slot in $UVXY(kb)^2$ are six-cycles. Each uses every edge of a three-by-three square except a perfect matching. Summing over the three assignments and the two orders at $i,j$ is symmetric in the minus labels and antisymmetric under $i,j$. Permutations of the three minus labels are transitive on these cycles. Hence their total is zero. This proves (3) vanishes. Swapping polarities treats two minus points.

### Opposite signs

Take $i$ plus and $j$ minus with the same positions as before. Write
$$
 P=u^{-1}P_{-1}+P_0+\cdots,\qquad
 P_{-1}=(ij)^2P',
$$
where $P'$ is (2) on the remaining points. The diagonal action on this pair gives $(t_{ik}+t_{jk})P_{-1}=0$. An additional identity is
$$
 tP_0=B_iP_{-1}.
 \tag{4}
$$
Indeed $P_0$ pairs $i$ to $l$ and $k$ to $j$ with coefficient $-c_l c_k$. Applying $t$ gives $2c_l c_k(ij)(il)(kj)(kl)$. On the other side the pair $k,l$ of $P'$ gives the same monomial with coefficient $2(c_k-c_l)/u_{kl}$.

The singular part of $D_i+D_j$ cancels, and its action on $P$ is regular. Its value at $u=0$ is
$$
 (\partial_z+B_i+B_j)P_0-
 \sum_{\substack{k\ne i,j\\\text{other points}}} c_k^2 t_{ik}P_{-1}.
$$
Use $D_i^2-D_j^2=(D_i-D_j)(D_i+D_j)$. The only possible pole is simple with residue twice $t$ applied to this display. Each $D_k$ at another point acts on the leading coefficient by the smaller system, since the paired slots are invariant. Thus by induction, beginning with no points, the residue from the other squares and the potential is just
$$
 -4\sum_{\substack{k\ne i,j\\\text{other points}}} s_k c_k^2 P_{-1}.
$$
Commute $t$ with $B_i+B_j$ and apply (4). We have $tP_{-1}=-(m+1)P_{-1}$ in dimension $m$ and
$$
 [B_j,B_i]P_{-1}
 =\sum_{\substack{k\ne i,j\\\text{other points}}}
 c_k^2[t_{ik},t]P_{-1}.
$$
Including the derivative of $B_i$, the total residue becomes
$$
 \sum_{\substack{k\ne i,j\\\text{other points}}}
 c_k^2\left[2(-m-2-2t)t_{ik}-4s_k\right]P_{-1}.
$$
In the two paired slots $t_{ik}P_{-1}$ has only a scalar and a traceless matrix part, since it inserts a single general linear generator there. On a polynomial $(ij)a_j(Ma_i)$ the operator $t$ acts by $-(m+2)/2$ times that polynomial minus $\operatorname{Tr}(M)(ij)^2/2$. The traceless part therefore drops out. The scalar projection of $t_{ik}P_{-1}$ is $(2s_k/m)P_{-1}$ by the two central charges $2,2s_k$ and the factor $1/2$ in $t_{ik}$. This kills the remaining residue.

There are no other possible poles. Homogeneous degree of $R$ in the positions is minus the number of plus points minus two. A polynomial of that degree vanishes. This completes (1).
