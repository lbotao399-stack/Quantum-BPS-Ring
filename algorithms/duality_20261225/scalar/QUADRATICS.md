# Three families of relations among the six quadratic traces at rank five

[Prediction](TWO_QUADRATICS_TEST.md) · [Detection map](README.md#a-coefficient-that-detects-products-at-every-rank) · [All scalar traces](SERIES.md#two-planes) · [Operator support](FIVE.md) · [Integer tests](quadratics.py)

In the ordered relative theory take $SO(11)$ or $Sp(5)=USp(10)$. Work modulo the marked span over the Laurent field of the loop parameter. At level $j=2(E+J_L)=34$, with energy $E$ and left spin weight $J_L$, the first multiplet $P_5$ in the growing charge range has 21 components. In the space $V$ of the three scalar polarizations they form $S^5 V$ after removing the common fourth determinant power. Use only the defining quadratic traces $L$ as multipliers. A product of degree $k$ in these traces has level $34+4k$.

Separate two signed planes with scalar triples $x,y\in V^*$ and project the remaining block to the three-dimensional quotient at level 26. On this projection the six traces give twice the entries of the symmetric form $q=x^2+y^2$. Here $x^2(v,v)=x(v)^2$ for $v\in V$. Represent the input by a polynomial $F(q;\xi)$ of degrees $k,5$, with $\xi\in V^*$ testing its quintic polarization. A pure input $P_5(v^5)$ gives $\xi(v)^5$. Use the usual polarization with coefficient one on a repeated argument. The detected relations are exactly those for which the quintic vanishes on $(\ell,x,x,y,y)$ for every $\ell\in V^*$ and every such pair. One nonzero common factor from descent has been dropped.

Over the polynomial ring in the six entries of $q$ the kernel of this projection has the following **minimal generating representations**. Rows denote flavour partitions with the common determinant removed. The degree-four row disproves the degree-three generation prediction.

| Degree | Level | Rows | Independent new relations |
|---:|---:|---|---:|
| 2 | 42 | $(5,2,2)$ | 10 |
| 3 | 46 | $(7,2,2)$ | 21 |
| 4 | 50 | $(7,5,1)$ | 60 |

The first family consists of $\xi^{\mathsf T}\operatorname{adj}(q)\xi$ times arbitrary cubics in $\xi$, with $\operatorname{adj}$ the classical adjugate. The second consists of $\det(q)$ times arbitrary quintics. For the third take the flavour orbit of the following highest polynomial. Write $q_{\cdot i}$ for column $i$ in a scalar basis.
$$
\det(q_{\cdot1},q_{\cdot2},\xi)
 (q_{22}\xi_1^2-2q_{12}\xi_1\xi_2+q_{11}\xi_2^2)
 (q_{11}\xi_1\xi_2-q_{12}\xi_1^2).
$$
All three statements concern the two-plane measurement. For example the first ten give [nonzero products as states](../contour/upstairs/README.md), whether or not they are marked.

## Factoring out the first two families

Put $u=x+\mathrm i y,\ v=x-\mathrm i y$, with $\mathrm i^2=-1$, so $2q=uv^{\mathsf T}+vu^{\mathsf T}$. The entries and the minor $\Delta_{ij}=u_i v_j-u_j v_i$ satisfy
$$
 u_i v_j=q_{ij}+\tfrac12\Delta_{ij},\qquad
 \Delta_{ij}\Delta_{kl}=-4(q_{ik}q_{jl}-q_{il}q_{jk}).
$$
Hence every polynomial of bidegree $(k,k)$ symmetric under interchange of $u,v$ is a polynomial of degree $k$ in $q$. Group the factors in pairs $u_i v_j$, average and replace each pair of minors. The kernel of this substitution on the six entries is precisely $(\det q)$. Indeed the image fills the symmetric matrices of rank at most two by congruence. This hypersurface is irreducible as the image of the pairs, and the determinant has a simple zero at $\operatorname{diag}(1,1,0)$.

Scale $u,v$ inversely with $q$ fixed. In the symmetric fourth power,
$$
 x^2y^2=-\tfrac1{16}(u^4-2u^2v^2+v^4).
$$
The three different scaling weights show that each of $u^4,u^2v^2,v^4$ times any linear slot must pair to zero. Taking that slot to be $u$ or $v$ gives all six coefficients of the quintic on the plane they span. The substituted polynomial is therefore divisible by the irreducible determinant $D=\det(u,v,\xi)$. Write it as $D G$. The polynomial $G$ is skew under exchange of $u,v$ and has degrees $(k-1,k-1,4)$. For $k=0$ this already gives zero.

Differentiate once in $\xi$ along $\ell$ and evaluate at $\xi=a u+b v$. Only the derivative of $D$ contributes. Its factor $\det(u,v,\ell)$ is generically nonzero. The three required coefficients are exactly the even powers of $b$ in this restricted quartic. Consequently
$$
 G(u,v;a u+b v)=a^3 b\, K(u,v)-a b^3\, K(v,u)
$$
with $K$ of bidegree $(k+2,k)$. These conditions suffice as well. Vanishing of $K$ is precisely divisibility of $F$ after substitution by
$$
 D^2=-4\,\xi^{\mathsf T}\operatorname{adj}(q)\xi .
$$
The factor left after division is again balanced and symmetric, and cubic in $\xi$. This proves the first family modulo the second. The degree-three determinant generators are independent modulo multiples of the first family. In a relation reduce modulo $\det q$ and use that the resulting ring is a domain. The cubic multiplier of degree one in $q$ must itself be zero there, hence identically zero.

## The remaining coefficient vanishes to fourth order

Substitute $v=u+t w$ and $a=s-b$, with $s,t$ scalar parameters and $w$ an arbitrary covector. The quartic is now evaluated at $s u+b t w$. Write $K'=K(v,u)$. Its two final coefficients give
$$
 t^4\mid (-K+K'),\qquad t^3\mid(3K-K').
$$
Thus $K(u,u+t w)$ starts at order at least three. Its coefficient at order three is odd under exchanging the two arguments, since the base point then moves by $t w$ and the displacement changes sign. The first divisibility makes it even as well. The coefficient is zero.

By Pieri's rule the bidegree $(k+2,k)$ decomposes without multiplicities. With $\Delta=\Delta_{12}$ its highest vectors are
$$
 \Delta^i u_1^{k+2-i}v_1^{k-i},\qquad 0\le i\le k.
$$
Each has exact order $i$ at the diagonal for generic $u,w$. The order condition is invariant under flavour changes, leaving only $4\le i\le k$. Each such representation occurs. In the displayed degree-four generator the first determinant is $-\Delta D/4$. At $\xi=a u+b v$ the next two factors equal $-a b\Delta^2$ and $\Delta(b^2 v_1^2-a^2u_1^2)/2$. Hence
$$
 K=-\Delta^4 u_1^2/8 .
$$
The first flavour lowering supplies $\Delta^4 u_1 u_2$ up to a nonzero constant. Use
$$
 q_{12}u_1^2-q_{11}u_1u_2=\Delta u_1^2/2,\qquad
 q_{11}q_{22}-q_{12}^2=-\Delta^2/4,\qquad
 q_{11}=u_1 v_1 .
$$
The first equation gives $i=5$, the second increases $i$ and $k$ by two, and the third increases $k$ alone. This generates all allowed highest vectors. Restoring the determinant of $D$ gives rows $(2k+3-i,i+1,1)$. In degree four only $(7,5,1)$ remains. This proves both minimality and exhaustion.

## Graded dimensions

With binomials zero when the upper entry is smaller than the lower one, the projected dimension in degree $k$ is
$$
\begin{aligned}
 &21\left[\binom{k+5}{5}-\binom{k+2}{5}\right]
 -10\left[\binom{k+3}{5}-\binom{k}{5}\right]\\
 &\hspace{10mm}
 -\sum_{\substack{4\le i\le k\\\text{remaining flavour summands}}}
          \frac{(2k+3-2i)(2k+4-i)(i+1)}{2}.
\end{aligned}
$$
The last sum uses the three-row Weyl dimensions. Summing by $k=i+n$ with $n\ge0$ gives the Hilbert series in the quadratic degree variable $t$
$$
 \frac{21-10t^2-21t^3-60t^4+164t^5-144t^6+60t^7-10t^8}{(1-t)^6}.
$$
The numerator after removing one factor $1-t$ evaluates to 18 at one, twice the generic rank nine on the cubic determinant hypersurface.

[quadratics.py](quadratics.py) checks the rational polynomial identities, all three highest-weight conditions and the gradients of the quintics on the plane. Independently it expands the original $x,y$ coefficients in integer monomials, sorts the two planes, groups by flavour weight and computes each rank over the rationals. Run `python3 -Bu quadratics.py` here. The polynomial and integer [results](five.txt) give

| Degree | Inputs | Detected | Kernel |
|---:|---:|---:|---:|
| 0 | 21 | 21 | 0 |
| 1 | 126 | 126 | 0 |
| 2 | 441 | 431 | 10 |
| 3 | 1,176 | 1,095 | 81 |
| 4 | 2,646 | 2,250 | 396 |
| 5 | 5,292 | 4,095 | 1,197 |
| 6 | 9,702 | 6,846 | 2,856 |
