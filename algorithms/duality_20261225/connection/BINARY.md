# A single factorial formula for all cubic product forests

[Prediction](../BINARY_TEST.md) · [Separation and currents](MOMENTS.md) · [Derivative orders](DERIVATIVES.md) · [Calculator](binary.py) · [Checks](CHECKS.md)

Use the [native current measure](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L3134-L3158) of the marked graph with auxiliary edge $AB$. The result below is for its **scalar graph kernel**, before the vertex, exterior, overall loop and automorphism factors. It applies to every cubic tree shape and arbitrary differentiated inputs. The changes of variables do not require separate reduction moves for different topologies. In particular neither the graph size nor the powers of the two dotted derivatives have a cutoff.

## The formula

Root each tree at its survivor. A vertex has two children, either smaller trees or spokes ending at $A,B$. We call these spokes leaves. Order the vertices with ancestors first, then $A,B$, order edges lexicographically with $AB$ last and call the earlier outgoing edge at a vertex the left edge. All edges are oriented away from the root, the mark from $A$ to $B$. Use the corresponding parity for an edge permutation. Changing the orientation of an edge changes the sign used for its current insertion. The chord two-form is unchanged. The dotted determinant is $\langle\lambda,w\rangle=\lambda_{+\dot a}w_+{}^{\dot a}$ in the [triangle convention](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L2433-L2449).

There are $n$ internal vertices in the forest, $n_i$ in tree $i$, which has $n_i+1$ leaves. Denote the source at its root by $\lambda_i$ and the injection at $A$ by $L$. Below vertex $v$ write $A_v,B_v$ for the two leaf counts. Every internal subtree has both types. Otherwise it has a bottom vertex with parallel spokes, giving zero. For its left child $l$ put
$$
 d_v=\frac{A_l}{A_v}-\frac{B_l}{B_v}.
$$
For a single tree the answer at zero displacement is
$$
 \boxed{\displaystyle
 \mathcal I_\Gamma(\lambda;0)=
 \frac{\langle\lambda_1,L\rangle^n}{n!(n+1)!}
 \prod_{\substack{v\\\mathrm{internal}}}d_v .}                         \tag{1}
$$
For example the one-loop answer is $\langle\lambda_1,L\rangle/2$. In the five [single trees at three loops](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L3987-L3995) the products of the $d_v$ in order are $1/6,-1/4,-1/4,1/6,0$, giving coefficients $1/864,-1/576,-1/576,1/864,0$.

For arbitrary forests and derivatives the following finite polynomial average suffices. It is written with normalized probability measures to separate the factorials. All integrations below can be done by rational arithmetic.

1. Independently for each tree $i$ take uniform simplex masses $u_j$ on its leaves $j$, positive with sum one. Let $a_i$ be their sum on leaves of type $A$. Write $\alpha_j=u_j/a_i$ there and $\beta_j=u_j/(1-a_i)$ on leaves of type $B$, extending each by zero to the other type. On every subtree a mass with subscript $v$ means its sum below $v$. Define
$$
 D_v=\frac{\alpha_l}{\alpha_v}-\frac{\beta_l}{\beta_v},\qquad
 U=L+\sum_{\substack{i\\\mathrm{trees}}}a_i\lambda_i .
$$
2. Independently of the leaves take one common simplex with coordinates $z_v>0$ at all the internal vertices of the forest and $z_0=1-\sum_{v\,\mathrm{internal}}z_v>0$. The density in the $n$ independent coordinates is $(n+1)!\,z_0$. Here $z_v$ is an integration variable, distinct from any edge displacement in the original kernel. For leaf $j$ let $\rho$ denote $\alpha$ or $\beta$ according to its type, and $\epsilon_j=-1,+1$ for $A,B$ respectively. The oriented spoke current, mark current and interior currents are
$$
 y_j=u_j\lambda_i+
    \epsilon_j U\sum_{\substack{v\\\mathrm{ancestors\ of\ }j}}
               z_v\,\frac{\rho_j}{\rho_v},
 \qquad w=z_0 U,\qquad
 y_e=\sum_{\substack{j\\\mathrm{leaves\ below\ }e}} y_j .
 \tag{2}
$$
3. For a polynomial $T$ in the currents, keeping $-y_e$ for a derivative of an edge displacement, the integral with insertion $T$ is
$$
 \boxed{\displaystyle
 \mathcal I_\Gamma[T]=
 \frac{1}{(n+1)!\prod_{i\,\mathrm{trees}} n_i!}\,
 \mathbb E\!\left[
  T\,\prod_{\substack{i\\\mathrm{trees}}}\langle\lambda_i,U\rangle^{n_i}
  \prod_{\substack{v\\\mathrm{internal}}}D_v
 \right].}                                                          \tag{3}
$$
In the empty forest the formula is ordinary multiplication. All determinants use the same $U$. Its dependence on the other trees matters even when there are no displaced derivatives.

## Solving the circuit by a unit injection

Use the [fixed-potential calculation](MOMENTS.md#a-tree-with-fixed-potentials-at-the-ends) with auxiliary resistance one. Work first in one tree with source $\lambda$ and fixed $w$. The coordinate of potential multiplying $\lambda$ at an internal vertex $v$ is denoted by $H_v$. It is the potential for unit source at the root and grounded leaves. At the leaves $H=0$. Along every edge $v\to j$ the scalar current in this test is positive. Indeed each subtree is a passive network to ground with strictly positive conductance. All splits are into positive fractions. Thus the currents on the leaves are exactly some $u_j>0$ of sum one. On the edge to any child $j$ the current is $u_j$. The resistance is
$$
 t_{vj}=(H_v-H_j)/u_j .
$$
Conversely choose any positive leaf fractions and any strictly decreasing positive internal heights, taking height zero at the leaves. This formula recovers a positive resistance chart with the required unit-source solution. Both directions are smooth.

At $v$ put $a_v$ equal to the fraction of its unit current going to type $A$, thus $a_v=a_i\alpha_v/u_v$. On leaves this gives one or zero. Let $V_v$ be the potential in the second test with no internal source and with potentials $1,0$ at $A,B$. Write $q_v$ for its incoming current at $v$ and take $q_{\rm root}=0$. The actual edge current is $u_j\lambda+q_j w$. In the subtree the unit-source response is $H_v/u_v$. The open-circuit potential is $a_v$ by reciprocity. Explicitly sum the voltage drops from $v$ to each leaf weighted by its relative mass. Each edge drop $t_{pj}q_j$ has weight $u_j/u_v$ and gives $(H_p-H_j)q_j/u_v$. By conservation this telescopes to $H_v q_v/u_v$. Therefore
$$
 V_v=a_v+H_v q_v/u_v,\qquad
 V_v=a_j+H_v q_j/u_j\quad\text{for either child }j .
$$
Let $s_v=1/H_v$ and $s_{\rm parent}=0$ at the root. Then
$$
 q_j/u_j=q_v/u_v+(a_v-a_j)s_v,\qquad
 Z_v=u_v a_v(1-a_v)(s_v-s_{\rm parent})>0 .
 \tag{4}
$$
The $Z_v$ are independent positive coordinates with the leaf fractions fixed. Sum the first equation down the path to a leaf and telescope the $a$ differences at each increment of $s$. This gives
$$
 q_j=\epsilon_j \sum_{\substack{v\\\mathrm{ancestors\ of\ }j}}
       Z_v\,\rho_j/\rho_v .
 \tag{5}
$$
Summing on the $B$ leaves shows the tree conductance is exactly the sum of its $Z_v$. The total physical current leaving $A$ is that conductance times $w$ minus $a_i\lambda_i$.

## Signed Jacobian

Take the left outgoing edges as chords and the right ones together with the mark as the spanning tree. Each right path ends at a terminal and there are no cycles. Write $p_v=u_l/u_v$. In the coordinates $(p_v,s_v)$ ordered by vertex, the passage to the ordered pair of resistances at each vertex preserves total orientation. To see the sign take logarithms of resistances and of $s_v$. Let every child-to-parent height ratio tend to zero. The matrix tends to a block lower triangular matrix, since $u_v$ uses only ancestors and the terms from descendant heights tend to zero. In the two rows of a diagonal block the entries are
$$
 \begin{pmatrix}-1/p_v&-1\\1/(1-p_v)&-1\end{pmatrix}.
$$
The determinant is positive. The chart is a diffeomorphism on a connected domain so the sign is fixed.

At fixed $w$ the left chord at $v$ contributes
$$
 -d^2y_l=-\langle\lambda,w\rangle\,du_l\wedge dq_l .
$$
In these coordinates $\partial_{p_v}u_l=u_v$ and $\partial_{s_v}q_l=u_l(a_v-a_l)$. The omitted variables in each row belong to this or an earlier vertex. Thus the full determinant is triangular by pairs. The absolute simplex coordinate change from the $p_v$ to the independent leaf fractions has Jacobian $\prod_{v\,\mathrm{internal}} u_v$ by successive binary division, or directly by using the left masses as the independent coordinates. Replacing the $s_v$ by (4) leaves, for each vertex, the signed factor
$$
 \langle\lambda,w\rangle
 \frac{u_l(a_l-a_v)}{u_v a_v(1-a_v)}
 =\langle\lambda,w\rangle D_v .
$$
Importantly, the sign can change **inside** the positive chart. Replacing this Jacobian by its absolute value would already give the wrong answer on the three-vertex fork.

Now use (4) of [the moment calculation](MOMENTS.md#a-tree-with-fixed-potentials-at-the-ends) to return to fixed injected momentum. With $C$ the sum of every $Z_v$ this costs $(1+C)^{-2}$ and sets $w=U/(1+C)$. Put $z_v=Z_v/(1+C)$, so $z_0=(1+C)^{-1}$. The $n$ conductance differentials give $z_0^{-n-1}$, the determinants give $z_0^n$ and the fixed-injection factor gives $z_0^2$. The remaining density is precisely $z_0$. This proves (2) and (3), including the single common simplex. The integrand is bounded at the ends because every conditional fraction is between zero and one.

## Factorials only

For a tree with $A_i,B_i$ leaves of each type the variable $a_i$ has beta density with parameters $(A_i,B_i)$. The conditional leaf masses $\alpha,\beta$ are independent uniform simplex vectors of their respective sizes and independent of $a_i$. Their left fractions at the internal vertices are independent beta variables with parameters $(A_l,A_r)$ and $(B_l,B_r)$, with $r$ the right child. A zero side gives a deterministic fraction. All these assertions follow by splitting a uniform simplex at a binary partition. For $p,q$ entries the substitution of total left mass $t$ and normalized left and right vectors gives Jacobian $t^{p-1}(1-t)^{q-1}$. Apply recursively, skipping empty sides. In particular the expected value of each $D_v$ is $d_v$. For one tree $\langle\lambda_1,U\rangle=\langle\lambda_1,L\rangle$, proving (1).

Every ratio $\rho_j/\rho_v$ in (2) is the product of the corresponding branch fractions from $v$ down to $j$. Thus (3) is polynomial in independent variables. Use the rising factorial $(p)_k=p(p+1)\cdots(p+k-1)$, including $(p)_0=1$. The complete rules for nonnegative powers are
$$
 \mathbb E[t^j(1-t)^k]=\frac{(p)_j(q)_k}{(p+q)_{j+k}},\qquad
 \mathbb E\!\left[z_0^{h_0}\prod_{\substack{v\\\mathrm{internal}}}z_v^{h_v}\right]
 =\frac{(2)_{h_0}\prod_{v\,\mathrm{internal}} h_v!}
 {(n+2)_{h_0+\sum_{v\,\mathrm{internal}}h_v}} .
$$
These give arbitrary coefficient insertions, also on the marked edge. One need not expand the product of the signed differences. In a monomial of the other factors, at each vertex simply shift the four counts by the corresponding powers of the branch fractions. Multiply the beta moments by the **difference of the two shifted left means**. This follows by inserting once more the left fraction of each type in turn. The [implementation](binary.py) retains these signs and the distinction between ordinary and divided input derivatives.
