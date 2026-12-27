# Two lifts at every power of the baryon

[Prediction](BARYON_TEST.md) · [Charges](QUIVERS.md) · [Schur sign](SIGN.md) · [Fixed-charge checks](baryon.txt)

In the odd chain take $r_i=r-i$, $m_i=2r_i+1$, $1\le i\le L$, with $r_L\ge2$. Use the [coherent arrows](QUIVERS.md) $X_i:V_{i-1}\to V_i$ and the alternating tensor $A$ at node $L$. The orthogonal space $V_0$ has its given symmetric form. The covector $v_L$ of the signed maximal Pfaffians of $A$ obeys $v_L A=0$. Use the volume form at the special linear node to regard it as a covector. Propagate it down and back up by
$$
 v_{i-1}=v_i X_i,\qquad
 z_0=v_0^\sharp,\qquad z_i=X_i z_{i-1},\qquad D=v_i z_i .
$$
Here the sharp uses the inverse orthogonal form. The last expression is independent of $i$. The [charge map](QUIVERS.md) gives
$$
 \operatorname{wt}(D)=a^{2r_L}\prod_{i=1}^L x_i^2
 =b^{2r}=\operatorname{wt}(\det S)
$$
with $S$ the symmetric tensor at the even end. The two baryons have Schur weight $r$.

For every $k\ge1$ take their $k$th powers and keep all those flavour charges fixed. Each power is the only state at weight $rk$. At weight $rk+1$ the **entire** free relative complexes and first differential are as follows. Use $j$ for derivative order plus the number of $p=\partial c$ ghosts, and ghost degree increasing from left to right.

| $j$ | Ghost numbers | Odd chain | Rank | Even chain | Survivors in each |
|---:|---|---|---:|---|---:|
| 0 | $-1,0$ | $L\to 2L+1$ | $L$ | $0\to L+1$ | $L+1$ |
| 1 | $0,1$ | $L+1\to L$ | $L$ | $1\to 0$ | $1$ |

Thus **$2L$ pairs** disappear on the odd side and none on the even side in this block. These are two different arrows of the same leading split, both required. The [common harmonic representatives](../voa/HODGE.md) give the same dimensions after adding the double contraction. For the weak physical interpretation see [the protected sign argument](SIGN.md#what-this-proves-about-lifts).

## The matrices

Use $q$ in this section for the single-contraction differential. The tilded fields are the conjugate hypermultiplet letters. Write $J_i=\operatorname{Tr}(X_i\widetilde X_i)$. For the end let $M_A$ be the matrix moment, defined by
$$
 \operatorname{Tr}(\xi M_A)=\widetilde A(\xi A+A\xi^{\mathsf t})
$$
for a general linear variation $\xi$. Hence $v_L M_A=0$ and $\operatorname{Tr}M_A=2\widetilde A(A)$. The symbol $\widetilde A(A)$ denotes the canonical pairing on the exterior square. With $b_i$ the antighost at the special linear node and subscript zero on parentheses denoting the traceless part, the moment equation is
$$
 q b_i=
 \begin{cases}
 (X_i\widetilde X_i-\widetilde X_{i+1}X_{i+1})_0,&i<L,\\
 (X_L\widetilde X_L+M_A)_0,&i=L.
 \end{cases}
$$
This uses the trace form and the relative sign of the fundamental and dual actions. Put
$$
 B_i=D^{k-1}v_i b_i z_i,\qquad
 P_i=D^{k-1}v_{i-1}\widetilde X_i z_i .
$$
The $L$ inputs at $j=0$ map to
$$
 \begin{aligned}
 qB_i&=P_i-P_{i+1}-D^k(J_i-J_{i+1})/m_i,\quad i<L,\\
 qB_L&=P_L-D^k(J_L+2\widetilde A(A))/m_L .
 \end{aligned}
$$
The coefficients of $P_1,\ldots,P_L$ have determinant one. The surviving representatives are the $L+1$ neutral current polynomials times $D^k$.

For $j=1$ write
$$
 F_i=D^{k-1}v_i p_i z_i,\quad
 T_i=D^{k-1}v_i(\partial X_i)z_{i-1},\quad
 T_A=D^{k-1}(\partial v_L)z_L .
$$
Orthogonal skewness gives $F_0=0$. At derivative order one the gauge variation is $q(\partial X_i)=-p_i X_i+X_i p_{i-1}$ and $q(\partial v_L)=v_Lp_L$. Thus
$$
 q T_i=F_{i-1}-F_i,\qquad q T_A=F_L,\qquad
 \partial D^k=2k(T_1+\cdots+T_L+T_A).
$$
The first $L$ columns have determinant $(-1)^L$. Precisely the derivative survives. In the even chain the representatives are the corresponding currents times $(\det S)^k$ and the derivative of this power.

## Why there are no other columns

Each hyper letter costs weight $1/2$. At fixed charges with one extra unit of weight one can add just one neutral pair, one antighost, one positive ghost or one derivative. There is no derivative truncation. It suffices to bound the invariant polynomials of these four types on the dense set $D\ne0$, because polynomial restriction to that set is injective before taking any cohomology.

At each special linear node split $V_i=\ker v_i\oplus\langle z_i\rangle$. Write $W_i=\ker v_i$, also for $i=0$. The links are block diagonal by construction. Fix $D$, make the last alternating block standard on $W_L$ and choose special linear frames with the last covectors and vectors fixed. This uses determinant one because the last covector is the top Pfaffian of the block. At the orthogonal end put $z_0$ on a fixed axis of squared length $D$. The line entries of the links are thereby fixed, and the remaining arbitrary matrices are
$$
 Y_i:W_{i-1}\longrightarrow W_i .
$$
The residual frame group is $SO(W_0)\times SL(W_1)\times\cdots\times SL(W_{L-1})\times Sp(W_L)$. A scalar function of this fixed degree is determined at $D=1$ by homogeneity. The possible square root at the orthogonal end creates no extra orbit.

Here is a weight test on that slice. Scale $W_i$ by an independent scalar $s_i$ and its complementary line by $s_i^{1-m_i}$. Use $s_0=1$. Compensate the links by $s_i^{m_i-1}s_{i-1}^{1-m_{i-1}}$ and $A$ by $s_L^{-2}$. All charges being counted have weight one multiplicatively under this action. In additive notation let $H_i$ be the weight of $s_i^{m_i}$ and $H_0=0$. Then $Y_i$ has weight $H_i-H_{i-1}$. Since these $L$ weights are independent, no polynomial of positive degree in the blocks is neutral on its own.

* For an adjoint letter only the traceless block scalar at each special linear node survives. An off-diagonal of weight $-H_i$ would need one copy of each of $Y_1,\ldots,Y_i$. The resulting single $W_0$ index has no invariant. At the orthogonal end a skew endomorphism has no fixed vector under $SO(W_0)$. This gives $L$ independent columns, for either ghost species.
* A conjugate link has a neutral line entry and a reverse block of weight $H_{i-1}-H_i$, paired uniquely with $Y_i$. Its other two weights are $-H_i,H_{i-1}$. The first again leaves a single $W_0$ index. The second is positive, or for $i=1$ is itself a single $W_0$ index. The conjugate alternating tensor gives only its invariant symplectic contraction, since its mixed block has weight $H_L$. Thus the maximum is $2L+1$. The polynomials $P_i,D^k J_i,D^k\widetilde A(A)$ attain it, by varying each reverse block, line and end contraction separately.
* A differentiated link transforms as a fresh upper matrix under constant gauge transformations. Its weights are $0,H_i-H_{i-1},H_i,-H_{i-1}$. Only the line entry contributes, by the same free-index test. The differentiated alternating tensor has one invariant contraction on $W_L$. Its mixed weight $-H_L$ again leaves a single $W_0$ index. These give the independent $T_i,T_A$.

In the even chain the minimum power has only symmetric letters. On the open set $\det S\ne0$ the stabilizer at node zero is $SO(2r)$. All other nodes are unbroken in the absence of links. No adjoint has a singlet. Each link and its conjugate give a unique contraction by irreducibility, and the conjugate symmetric tensor gives its trace against $S$. Only the derivative of the determinant can occur in the derivative block. This proves completeness in that frame too.

## Two endpoints in a single unitary theory

For $SU(m)$ with $m=2N+1$ and both tensors, set $v=v_N(A)$ to be the signed-Pfaffian covector, $z=S v^{\mathsf t}$ and $D=vz$. It is the last coefficient of the [pencil](HIGGS.md). The compared charges are $((m-1)k,k)$ and $(0,mk)$. At weight $mk/2+1$ the same table holds with $L=1$. Indeed at fixed nonzero $D$ the translation in the [alternating slice](HIGGS.md#alternating-endpoint) removes the mixed symmetric entries. The remaining symmetric block has weight $2H$ for $H$ the weight of $s^m$ in the previous scaling, now compensating $S$ by $s^{2m-2}$. The adjoint has one invariant scalar block and its mixed weights $\pm H$ cannot be compensated. The conjugate symmetric tensor contributes the line and the reverse block, the conjugate alternating tensor only the scalar. A derivative gives one contraction per tensor.

Define $M_S$ by the same moment rule as $M_A$, with the symmetric square in place of the exterior square. The two arrows are
$$
 \begin{aligned}
 q(D^{k-1}v b z)&=D^{k-1}v M_S z
 -\frac{2D^k}{m}\big(\widetilde S(S)+\widetilde A(A)\big),\\
 q(D^{k-1}v(\partial S)v^{\mathsf t})&=-2D^{k-1}v p z,\qquad
 q(D^{k-1}(\partial v)z)=D^{k-1}v p z .
 \end{aligned}
$$
Both are nonzero. At the opposite determinant the stabilizer is $SO(m)$, the alternating representation has a single invariant endomorphism for $m\ge5$, and the two arrows are absent. Thus the self-comparison also needs exactly two leading pairs. No primitive generator count is inferred from these baryon products.
