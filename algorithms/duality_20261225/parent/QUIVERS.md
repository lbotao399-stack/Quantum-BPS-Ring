# The full chain of orientifold pairs at fixed vector scalar

[Question](QUIVER_TEST.md) · [One unitary node with two tensors](README.md) · [Paired moment](../macdonald/README.md)

For $r>L$ take $r_i=r-i$, $m_i=2r_i+1$, $M_i=2r_i$. The $\mathcal N=2$ chains in [Amariti, Fazzi, Rota and Segati, (4.3), (4.5)](https://arxiv.org/abs/2108.05397v3), following [Uranga](https://arxiv.org/abs/hep-th/9803054), are
$$
 \begin{aligned}
 & SO(m_0) - SU(m_1) - \cdots - SU(m_L)
       &&\text{with alternating tensor at } L,\\
 & SU(M_0) - SU(M_1) - \cdots - USp(M_L)
       &&\text{with symmetric tensor at } 0 .
 \end{aligned}
$$
All links and end tensors are full hypermultiplets. Keep $p=0$ and the derivative $q$ and vector scalar $t$ independent. For a chiral weight $w$ the conjugate partner has weight $pq/(tw)$. These are the type A Macdonald measures of the [unitary integral](README.md). This limit keeps one chirality of every hypermultiplet. In the ordinary $\mathcal N=2$ Schur Macdonald limit $pq/t$ is kept fixed instead.

Use $x_i$ on the link from $i-1$ to $i$ in the first chain. It is fundamental at $i$ and dual at $i-1$. Use $y_i$ on the corresponding link in the second chain with the arrow reversed. At a real or symplectic end take the defining representation. The two end tensors have upper indices and carry $a$ and $b$ respectively. With $W_0=1$ set
$$
 b^r=a^{r_L}\prod_{i=1}^L x_i,\qquad
 W_j^{r_j}=b^{-j}\prod_{i=1}^j x_i,\qquad
 y_i=x_i\sqrt{W_i/W_{i-1}} .
 \tag{1}
$$
Then the **unnormalized indices coincide** at all ranks and lengths, including independent flavour weights. At $L=0$ this reduces to [the adjoint identity](../macdonald/README.md). For $L>0$ we exhibit the same contribution at each pair of partition labels.

### Charge convention

One may take common logarithmic parameters for (1). The simultaneous charge one of every chiral at the two ends is preserved. A charge $+2r_i$ on $x_i$ and $-2r_i$ on $x_{i+1}$, for $i<L$, becomes $+m_i,-m_i$ on $y_i,y_{i+1}$. For $i=L$ take $+2r_L$ on $x_L$ and $-2$ on $a$. It becomes $+m_L$ on $y_L$. In all cases the extra charge of $b$ is zero. These follow by substituting in (1), and reproduce the link charges of Tables 5 and 6 of the cited paper with the second chain read in reverse. The summands below are single-valued in the original variables.

## Projection at every unitary node

Use the [Cauchy expansions and finite norm](README.md#type-a-projection). A link contributes
$$
 \sum_{\lambda\ \mathrm{partitions}} w^{|\lambda|} b_\lambda
 P_\lambda(Z)P_\lambda(Y^{-1})
$$
for defining alphabets $Z,Y$ at its two ends. Projection with one upper and one dual polynomial forces their signatures to differ by a determinant power. With two upper polynomials it forces rectangular complements. The smaller adjacent gauge dimension is two less. Thus the allowed determinant powers are nonnegative and unique once the shapes are fixed.

Choose integers $d_1,\ldots,d_L\ge0$ and put $D_i=d_i+\cdots+d_L$. Choose a partition $\nu$ inside $(d_L^{r_L})$, padding with zeroes. Define
$$
 \tau_L=(d_L-\nu_{r_L},\ldots,d_L-\nu_1),\qquad
 \tau_i=(d_i+(\tau_{i+1})_1,\ldots,d_i+(\tau_{i+1})_{r_{i+1}},d_i)
 \quad(i<L),\qquad
 \rho=(D_1,\ldots,D_L,\nu).
$$
As before $\nu^2$ repeats every row twice. The labels are

| Factor | First chain | Second chain |
|---|---|---|
| End tensor | $\nu^2$ | $\rho^2$ |
| Link $i$ | $\lambda_i=(D_i,\tau_i^2)$ | $\tau_i^2$ |
| Signed gauge integral | $B_{\lambda_1}(t^r)$ | $C_{\tau_L^2}(t^{r_L})$ |

Here $B,C$ are the odd orthogonal and symplectic moments, with a displayed argument for finite rank and none for the stable value. To see completeness, start on the first side from the alternating tensor, which has only paired shapes. The last projection takes its complement in $(d_L^{m_L})$. Each previous projection adds $d_i$ to all $m_i$ rows of the padded next shape. On the second side start at the symplectic integral, which kills every unpaired shape. Each projection except the last adds equal rows to the padded smaller signature. At node zero take the complement in $(D_1^{M_0})$. The free width $D_1$ is at least the largest part of $\tau_1$, precisely the condition $d_L\ge(\tau_L)_1$ after extracting the shifts. All choices occur once.

The monomials agree. Indeed
$$
 |\tau_i|=\sum_{\substack{i\le j\le L\\\text{unitary shifts}}} r_jd_j-|\nu|,\qquad
 a^{|\nu|}\prod_{i=1}^L x_i^{D_i+2|\tau_i|}
 =b^{|\rho|}\prod_{i=1}^L y_i^{2|\tau_i|}.
$$
For the coefficient of $|\nu|$ in the logarithm use $W_L=b/a$. For each $d_j$ use $b^j W_j^{r_j}=\prod_{i=1}^j x_i$.

## Signed integrals and normalization

Complement $\lambda_1$ in $(D_1^{m_0})$. The result is $(\rho^2,0)$. By determinant one, inversion and the [paired moment theorem](../macdonald/ZEROS.md),
$$
 B_{\lambda_1}(t^r)=R_\rho(t^{2r})B_{\rho^2},\qquad
 C_{\tau_L^2}(t^{r_L})=R_\nu(t^{2r_L})C_{\nu^2}.
$$
The second equality also uses the complement of $\tau_L^2$ on the symplectic alphabet. With
$$
 r(z)=\frac{1-z}{1-qz/t},\quad
 R_\nu(X)=\prod_{(i,j)\in\nu}r(Xq^{j-1}t^{2-2i}),\qquad
 R^A_\lambda(X)=\prod_{(i,j)\in\lambda}r(Xq^{j-1}t^{1-i}),
$$
the two coefficients after removing the common stable factors $C_{\nu^2}B_{\rho^2}$ and vector vacua are
$$
 b_{\nu^2}R_\rho(t^{2r})\prod_{i=1}^L R^A_{\lambda_i}(t^{m_i}),\qquad
 b_{\rho^2} R_\nu(t^{2r_L})\prod_{i=1}^L R^A_{\tau_i^2}(t^{M_{i-1}}).
 \tag{2}
$$
There is no need to divide by a moment. To compare, split off each first row
$$
 R^A_{\lambda_i}(t^{m_i})=R_{(D_i)}(t^{m_i})R^A_{\tau_i^2}(t^{M_i}).
$$
Norm invariance in $M_i$ variables under determinant shifts and the final complement gives
$$
 b_{\nu^2}\prod_{i=1}^L R^A_{\tau_i^2}(t^{M_i})
 = b_{\tau_1^2}R^A_{\nu^2}(t^{M_L})\prod_{i=2}^L R^A_{\tau_i^2}(t^{M_{i-1}}).
$$
The remaining complement and row factors are
$$
 \begin{aligned}
 b_{\tau_1^2} R^A_{\rho^2}(t^{M_0})&=b_{\rho^2} R^A_{\tau_1^2}(t^{M_0}),\\
 R^A_{\rho^2}(t^{M_0})&=R^A_{\nu^2}(t^{M_L})
 \prod_{i=1}^L R_{(D_i)}(t^{m_i})R_{(D_i)}(t^{M_{i-1}}),\\
 R_\rho(t^{2r})&=R_\nu(t^{2r_L})\prod_{i=1}^L R_{(D_i)}(t^{M_{i-1}}).
 \end{aligned}
$$
This proves (2) term by term. The vector vacuum contributes one factor $(qt^{d-1};q)_\infty/(t^d;q)_\infty$ per Casimir of degree $d$. The first chain has the extra even degrees $M_0,\ldots,M_{L-1}$ at its orthogonal end. The second has exactly those extra degrees at its unitary factors because $M_{i-1}=m_i+1$. This proves equality with the vacuum included.

## An orientation check

The literal all-upper choice at both ends of every link in the [initial test](QUIVER_TEST.md) does not give (1). For $r=4,L=2$ take the coefficient of $x_1^2x_2^5 a^0$. With both letters upper at the middle $SU(7)$ the shapes $(1^2),(1^5)$ are complementary. On the orthogonal side $e_2$ has average
$$
 \frac{t-q}{1-t^2}\frac{1-t^8}{1-qt^7},
$$
so the coefficient divided by the vacuum is this expression times $R^A_{(1^2)}(t^7)R^A_{(1^5)}(t^5)$, generically nonzero. Under the inverse of (1) the required monomial is $b^{11/7}y_1^{10/7}y_2^4$. It cannot occur. With coherent arrows the original charge is already forbidden by the centre of $SU(7)$. Exchanging the two chiral halves of one full hyper also exchanges which weight stays finite in taking the limit.
