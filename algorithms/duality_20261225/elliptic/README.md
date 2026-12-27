# Full index with one scalar and one derivative kept exact

[Question](../ELLIPTIC_TEST.md) · [Ward equations](WARD.md) · [Reproduction](CHECKS.md) · [Macdonald limit](../macdonald/README.md) · [Expansion about one scalar](../giant/BALANCE.md) · [Derivative normal to Schur](../schur/winding/README.md)

For $SO(2N+1)$ and $USp(2N)$, retain the scalar $t$ and derivative $q$ as independent variables. Expand in the remaining scalar weights $u,v$, setting the other derivative weight $p=tuv/q$. In the [full index problem, equation (8)](https://arxiv.org/abs/1005.4196), the following differences vanish identically as functions of $q,t$ **at every rank**.
$$
 [u^i v^j]\big(I_{B_N}-I_{C_N}\big)\big|_{p=tuv/q}=0,
 \qquad i,j\ge0,\quad i+j\le8\quad\text{or}\quad\min(i,j)\le2 .
$$
In particular neither the powers of $t$ nor the towers of the derivative with fugacity $q$ have a cutoff. The [three-variable proof](../macdonald/README.md) also covers both axes at every degree. The [single-scalar expansion](../giant/BALANCE.md) covers a different range.

The [quadratic coefficient](quadratic/README.md) agrees at **every** degree of the other scalar. After removing the single adjoint, the square of the adjoint and its second power operation must cancel with different scalar factors. The [four-box calculation](quadratic/PATHS.md) accounts for all five column multiplicities. The [exact certificate](quadratic/CERTIFICATE.md) checks 358 alternating coefficients and the subsequent residues over the integers. The [direct projection](quadratic/direct.txt) verifies the sum separately through powers eleven and ten at two pairs of retained weights, keeping the rank variable free.

The [coefficient linear in either scalar](RESPONSE.md) agrees to every order in the other,
$$
 [u^i v]\big(I_{B_N}-I_{C_N}\big)\big|_{p=tuv/q}=0,\qquad i\ge0 .
$$
The [ordered Pieri paths](PIERI.md) and [Macdonald commutator](COMMUTATOR.md) reduce this to the odd orthogonal moment of a partition with two odd columns. There are two proofs.

* [All even-size moments at finite rank](RANK.md) follow by appending a large rectangle and taking a [geometric progression limit](STRING.md). The [symmetric tensor Higgs residue](../parent/HIGGS.md) of an $\mathcal N=2$ unitary theory implements the limit. The surviving factor is a determinant sum on the unmatched contents. The proof applies to any number of odd columns.
* [The first wrapping](WRAPPING.md) and [two extra variables](AUXILIARY.md) determine the derivative at zero rank parameter, also for any number of odd columns. For two such columns [the zeros and poles](../macdonald/ZEROS.md) and inversion recover the full rank dependence.

Both start from [the stable integral](STABLE.md), proved by a [subset shift identity](SHIFTS.md) using [a pair residue](FUSION.md). The [order of vanishing at $q=1$](NONZERO.md) is half the number of odd columns. [Unbounded-height tests](HEIGHT.md) and [independent numerical and polynomial calculations](DETERMINANT_CHECKS.md) supplement the [earlier checks through $u^{10}v$](COLUMNS.md).

## What fails for individual insertions?

Normalize by the common value at $u=v=p=0$. Write $E_{-,N},E_{+,N}$ for the resulting Macdonald averages on the two tori respectively. With $p_k$ the power sum of the defining eigenvalues, the adjoint at the $k$th power is $(p_k^2+\epsilon p_{2k})/2$ for sign $\epsilon$. For a partition $\mu$ let $M_{\epsilon,\mu}$ be the average of the product of these characters over the parts of $\mu$, including repetitions. Put $T=t^N$ and $X=T^2$. The first difference is
$$
 (M_{-,\mu}-M_{+,\mu})
 \prod_{k\ {\rm in}\ \mu}\frac{1-t^k}{1-q^k}
 =
 \begin{cases}
 0,&|\mu|\le2,\\
 (-1)^{\ell(\mu)}qH,&|\mu|=3,
 \end{cases}
$$
where $|\mu|$ is the sum of the parts, $\ell(\mu)$ their number and
$$
 H=\frac{q^2t^3 X(1-X)(t^2-X)(t^4-X)(1-t)(1-t^3)(t-q)(1-qX)}
 {(1-q)\displaystyle\prod_{i=1}^3\prod_{j=1}^{4-i}(t^{2i-1}-q^jX)} .
$$
This is generically nonzero from rank three on. For example at $N=3,\ q=1/2,\ t=1/8$ the finite root product gives $H=-43006090304268/1998623012151865$. Already the cube of the adjoint distinguishes the two measures.

## Balancing cancels the difference

Give $u,v$ degree one and $p$ degree two, keeping them independent for the moment. Define
$$
 g_k=\frac{u^k+v^k-(uv)^k-p^k}{1-p^k}.
$$
The letter is $(t^k-q^k)/(1-q^k)+(1-t^k)g_k/(1-q^k)$. If $m_k$ is the multiplicity of $k$ in $\mu$, expansion of the exponential gives
$$
 \frac{I_{B_N}-I_{C_N}}{I_{B_N}|_{u=v=p=0}}
 =\sum_{\substack{\mu\ {\rm partitions}}}
 \frac{M_{-,\mu}-M_{+,\mu}}{\prod_{k\ge1} k^{m_k}m_k!}
 \prod_{k\ {\rm in}\ \mu}\frac{(1-t^k)g_k}{1-q^k}.
$$
Through degree three the possible discrepancy reduces to
$$
 -\frac{qH}{6}\left[(u+v)^3-3(u+v)(u^2+v^2)+2(u^3+v^3)\right]=0.
$$
At degree four the cubic cycles give $qHuv(uv+p)$. The quartic cycles give $-(q+t)Hu^2v^2$. Together they give
$$
 \boxed{Huv(pq-tuv)}.
$$
Hence physical balancing is visible even at the first mixed order that can fail. Leaving $p$ free gives 31 nonzero monomials through weight eight with the exponent of $u$ at least that of $v$. After substitution every coefficient cancels. The [polynomial calculation](CHECKS.md) checks this before specializing the rank or either retained weight.

At first order in $v$ the only new factor multiplying the $v=0$ integrand is the adjoint times
$$
 \frac{(1-t)(1-u)(1-tu/q)}{1-q}.
$$
The tests here include all powers of $u$ through seven at this order. Degree in $v$ is a charge grading. Equality of these signed counts cannot determine a loop differential or its instanton corrections.
