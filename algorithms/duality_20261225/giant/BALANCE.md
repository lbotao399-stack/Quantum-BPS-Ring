# Independent weights and the first difference off the physical locus

[Single sums](README.md) · [Finite moments](MOMENTS.md) · [Calculation](balance.py) · [Checks](CHECKS.md) · [All orders for three variables](../macdonald/README.md)

Keep the scalar weight $t$ fixed. Denote total degree in $u,v,p,q$ by $d$. Use $B_N=SO(2N+1)$ and $C_N=USp(2N)$. With the physical letter in (1), the [exact calculation](checks.txt) gives
$$
 [I_{B_N}-I_{C_N}]_d=0\qquad
 (tuv=pq,\ 0\le d\le18,\ \text{every } N).
$$
There is **no cutoff in $t$**. The same conclusion follows for (4) at every wrapping number through this order. The [charge conventions](../interior/INDEX.md) assign $t,u,v$ two units on their respective axes, and $p,q$ one unit on each of the three axes with opposite right spin. Thus $d$ is half the sum of the two doubled charges off the $t$ axis. If $t$ is chosen on the largest axis, $d\le j/3$ where the level $j$ is the sum of all three doubled charges. The statement covers every charge through $j=56$ by integrality, and infinitely many at higher levels.

## The first obstruction

Drop the relation $tuv=pq$ while keeping the same rational letter. Write $\phi_h(t^2)=\prod_{i=1}^h(1-t^{2i})$. The difference still vanishes identically before $d=6$. At $d=6$ for $N\ge3$ it is exactly
$$
 \begin{aligned}
 &[\phi_N(t^2)(I_{B_N}-I_{C_N})]_6\\
 &\quad=t^{2N-4}(1-t)(1-t^3)
 (1-t^{2N-4})(1-t^{2N-2})(1-t^{2N})\\
 &\qquad\quad{}\cdot(p-u)(p-v)(q-u)(q-v)(pq-tuv).
 \end{aligned}
$$
At lower ranks the difference vanishes. The factor $pq-tuv$ is essential at generic independent weights. The other four zeros occur when one numerator and one denominator of the letter cancel. This is a test of the balancing condition. The unbalanced expression has no interpretation here as a physical BPS index.

## Rank dependence

Expand the index with the scalar weight absorbed into the measure. For a partition $\mu$ of cycle lengths write $m_n(\mu)$ for the multiplicity of $n$ and $z_\mu=\prod_{n\ge1}n^{m_n(\mu)}m_n(\mu)!$. At degree at most $d$ one needs only $|\mu|\le d$. Integrate the insertion
$$
 \prod_{n\ {\rm in}\ \mu}
 \frac{p_n^2+\epsilon p_{2n}}2
$$
with repetitions, using the defining power sums $p_n$ and the group sign $\epsilon$ in (1). Its multiplier is $z_\mu^{-1}\prod_{n\ {\rm in}\ \mu}[(1-t^n)g_n]$. Here
$$
 g_n=1-\frac{(1-u^n)(1-v^n)}{(1-p^n)(1-q^n)} .
$$

For a Hall–Littlewood shape $\lambda$ of length $\ell$, let $o$ count its odd parts and $D_\lambda=\prod_{i>0}\phi_{\lfloor m_i(\lambda)/2\rfloor}(t^2)$. The [finite moments](MOMENTS.md), after multiplication by $\phi_N(t^2)$, are zero outside their respective multiplicity tests. Inside them they are
$$
 {N\brack h}_{t^2}\frac{\phi_h(t^2)}{D_\lambda}
 \begin{cases}
 t^{o/2},&B_N,\quad h=\lfloor\ell/2\rfloor,\\
 1,&C_N,\quad h=\ell/2 .
 \end{cases}
$$
The Gaussian binomial is $\prod_{i=0}^{h-1}(1-t^{2N-2i})/\phi_h(t^2)$. The prefactor multiplying it is polynomial since the sum of the half multiplicities rounded down is at most $h$. The binomials have distinct degrees in $t^{2N}$, so vanishing of their coefficients tests all ranks. In both groups $h\le |\mu|\le d$.

At order six only $h=3,4$ remain off balance. Before the common clearing by $6!$ their coefficients are
$$
 t^2\phi_3(t^2)(1-t)(1-t^3)
 (p-u)(p-v)(q-u)(q-v)(pq-tuv)
$$
times $1,t^8-1$, respectively. They combine by
$$
 {N\brack 3}_{t^2}+(t^8-1){N\brack 4}_{t^2}
 =t^{2N-6}{N\brack 3}_{t^2}.
$$
The program compares all monomials to these polynomials before imposing the relation.

## The highest rank degree cancels identically

At $h=d$ only the column $(1^{2d})$ can contribute. In the Hall–Littlewood Cauchy identity use the auxiliary alphabet with $p_n=-z^n/(1-t^n)$. The kernel becomes the generating function of $(-z)^r e_r$ for the elementary symmetric functions $e_r=P_{(1^r)}$. Thus substitution of this alphabet extracts the column coefficients divided by $b_{(1^r)}=\phi_r(t)$, with sign $(-1)^r$.

On the exterior-square insertion exponential the substitution gives
$$
 \exp\left(\sum_{\substack{n\ge1\\\text{plethystic powers}}}
 \frac{g_n z^{2n}}{n(1-t^{2n})}\right).
$$
On the symmetric-square exponential it inserts an extra $t^n$ in each summand. Its column coefficient is therefore $t^d$ times the exterior one. This is just the excess factor $t^{o/2}=t^d$ in the orthogonal moment. The cancellation holds for arbitrary common $g_n$ with $\widehat g_n=g_n$ and order at least $n$.

## Polynomial computation

[moments.py](moments.py) stores column heights $\lambda'_i$. Multiplication by $e_k$ adds vertical strips of size $k$, each resulting shape $\nu$ having coefficient
$$
 \prod_{i>0}{\nu'_i-\nu'_{i+1}\brack\nu'_i-\lambda'_i}_t .
$$
Newton's identities give all power sums. A symplectic projection requires even column heights. An odd orthogonal projection requires even differences of heights at positions $(1,2),(3,4),\ldots$. Each new box can repair at most one of the respective parity violations. Discard a term only if its needed number of boxes exceeds the remaining allowance, including the unfinished multiplication. The unpruned calculation is compared through degree ten.

[balance.py](balance.py) expands symmetric polynomials in the four variables $u+v,uv,p+q,pq$. This is lossless since the two pairs are separately symmetric. On the physical locus replace $pq$ by $tuv$. Clear $d!$ at the chosen cutoff, divisible by every $z_\mu$ by the conjugacy-class formula. The remaining sums are exact integer polynomials in $t$. The zero test at order eighteen uses all 1,597 cycle types including the empty one.
