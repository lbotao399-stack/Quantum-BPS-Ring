# One adjoint insertion from two shape identities

[Arbitrary-size proof](RANK.md) · [Independent first wrapping](RESPONSE.md) · [Original test](../COLUMN_TEST.md) · [Rank derivative](WRAPPING.md) · [Exact tests](COLUMNS.md) · [Index](README.md)

Use the [Macdonald integral](../macdonald/README.md) at $p=v=0$. The exterior square on the odd orthogonal side has character $e_2=(p_1^2-p_2)/2$, the symmetric square on the symplectic side $h_2=(p_1^2+p_2)/2$. Here $p_j$ denotes the defining power sum. The coefficient linear in $v$ after balancing is obtained by multiplying the adjoint insertion by $(1-t)(1-u)(1-tu/q)/(1-q)$. It suffices to compare the two insertions.

This page reduces the comparison at arbitrary degree to (I) and (II) below. The [finite proofs](COLUMNS.md) check both by polynomial identities in $q,t$ up to the indicated sizes. No linear independence of rational functions of the rank is required.

## The two identities

Let $B_\lambda(T)$ be the normalized odd orthogonal moment of the type A monic Macdonald polynomial $P_\lambda$ at virtual rank $T$. Write $B_\lambda=B_\lambda(0)$, and let $C_\lambda$ be the symplectic stable moment. For a box $(i,j)$ use content $q^{j-1}t^{1-i}$. For a partition $\nu$ let $\nu^2$ repeat each row twice and write
$$
 R_\nu(x)=\prod_{(i,j)\in\nu}\frac{1-xq^{j-1}t^{2-2i}}{1-xq^j t^{1-2i}},\qquad x=T^2.
$$
The paired finite moments have this common factor by [the paired theorem](../macdonald/ZEROS.md).

For an arbitrary shape $\mu$ set $\alpha=(\mu_1,\mu_3,\ldots)$ and $\nu=(\mu_2,\mu_4,\ldots)$. The boxes in $\mu/\nu^2$ are the bottom boxes of its odd columns. For **two** such boxes, with contents $a,b$, the first identity is
$$
 B_\mu(T)=B_\mu R_\nu(x)
 \left(\rho(b/a)\frac{1-a x}{1-(q/t)a x}+
       \rho(a/b)\frac{1-b x}{1-(q/t)b x}\right),
 \quad
 \rho(y)=\frac{(y-q/t)(y-t)}{(1-q)(y^2-1)}.
 \tag{I}
$$
In particular $\rho(y)+\rho(1/y)=1$. When $a,b$ belong to distinct rows, both summands have the paired rank factor obtained by completing the indicated column.

Use $p_1^\perp$ for the adjoint of multiplication by $p_1$ in the Macdonald scalar product. Write $U_{\mu\sigma}$ for the coefficient of $P_\mu$ in $p_1 P_\sigma$, and $D_{\sigma\mu}$ for that of $P_\sigma$ in $p_1^\perp P_\mu$. If $b_\mu$ is the reciprocal squared norm, then $D_{\sigma\mu}=U_{\mu\sigma}b_\sigma/b_\mu$.

Take $\sigma$ with **one** odd column and bottom content $a$ in that column. Use $\sigma+b$ and $\sigma-z$ for adding a box of content $b$ or removing a box of content $z$. Put
$$
 k(y)=\frac{y-q}{(1-q)(y+1)}.
$$
The second identity is entirely at infinite rank.
$$
 \sum_{\substack{b\ {\rm addable}\\\text{to }\sigma}}
 U_{\sigma+b,\sigma}B_{\sigma+b}k(b/a)
 =
 \sum_{\substack{z\ {\rm removable}\\\text{from }\sigma}}
 D_{\sigma-z,\sigma}B_{\sigma-z}k(tz/a).
 \tag{II}
$$
The unweighted equality follows from Gaussian integration by parts. Dropping the restriction on the column parity in the weighted version is unwarranted.

## Ordered paths for the exterior square

For two successive additions with contents $a,b$, divide the exterior-square coefficient by the product of the two one-box coefficients along that order. The ratio is
$$
 g(b/a),\qquad
 g(y)=\frac{(y-q)(y-1)}{(y-q/t)(y-t)} .
$$
For distinct rows this follows by cancelling the common factors in [Rains and Warnaar (2.5.8)–(2.5.9)](https://arxiv.org/abs/1506.02755v3). For two added rows with upper row first, their mutual factor in the second one-box coefficient is $(y-q/t)(y-t)/((y-q)(y-1))$. It is absent from the two-box coefficient. With lower row first the same ratio follows by interchanging the two contents in the one-box factor before the upper row is increased. All interactions with a row receiving no box cancel. Two additions in one row have $y=q$, giving zero.

When both orders are possible, distribute the exterior coefficient between the ordered paths with weights $\rho(y),\rho(1/y)$. Use
$$
 \rho(y)g(y)=k(y),\qquad k(y)+k(1/y)=1.
$$
In one column only the upper box can come first. Then $y=1/t$ and $g(1/t)=k(1/t)$. In one row $k(q)=0$. Consequently the coefficient of $e_2$ is the sum of the ordered one-box products times $k(b/a)$, including these exceptional cases. The coefficient for $h_2=p_1^2-e_2$ uses $k(a/b)$.

## Collecting the same paired partition

Use the insertions $F_-, F_+$ of the [Cauchy expansion](../macdonald/README.md) at $u=1$, interpreted degree by degree. Powers of $u$ will be restored below. The coefficient of $P_\lambda$ in $F_-$ is $V_\lambda=b_\lambda C_\lambda$, zero off paired shapes. The coefficient in $F_+$ is $b_\lambda B_\lambda$.

Start with $\eta^2$ in $F_-$. Adding the box of content $a$ gives $\sigma$. Its unique paired completion $\lambda$ adds the box with content $c=a/t$. Since
$$
 p_1^\perp F_-=\frac{1-q}{1-t}\partial_{p_1}F_-=p_1 F_- ,
 \qquad V_{\eta^2}U_{\sigma,\eta^2}=V_\lambda D_{\sigma\lambda},
$$
the initial step can equally be read downwards from $\lambda$. The last equality compares the coefficient of $P_\sigma$, using uniqueness of both paired neighbours.

Integrate $e_2 F_-$ at finite orthogonal rank. If both additions complete one pair, use the paired theorem. Otherwise use (I) and assign the term with $\rho(b/a)$ to the completion of the first box. This is exactly the splitting just proved. For $\lambda=\nu^2$ the total assigned to $R_\nu(x)$ is
$$
 V_\lambda
 \sum_{\substack{\sigma\ {\rm obtained}\\{\rm by\ removing\ one\ box\ from}\ \lambda}}
 D_{\sigma\lambda}
 \sum_{\substack{b\ {\rm addable}\\\text{to }\sigma}}
 U_{\sigma+b,\sigma}B_{\sigma+b} k(b/a).
$$
Use (II). The inner sum is now the sum over second removals of content $z$ with weight $k(z/c)$. Reversing the paths adds $z$ then $c$, so this is precisely the rule for $h_2$. The resulting expression is
$$
 V_\lambda E_{-,\infty}\big[h_2^\perp P_\lambda\big]
 = C_\lambda [P_\lambda]\big(h_2 F_+\big).
$$
Here $[P_\lambda]$ means coefficient in the Macdonald basis and the last equality uses the scalar product. Multiplication by $R_\nu(x)$ gives the symplectic finite contribution. Unpaired shapes integrate to zero there. At size $|\lambda|=2m$ both sides carry $u^{m-1}$. This proves the comparison degree by degree wherever (I) and (II) are established, including the vacuum normalization.
