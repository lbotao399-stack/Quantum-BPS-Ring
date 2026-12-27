# Giant gravitons for orthogonal and symplectic groups

[Question](../GIANT_TEST.md) · [Moments](MOMENTS.md) · [Length and parity](LENGTH.md) · [Group integrals](GROUPS.md) · [Balancing condition](BALANCE.md) · [Independent tests](CHECKS.md)

For the full $\mathcal N=4$ index we derive the single-sum orientifold expansions (78), (87), (91) and (93) of [Fujiwara, Imamura, Mori, Murayama and Yokoyama](https://arxiv.org/abs/2310.03332v3), as well as the inverse expansions (86) and (88). The orthogonal projection needs two different expectations to distinguish even from odd defining dimension. Dropping the second one loses the contribution of the disconnected component of the group on the giant gravitons.

## Integral and parameters

Use the scalar fugacities $t,u,v$ and the derivative fugacities $p,q$ of [Huang](https://arxiv.org/abs/2610.18452v1), with $tuv=pq$. They correspond respectively to $x,y,z$ and $q,p$ in the orientifold paper, up to exchanging derivative labels. Keep $0<|t|<1$ and expand in the other four together. Use $s=t^{-1}$. The parent letter at plethystic power $n$ is
$$
 f_n=1-(1-t^n)\frac{(1-u^n)(1-v^n)}{(1-p^n)(1-q^n)}
     =t^n+(1-t^n)g_n .
$$
For an element $U$ set $p_n=\operatorname{Tr}U^n$ in the defining representation. Use $\epsilon=+1$ for $Sp(N)=USp(2N)$ and $\epsilon=-1$ for $O(d)$. The adjoint character at $U^n$ is $(p_n^2+\epsilon p_{2n})/2$. The parent index $I_G$ is its plethystic exponential integrated with Haar probability. For $O(2N)$ write $I_{O(2N)}^{(-)}$ for the same integral with a determinant insertion. For $SO(2N+1)$ the integral equals that over $O(2N+1)$ since $-1$ acts trivially. In particular these are **unnormalized indices** with the ordinary vacuum included whenever the projection keeps it.

The theorem works for independent coefficients $g_n,\widehat g_n$ of order at least $n$ in a common expansion variable. Replace the exponent before integration by
$$
 \sum_{\substack{n\ge1\\\text{plethystic powers}}}
 \frac{t^n(p_n^2+\epsilon p_{2n})+
 (1-t^n)(g_n p_n^2+\epsilon\widehat g_n p_{2n})}{2n}.
 \tag{1}
$$
The physical parent has $\widehat g_n=g_n$. Define the transformed index $\widetilde I_G$ by using (1) with the substitutions
$$
 t\longmapsto s,\qquad
 1-g_n\longmapsto R_n=\frac1{1-g_n},\qquad
 1-\widehat g_n\longmapsto \widehat R_n=\frac{1-\widehat g_n}{1-g_{2n}}.
 \tag{2}
$$
This is an involution. Integrate first for an independent base parameter of modulus less than one. Continue each coefficient as a rational function to $s=t^{-1}$. Inversion can move poles past the original compact contour.

For the physical parent these two ratios are
$$
 R_n=\frac{(1-p^n)(1-q^n)}{(1-u^n)(1-v^n)},\qquad
 \widehat R_n=\frac{(1+p^n)(1+q^n)}{(1+u^n)(1+v^n)}.
$$
Thus the transformed coefficients on the adjoint and the opposite tensor square are respectively
$$
 1-\frac{1-s^n}{2}(R_n+\widehat R_n),\qquad
 -\frac{1-s^n}{2}(R_n-\widehat R_n).
$$
These are precisely the two projections on the brane after $\sigma_x$, equations (67)–(70), (80)–(82) of the orientifold paper. The parity operation is applied to the letters before taking powers. This order produces the plus signs at **every** $n$.

## The single sums

Write $I_\infty$ for the stable index in (1). The [moment calculation](MOMENTS.md) gives the same $I_\infty$ at both signs. It has invertible constant term $1/(t^2;t^2)_\infty$ in the transverse variables. For all positive ranks,
$$
 \begin{aligned}
 \frac{I_{Sp(N)}}{I_\infty}
 &=\sum_{\substack{k\ge0\\\text{wrappings}}} t^{2Nk}\widetilde I_{Sp(k)},\\
 \frac{I_{O(2N)}}{I_\infty}
 &=\sum_{\substack{k\ge0\\\text{wrappings}}} t^{2Nk}\widetilde I_{O(2k)},\\
 \frac{I^{(-)}_{O(2N)}}{I_\infty}
 &=\sum_{\substack{k\ge0\\\text{wrappings}}} t^{(2k+1)N}\widetilde I_{O(2k+1)},\\
 \frac{I_{SO(2N+1)}}{I_\infty}
 &=\sum_{\substack{k\ge0\\\text{wrappings}}} t^{(2N+1)k}\widetilde I^{(-)}_{O(2k)} .
 \end{aligned}
 \tag{3}
$$
The empty even group integral, with or without determinant, is one. The two even-dimensional orthogonal equations add to the $SO(2N)$ formula (92). Applying the first two formulas to (2) with the new base inside the disk proves (88) and (86), by involutivity. This statement prescribes separate continuation for each direction. The formulas do not require simultaneous convergence of the two infinite sums in opposite chambers.

## The remaining duality test

For generic $0<|t|<1$ the following two statements are **equivalent**.
* The indices of $SO(2N+1)$ and $Sp(N)$ agree at every rank, or even at infinitely many distinct ranks.
* At each positive wrapping number $k$,
  $$
   \widetilde I^{(-)}_{O(2k)}=s^k\widetilde I_{Sp(k)}.
   \tag{4}
  $$

Indeed, at each fixed order the [length formula](LENGTH.md) gives entire functions of $\xi=t^{2N}$. A difference vanishing on infinitely many such points vanishes identically, since the points accumulate at zero. Comparing coefficients of $\xi^k$ gives (4). The converse follows from (3). Rationality then removes generic parameter restrictions coefficient by coefficient. This proves the necessity as well as the sufficiency of (94) in the orientifold paper, with its factor written in the transformed variable.

At $k=1$ the [order-two lens beta integral](LENS.md) proves (4) with all fugacities independent subject only to balancing. Its two terms supply the two moving integrals. The beta evaluation supplies the disconnected orthogonal component. This fixes the linear coefficient at $\xi=0$ at every transverse degree.

The [flavour-refined Macdonald proof](../macdonald/README.md) gives (4) at **every** wrapping number for $v=p=0$ and independent $q,t,u$. On the further specialization $q=tu$ this also follows from the [all-rank flavoured Schur theorem](https://arxiv.org/abs/2611.34487). There
$$
 R_n=\frac{1-(tu)^n}{1-u^n},\qquad
 \widehat R_n=\frac{1+(tu)^n}{1+u^n}.
$$
After continuation, $s$ and $u$ are independent. This gives a signed identity for determinant-odd operators on the orientifold versus all symplectic invariants, with an exact shift of $k$ scalar powers. The scalar Pfaffian has just this degree. No multiplication bijection by the Pfaffian or equality of unsigned degeneracies follows from the signed statement.

The proof of (3) uses neither duality nor balancing. With physical balancing, [the rank polynomial calculation](BALANCE.md) proves (4) through transverse degree 18. At independent unbalanced weights there is an obstruction at degree six. Nothing here distinguishes perturbative from nonperturbative lifts of individual states.
