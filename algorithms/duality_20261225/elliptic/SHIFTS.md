# Shifting a subset of columns

[Pair residue](FUSION.md) · [Stable average](STABLE.md)

We prove the rational identity needed for the stable Gaussian. Use $H,F_z,\Phi_z$ of [the pair calculation](FUSION.md). The lists $X,Y$ have even total length. In $X$ include $S_m=(1,q,\ldots,q^{m-1})$. All other entries of either list are free. The one-variable weights are
$$
\begin{array}{c|cc}
 &+&-\\ \hline
 L_X(a)&F_1(a)/(1-qa)&1-a\\
 L_Y(a)&1/(1-qa)&1/(1-qa/t^2).
\end{array}
$$
For a sign $s=+1,-1$ choose $k$ entries in the two lists together. Move each chosen entry $a$ to the other list, replacing it by $t^s a$. On the resulting lists evaluate $\Phi_1$ on the first, $\Phi_0$ on the second. Multiply the two values and apply the following weights, using the **original** lists.

* For each chosen $a$ in list $A$ use $L_A^s(a)$.
* For each chosen $a$ and unchosen $b$ in the same list use $H(b/a)$ at plus, $H(a/b)$ at minus.

Denote the sum by $U_k^s$, zero for $k<0$. We claim
$$
 \boxed{\displaystyle
 \Delta_k(X,Y)=t^k U_k^+
 -\sum_{i=0}^{\lfloor k/2\rfloor}
 t^i\frac{(t;q)_i}{(q;q)_i} U_{k-2i}^-=0,\qquad m\ge k,}
 \tag{3}
$$
where $(v;q)_i=\prod_{j=0}^{i-1}(1-vq^j)$. Put $\Delta_k=0$ for negative $k$. For $k=0$ the two terms coincide. Use induction first on $k$ and then on the number of free entries. This permits a longer string in the inner induction.

## The case without free entries

Both lists after shifting must have even size, so only even $k$ matters. The factor $H(q)=0$ requires a final segment of the string at plus and an initial segment at minus. At minus $L_X^-(1)=0$ forbids any choice. At plus write $h=m-k$. After multiplying over the $h$ unchosen entries the weight of $q^j$ for $h\le j<m$ is
$$
 L_X^+(q^j)\prod_{b=0}^{h-1}H(q^{b-j})
 =(1-rq^j)\frac{1-tq^{j-h}}{1-q^{j-h+1}},\qquad r=q/t.
$$
The ratio $t^k U_k^+/\Phi_1(S_m)$ is therefore
$$
 t^k(tq^h)^{-k/2}\frac{\Phi_1(S_h)\Phi_0(S_k)}{\Phi_1(S_{h+k})}
 \prod_{j=0}^{k-1}\frac{(1-rq^{h+j})(1-tq^j)}{1-q^{j+1}}.
$$
It starts at one. At fixed $h$, dividing by the value at $k-2$ and using [both evaluations (2)](FUSION.md#consecutive-powers) gives $t(1-tq^{k/2-1})/(1-q^{k/2})$. This proves (3) in the initial case.

## Poles involving both lists

First consider an entry $x$ of $X$ and $y$ of $Y$. A pole can only occur if one is chosen and the other is not. Use [the pair residue (1)](FUSION.md), writing $c=t(1-q)/(t-1)$. At $x=y$ the two choices cancel separately at each sign. In fact the factors from every other entry coincide by $H(t/u)=H(u)$, and the one-variable comparisons are
$$
 L_X^+(y)=L_Y^+(y)F_1(y),\qquad
 L_X^-(y)=L_Y^-(y)F_1(y/t).
$$
The residue factors in $x$ are $c/t,-c/t$ for the two plus terms and $-c,c$ for the two minus terms, in the order of choosing $x$ then $y$.

For the other pole write the high entry as $t^2a$ in list $A$ and the low one as $a$ in the opposite list $B$. Use $F_A=F_1$ for $A=X$, $F_A=F_0=1$ for $A=Y$, and analogously for $B$. Take the residue in the high entry. At plus the low entry moves, at minus the high entry moves. Both terms have common factor
$$
 c\prod_{u\in A\setminus\{t^2a\}}H(u/(ta))
  \prod_{u\in B\setminus\{a\}} H(u/a).
$$
The remaining scalars agree since
$$
 t L_B^+(a) F_A(ta)= t L_A^-(t^2a)F_B(a).
 \tag{4}
$$
The left $t$ comes from $t^k$, the right from the residue of the scaled entry. Thus the residue is a multiple of $\Delta_{k-1}$ with the pair deleted.

If the low entry is on the string, the next power kills the residue unless the low entry is the last power. Deleting that one leaves at least $k-1$ powers. If the high entry is on the string, the preceding power kills the residue by $H(t/q)=0$, and for the first power use $L_X^-(1)=0$. Hence all mixed poles disappear, including those at a fixed string entry.

At plus, choosing a free $x=1/q$ forces the entire string by $H(q)=0$ and would require $m+1$ choices. If $y=1/q$ at plus or $t^2/q$ at minus is chosen, it moves to $t/q$. The entry $1$ remains on the string in every contributing term, so $\Phi_1$ vanishes there. These arguments remove all one-variable poles. On same-list diagonals the only possible poles are simple from $H$, hence cancel by symmetry before fixing the string.

## Three entries in the same list

The remaining possible poles are simple at $x=ta$ in a single original list. If both are chosen or both unchosen this follows from (1). Otherwise the pole comes only from $H$ with the lower entry chosen at plus or the higher at minus. Clear the pair factors $(x-ta)(x-a/t)$ throughout that list.

At $a,ta$ the cleared expression vanishes if a third entry is $qa$ or $ta/q$. For all three in one output list this is (1). For the other terms put the third entry $b$ between the two ends in the ordered triple $(a,b,ta)$. Both $b/a$ and $ta/b$ are zeros of $H$. At plus a chosen entry forces the next, at minus it forces the preceding one. A separation of the ends then leaves no pole.

For three consecutive entries $a,ta,t^2a$ take the coefficient of the two successive poles, multiplying by $(x_2-tx_1)(x_3-tx_2)$ before evaluation. All three chosen or all three unchosen give zero by (1). The only other possibilities are
$$
\begin{array}{c|cc}
 & \text{new entry unchosen}&\text{new entry chosen}\\ \hline
 +&100&110\\
 -&001&011
\end{array}
$$
in increasing powers of $t$, where one means chosen. Replace the triple in $A$ by a single entry $ta$ in $B$. Put $h_t=\operatorname{Res}_{v=t}H(v)$. The common factor is
$$
 c a h_t H(t^2)
 \prod_{u\in A\setminus\{a,ta,t^2a\}}H(u/a) H(u/(ta)).
$$
Indeed for $100$ the two unchosen entries fuse, giving $cF_A(ta)$, and the lower pole supplies $a h_t$. For $110$ the two shifted entries fuse, giving $cF_B(ta)/t$, and the upper pole supplies $ta h_t$. The ratio of the remaining factors is $L_B^+(ta)$ by $L_A^+(ta)F_B(ta)=L_B^+(ta)F_A(ta)$. At minus the factors for $001$ are $c F_A(a),ta h_t$, and for $011$ they are $tc F_B(a),a h_t$. The ratio gives $L_B^-(ta)$. For a remaining entry of $B$ the only extra factor is its usual interaction with the new entry, by $H(t/v)=H(v)$. Finally
$$
 t L_A^+(a) F_A(ta)=t L_A^-(t^2a)F_A(a)
$$
by the table of weights. The result is a multiple of $\Delta_{k-1}$ on the new lists and vanishes for three free entries. We only use this case for free entries. The triples involving the string below use the preceding calculation with $q$.

## Removing the last poles

Take the residue of $\Delta_k$ at a free pair $x=ta$ in list $A$. It is regular at $a=0$. The terms with just one entry chosen contain a factor $a$ from the residue of $H$, and the two new entries are in distinct lists. For neither or both chosen all interactions with the remaining variables tend to one. The constant at zero is
$$
 c\big(\Delta_k+t\Delta_{k-2}\big)
$$
with the pair deleted, hence zero. For both chosen the scaling of the residue converts $t^k$ into $t^{k-1}$ at plus and gives $t$ at minus.

At infinity let $e=2$ for $A=X$ and $e=0$ for $A=Y$. After division by $a^e$ the residue tends to zero. Here are the factors multiplying $c\Delta_k$ and $ct\Delta_{k-2}$ before using induction.
$$
\begin{array}{c|cc}
 &\text{neither chosen}&\text{both chosen}\\ \hline
 X&q&1\\
 Y&1&t/q
\end{array}
$$
The entries follow from $F_A(a)$ and
$$
 L_A^s(a)L_A^s(ta)F_B(t^s a)
$$
respectively. When only one is chosen, multiply the factor $a$ from $H$ by one weight of degree $1$ or $-1$, respectively, and by the two output functions, one of which decays at least as $1/a$. This gives strictly smaller degree.

If $Y$ is nonempty clear all its pair factors. For $n=|Y|$ the polynomial has degree at most $2n-3$ in each free $Y$ variable by the one-variable decay, including the case of a chosen variable. If $n=1$ this already proves the claim. Otherwise set a pair to $a,ta$. For every remaining $Y$ variable $b$ the polynomial has the four factors corresponding to
$$
 b=qa,\quad ta/q,\quad a/t,\quad t^2a .
$$
After removing these the degree in $a$ is at most $2(2n-3)-4(n-2)=2$. The remaining pair factor is a nonzero constant times $a$. The residue at zero supplies a second zero, while the bound at infinity lowers the degree to at most one. Thus there is no such pole. Decay in one variable now proves (3).

It remains to treat $X$ alone, with $n$ free entries. For each free $x$ the string poles at $tq^j$ for $0\le j<m-1$ and $q^j/t$ for $1\le j<m$ are absent by the triples with $q$. The pole at $1/t$ is absent by $F_1(1/t)=0$ for two unchosen entries, $L_X^+(1/t)=L_X^-(1)=0$ for a mixed choice, and the bound on the number chosen for two chosen entries. Also $\Delta_k$ vanishes at $x=t/q$. If neither $1$ nor $x$ moves use $\Phi_1$. If $x$ alone moves use $L_X^+(t/q)=0$ or $H(t/q)=0$. If $1$ alone moves use $H(t/q)=0$ or $L_X^-(1)=0$. Both moving is impossible in a nonzero term.

Multiply by the free pair factors and by
$$
 \prod_{x\ {\rm free}}\frac{x-tq^{m-1}}{x-t/q}.
$$
This gives a polynomial of degree at most $2n-2$ in each variable, since each original term is bounded at infinity. It vanishes at each $x=q^m$ by extending the string and using the inner induction. At a free pair $a,ta$ remove the four factors per remaining free entry as above. The degree in $a$ is at most four. The bound at infinity reduces it to three. At zero it has a double zero and there are two further roots $q^m,q^m/t$. Hence all free pair poles disappear. In each single variable there can remain only the pole at $tq^{m-1}$. Boundedness and the two zeros $t/q,q^m$ finish the induction, also for $n=1$.
