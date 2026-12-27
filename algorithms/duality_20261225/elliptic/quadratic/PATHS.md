# The five four-box paths

[Statement and operators](README.md) · [Transport by residues](TRANSPORT.md) · [Vertical checks](CERTIFICATE.md#independent-calculations)

## Weights at the paired base

At a fixed order in $u$ pad the column heights to a common even width $d$, large enough for the [stable formula](../STABLE.md) and to leave at least five trailing zero columns throughout. For the paired base let the heights be $2k_i$. Use the list $X$ with entries $x_i=q^{d-i}t^{2k_i}$, and put
$$
 \begin{aligned}
 Z&=q^{d-1}T^2,\qquad R(x)=\frac{x-Z}{x-rZ},\qquad s_x=uR(x),\\
 H(v)&=\frac{(1-v/q)(1-rv)}{(1-v)(1-v/t)}=H(t/v),\qquad
 C(x)=\frac{1-x}{1-rx}.
 \end{aligned}
$$
Adding a complete vertical pair at $x$ multiplies the rank factor by $R(x)$. For a list $S$ of columns ending odd, write the final odd entries as $tS$. With the [determinant weights](../DET_TEST.md) $W(I,J)$, use
$$
 O(S)=\Phi_0(tS),\qquad
 O_T(S)=\Phi_0(tS)
 \frac{\displaystyle\sum_{\substack{I\sqcup J=S\\ |I|=|J|}}
              W(I,J)\prod_{y\in J}R(y)}
      {\displaystyle\sum_{\substack{I\sqcup J=S\\ |I|=|J|}}W(I,J)} .
$$
Cancel the common determinant sum before specialization. The selected half is $J$ because the unmatched contents are $q^{d-1}/y$ and [inversion exchanges the halves](../RANK.md#separating-the-new-columns). Use $\Phi(E)=\Phi_1(E)$ for the even entries. The empty values are one.

Let $W(X)$ denote the weight of the paired base in the common vacuum expansion, with $\Phi(X)$ omitted. In terms of $V$ and the string $S_d$ of [the stable calculation](../STABLE.md),
$$
 W(X)=u^{|\nu|}b_{\nu^2}C_{\nu^2}R_\nu(T^2)
       \frac{V(2k)}{\Phi(S_d)} .
$$
The two arguments in $W(I,J)$ above always denote a determinant splitting. Use the four single-column factors
$$
 \begin{array}{c|cc}
 \text{starting entry}&\text{up}&\text{down}\\ \hline
 x\ \text{even}& U(x)=\sqrt t(1-tx)(1-rx)/(1-qx)&D(x)=(1-x)/\sqrt t\\
 tx\ \text{odd}& U'(x)=\sqrt t/(1-qtx)&D'(x)=1/(\sqrt t(1-rx)).
 \end{array}
$$
The primes label steps out of odd heights. For $X'$ obtained from $X$ by replacing $x$ by $t^2x$,
$$
 W(X') D(t^2x)\prod_{i\in X\setminus x}H(t^2x/i)
 =W(X)s_x U(x)\prod_{i\in X\setminus x}H(i/x).
 \tag{3}
$$
This follows by taking the unique up and down paths to the same shape with one odd column in [the paired coefficient identity](../PIERI.md#collecting-the-same-paired-partition), multiplying by the common final $V$ and using [the gauged Pieri coefficients](../STABLE.md#reducing-to-the-shift-identity). Both single-box operators there acquire the same multiplier $c_1$ for the dual one-row polynomial $g_1=c_1p_1$.

For a subset $S$ of distinct visited columns set $E=X\setminus S$ and
$$
 \mu_S=W(X)\prod_{x\in S}
 \left[U(x)\prod_{i\in E}H(i/x)\right],
 \qquad
 S_E(w)=C(w)\prod_{i\in E}H(w/i).
 \tag{4}
$$
The notation $\mu_{a,y,z}$ uses the unordered set of the listed entries.

## Evaluating the operator on the moving columns

Write $F^\uparrow$ for the evaluation of $f_-$ and $F^\downarrow$ for that of $f_+^\perp$ given below. The subscript gives the multiplicities in order of the displayed arguments. Use the dual one-row functions determined by
$$
 \sum_{j\ge0} g_j z^j
 =\exp\left(\sum_{\substack{j\ge1\\\text{power sums}}}
 c_j p_j z^j/j\right).
$$
Here $g_j$ denotes a symmetric function throughout the path calculation. Express (1) in products of these functions using
$$
 \begin{aligned}
 c_1 p_1&=g_1,\qquad c_2p_2=2g_2-g_1^2,\\
 c_4p_4&=4g_4-4g_3g_1-2g_2^2+4g_2g_1^2-g_1^4.
 \end{aligned}
$$
For a column $a$ of multiplicity $l$ use the list
$$
 (a,ta,\ldots,t^{l-1}a)\quad\text{up},\qquad
 (a,a/t,\ldots,a/t^{l-1})\quad\text{down}.
$$
For each product assign the four entries to ordered groups of the indicated sizes. Within one column the group indices must strictly increase. For entries $v,w$ of **different** columns assigned to strictly earlier and later groups, respectively, multiply by $H(w/v)$ up or $H(v/w)$ down. Sum over assignments. Entries in a common group contribute no pair factor. This defines $F$ by linearity. Group order can be fixed in the expansion since the Pieri operators commute.

In the upward calculation the initial heights are the paired base. In the downward calculation the initial heights exceed the base by the following amounts.
$$
 \begin{array}{c|rrrrr}
 l&0&1&2&3&4\\\hline
 \text{initial excess}&0&2&2&2&4\\
 \text{final excess}&0&1&0&-1&0
 \end{array}
$$
Thus a descending triple starts **two** boxes above the base. For a single column of multiplicity four the starting entry differs by an extra $t^2$, immaterial to $F_4$ because it has no cross factors. A legal downward path determines a paired base. Indeed a negative base height would give a negative endpoint. An inversion by at least two would require final excesses $1,-1$ to hide it, and the two corresponding initial excesses are equal.

## Deriving the factors

After multiplying by the ratio of the final and initial $V$, the [Pieri formula](../STABLE.md#reducing-to-the-shift-identity) gives the one-column table above. At each group a moving entry interacts only with stationary entries of equal current parity. The factor for moving $a$ past stationary $b$ is $H(b/a)$ up and $H(a/b)$ down.

To split a simultaneous upward move into two steps, moving $a$ first, equal starting parities supply $H(b/a)$ at the first step. Unequal parities supply $H(ta/b)=H(b/a)$ at the second. For the downward split the factor is $H(a/b)$ by inversion. Thus dividing by the ordered cross factors defining $F$ leaves the same weight for either order or simultaneous motion.

Take the entire longer column first. For two moving columns $a,b$ of lengths $l\ge k$ the residual upward interaction is
$$
 \frac{\displaystyle
 \prod_{\substack{0\le i<l\\ i\ {\rm even}}} H(b/(t^i a))
 \prod_{\substack{0\le j<k\\ j\equiv l\pmod 2}}H(t^{l-j}a/b)}
 {\displaystyle\prod_{0\le i<l,\ 0\le j<k}H(t^{j-i}b/a)}.
$$
For lengths $(1,1),(2,1),(2,2),(3,1)$ these values are respectively
$$
 1,\quad 1,\quad \frac1{H(a/b)H(b/a)},\quad \frac1{H(t^2a/b)} .
$$
Downward motion inverts the ratios. For the simultaneous initial raising by two in all selected columns, the mutual factors in (3) multiply to one. The extra raising for length four has no other moving column. For the spectator factors use $H(t/v)=H(v)$ and
$$
 U(a)D'(a)=C(ta),\qquad U'(a)D(t^2a)=C(t^2a).
$$

## Contributions to the difference

Each row below is multiplied by $\mu_S\Phi(E)$ unless a replacement for $\Phi(E)$ is shown. Sum over distinct columns with equal multiplicities unordered. The downward column already includes the subtraction in (2). Define $M(a,b)=H(a/b)H(b/a)$.

For $1111$ the coefficient is
$$
 F^\uparrow_{1111}(S)O_T(S)
 -u^2\left(\prod_{x\in S}R(x)\right)F^\downarrow_{1111}(S)O(S).
 \tag{5}
$$
For $211$ with $S=\{a,y,z\}$ the two terms, **replacing** the factor $\Phi(E)$, are
$$
 \begin{aligned}
 &U'(a)G_+(a)\Phi(E,t^2a)-D'(a)G_-(a)\Phi(E,a),\\
 G_+(a)&=R(a)F^\uparrow_{211}(a,y,z) O_T(y,z),\\
 G_-(a)&=uR(a)R(y)R(z)F^\downarrow_{211}(a,y,z) O(y,z).
 \end{aligned}
 \tag{6}
$$
The arguments $y,z$ remain implicit in $G_\pm$. For $31$ on $a,b$ the coefficient is
$$
 \begin{aligned}
 &t S_E(t^3a)J_+(a,b)-t^{-1}S_E(a)J_-(a,b),\\
 J_+(a,b)&=\frac{R(a)F^\uparrow_{31}(a,b)O_T(t^2a,b)}{H(t^2a/b)},\\
 J_-(a,b)&=\frac{R(a)R(b)F^\downarrow_{31}(a,b)O(a/t^2,b)}{H(t^2b/a)} .
 \end{aligned}
 \tag{7}
$$
For $22$ on $a,b$ the coefficient, again **replacing** $\Phi(E)$, is
$$
 \frac{R(a)R(b)}{M(a,b)}
 \left[
 U'(a)U'(b) F^\uparrow_{22}(a,b)\Phi(E,t^2a,t^2b)
 -D'(a)D'(b) F^\downarrow_{22}(a,b)\Phi(E,a,b)
 \right].
 \tag{8}
$$
For $4$ on $a$ replace $\Phi(E)$ by the full expression
$$
 \begin{aligned}
 R(a)R(t^2a)\Big[&
 F^\uparrow_4 U'(a)U(t^2a)U'(t^2a)
 \prod_{i\in E}H(i/(t^2a))\Phi(E,t^4a)\\
 &- F^\downarrow_4 D'(a) S_E(t^3a)\Phi(E,a)\Big].
 \end{aligned}
 \tag{9}
$$
For example the powers of $u$ in (5)–(9) outside the operator and the paired base on the downward side are $2,1,0,0,0$. They equal the number of initially added pairs minus two.

## Changing the summation variables

Use (3) as a rational identity before specializing any zero of $H$. Here are details of the boundary prescription for the rest of the proof.

* Replace $q^{d-i}$ temporarily by independent offsets $z_i$. Extend $W$ by (3) starting at $k=0$ to all integral heights $k_i$. Each pair $i<j$ contributes a factor of the difference $l=k_i-k_j$, normalized to one at zero, whose successive ratio is
$$
 \frac{H((z_j/z_i)t^{-2l})}{H((z_i/z_j)t^{2l+2})}.
$$
  This and the single-column ratio $s_x U(x)/D(t^2x)$ give the path-independent extension. At the original offsets a negative adjacent difference has a factor $H(q)=0$ from the inverse step through $l=-1$. A negative last height has a factor $D(1)=0$. The remaining denominators are regular. On partitions this extension is the stated weight by (3).
* Make local changes of variables before evaluating at the original offsets. All expressions at the start are regular in their unsplit Pieri form, including forbidden paths. The first step creating an inversion gives $H(q)=0$, and removal at the bottom gives $D(1)=0$ or forces that removal. The apparent inverse factors of $H$ in (7) and (8) are removable in the indicated products with $F$. The [polynomial checks](CERTIFICATE.md) also check the possible poles in later expressions.
* A fixed coefficient involves only finitely many partitions and their bounded shifts. More explicitly each factor outside $W$ has a finite lower order at $u=0$ independent of the column heights. First restrict to the finite neighbourhood of the contributing partitions obtained by all partial changes of variables in the proof. Terms at an artificial outer boundary vanish on specialization by the preceding zeros. This uses no infinite sum over unrestricted integer heights at generic offsets.
* The residue identities requiring $1$ in an unselected list are applied **after** specializing. If that last column were selected in a set of at most four, one of its consecutive predecessors in the trailing string would be unselected. The intervening factor $H(q)$ in (4) kills the term. Thus every nonzero summand at such an application has the required entry. The [last summation](TERMINAL.md) uses the whole paired list, which always contains $1$ at the chosen padding.
