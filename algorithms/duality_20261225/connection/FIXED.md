# Arbitrarily high necessary product corrections at fixed colour

[Test](FIXED_TEST.md) · [Upper bound](RIGIDITY.md) · [Basic graph](SHARP.md) · [Every integer order](STAR.md) · [Independent verification](LAST_CHECKS.md)

Fix any one of $SU(N)$ for $N\ge3$ or $SO(2r+1),Sp(r)=USp(2r),SO(2r)$ for $r\ge3$ in the ordered relative $\mathcal N=4$ theory. At this **fixed** group both bounds for products of $m$ single gravitons are sharp at every $m\ge2$. In particular, for a suitable product with coefficient $P_n$ at the last possible order,
$$
 \begin{array}{c|c|c}
 \text{differentiated flavour directions}&n&\text{classical split}\\ \hline
 \text{three}&2m-3&Q_0P_n\ne0\\
 \text{two}&m-1&Q_0P_n\ne0
 \end{array}
$$
The [two-direction construction](STAR.md) alone gives **every positive order**. Both products survive in the state space even after division by the loop parameter. They are ordinary marked classes. The top term cancels a nonzero cochain in the charge equation with the specified lower coefficients held fixed. In particular this result is compatible with zero outgoing page differential on each product. It does not give a new quantum fortuitous generator or a lower bound for the order of a different representative of that class.

## Keeping only one pair of colours

For $m=2$ use [the original calculation](SHARP.md#the-classical-split-is-nonzero). Let $K=m-2\ge1$. Use the same two long traces of degree $2m-2$, first multiply them and now take $D=K(K-1)$ **ordinary** holomorphic minus derivatives of this product. Then multiply by the same $K$ quadratics as before. This is a linear combination of products of single gravitons by translation covariance. All have the same total charges. Nonzero split of the sum also implies nonzero split for at least one individual distribution of derivatives.

Use only $H,U_3,V_3,T$ of the [colour calculation](SHARP.md#invariant-colour). At the base test the odd zeroth flavour coefficient of $C$ along $H$ with minus derivative order one. At the remaining stages test with a single pair of colours $U_3,V_3$, using independent odd coordinates at minus degrees $1,\ldots,K$ on **each** colour. Thus the coefficient of degree $s$ has Taylor monomial $(z^-)^s/s!$ so taking $s$ ordinary derivatives returns that coordinate. Keep the same unit total first scalar momentum. The base uses the $H$ coordinate. The other outputs on the $X,Y$ spokes must use the $U_3,V_3$ coordinates respectively, by the nonzero brackets derived there. The antisymmetrization is now a pair of signed sums over the derivative degrees. Use the leg order of the assignment with both degree lists increasing.

Number just the double stages by $j=1,\ldots,K$ here. In the simplex notation of [the nested calculation](SHARP.md#the-nested-currents) put $b_j=z_{0j}$. These independent variables have density $6b_j(1-b_j)$. Define the tail products
$$
 Z_i=\prod_{\substack{j>i\\\text{double stages}}} b_j
 \quad(0\le i\le K),\qquad 0<Z_0<Z_1<\cdots<Z_K=1 .
$$
The longitudinal contribution at double stage $j$ is $Z_j^2$. The conditional mean of the base longitudinal factor is $(1+Z_0)/2$.

For the two leg types $\alpha=X,Y$ write $t_{\alpha j}$ for their transverse momentum variables. Write $d_{\alpha j}=1-a_{\alpha j}$, with all the leaf fractions $a_{\alpha j}$ independent uniform as in [the forest integral](BINARY.md#the-formula). The transverse base momentum can be dropped from the $D$ translation derivatives, since the base determinant already supplies its required degree one. Let $M_j$ be the transverse momentum of the whole product just after stage $j$, including all fields subsequently contracted. At $j=0$ it is the translated two-trace product. The old side receives the two old spoke currents, so
$$
 M_{j-1}=b_j\left(M_j-
       d_{Xj}t_{Xj}-d_{Yj}t_{Yj}\right).
$$
Indeed the new quadratic has no surviving spectator. The old injection equals $M_j-t_{Xj}-t_{Yj}$ and the sum of the spoke currents is the weighted pair of momenta minus $1-b_j$ times the common second argument of the two determinants. Iterating gives
$$
 M_0= Z_0 \sum_{\substack{\alpha=X,Y\\1\le j\le K\ \text{stages}}}
                (1-d_{\alpha j}/Z_j)t_{\alpha j}.
$$
Thus the extra insertion is $M_0^D$. This is where the derivatives on **later contracted** fields enter the answer.

## A positive integral

For each colour the determinants already supply one $t_{\alpha j}$ per stage. The remaining powers to extract are a permutation of $0,\ldots,K-1$. By multinomial expansion and antisymmetry the two factors in the coefficient are
$$
 \det\left[(1-d_{\alpha j}/Z_j)^{s-1}\right]_{1\le j,s\le K},
      \qquad \alpha=X,Y .
$$
There is also the common multinomial coefficient $D!/\prod_{s=1}^K((s-1)!)^2$ and $Z_0^D$. Subtract lower columns to replace each entry by $(-d_{\alpha j}/Z_j)^{s-1}$. Average each row independently. This gives the same determinant on each side, with a column factor $1/s$. The product is a square.

Define, for the two moment exponents $l=D,D+1$,
$$
 I(l)=\frac1{6^K}\mathbb E\!\left[
   Z_0^l
   \prod_{\substack{1\le j\le K\\\text{double stages}}}Z_j^2\
   \prod_{\substack{1\le i<j\le K\\\text{stage pairs}}}
                (Z_i^{-1}-Z_j^{-1})^2
                         \right].
$$
Both moments are strictly positive and finite. Before the expansion the coefficients $Z_0/Z_j$ are bounded by one. After expansion every monomial in the $b_j$ has nonnegative degree since the total negative degree from both determinants is $D$. Each moment is rational by integrating the monomials. The top momentum factor, in the [same orientation and with the same trace factors removed](SHARP.md#one-contracted-graph), is
$$
 \frac{D!}{\prod_{s=1}^K(s!)^2}\,\frac{I(D)+I(D+1)}4 .
$$

## The extra derivative terms in the split

Again insert the independent plus jet $\psi T$ and place its odd coordinate first. Relative to the original colour expression the variations with a transverse coordinate paired with this test colour have weights $+1,-1$ on the two legs of a double stage. This remains so at every transverse degree. A split on a scalar by $T$ vanishes, and splitting a ghost into two transverse coordinates leaves $T$ on another leg, giving zero. The remaining possibilities are the same as in [the undifferentiated split](SHARP.md#the-classical-split-is-nonzero). Here a change of transverse degree on one leg can be offset on another, so discarding those cross terms individually would be unjustified.

Interchange the two **entire** lists of transverse momenta, leaf fractions and degree assignments. This preserves the measure, the signed degree test, the double-stage kinematics and $M_0$. Keep the simplex masses fixed. In each double stage the old side involves the two spokes only through their sum. In particular the double-stage coefficients need only $b_j$, and the unvaried longitudinal base factor is independent of the leaf fractions and the degree assignments.

* In splitting a ghost, insertion of $z^+$ is differentiation in its longitudinal momentum. Vary all the longitudinal ghost momenta with their indicated opposite weights. All changes of the double-stage determinants are odd under the interchange, **including** terms where the varying leg supplies the longitudinal first argument and a different leg supplies the transverse derivative. Their integral is zero.
* If $T$ survives in a double stage, the transverse ghost must rotate that leg's own base colour. As before the colour weight changes sign under the interchange. The transverse momentum of that scalar base must now supply the entire missing derivative degree. The two scalar momenta enter the double stages and the translated prefix only by their sum. The base determinant uses no transverse scalar momentum, since its first argument is purely transverse. Thus the two surviving-test contributions cancel at all derivative degrees. The base itself cannot carry $T$.
* The only unsymmetrized variation is that of the **longitudinal base injection**. Its change at stage $j$ includes $a_{Xj}$ from the direct spoke current and minus $z_{Xj}$ times the change of the common second argument. The latter is odd under the interchange and drops out. There are no longitudinal derivatives in the translation insertion.

It remains to insert the sum of the $a_{Xj}$ in one determinant. In each permutation term of the determinant of $(-d_{Xj}/Z_j)^{s-1}$, weighting one row by $1-d_{Xj}$ changes its mean by a factor $1/(s+1)$ since
$$
 \frac{\int_0^1(1-d)d^{s-1}\,dd}{\int_0^1 d^{s-1}\,dd}=\frac1{s+1}.
$$
Each permutation uses every column once. The split momentum coefficient is therefore
$$
 \frac{D!}{\prod_{s=1}^K(s!)^2}\,\frac{I(D)}2
 \sum_{\substack{1\le s\le K\\\text{derivative degrees}}}\frac1{s+1}>0 .
$$
For $m=4$ the two factors are $1/16800$ and $1/13440$, respectively. The [forward calculation](fixed.py) expands the two displaced currents and the additional derivatives directly before the angular integrations.

## Nonzero ordinary restriction

At level zero in $\hbar$ use commuting diagonal scalar values along one Cartan direction of nonzero defining even power traces, for instance a single pair of opposite eigenvalues. In $C$ keep the odd two-flavour jet on flavours one and three, the even three-flavour jet and the three scalar values, all on that Cartan direction. The first translated power supplies the odd jet, the other long trace is an ordinary scalar power and each twice-translated quadratic gives twice the third scalar times the even three-flavour jet in the trace. The term with the full $D$ derivatives on the odd jet has nonzero coefficient. In fact each individual distribution between the two initial trace factors is seen on the diagonal, by using an independently differentiated second scalar for its prescribed derivatives.

The [corrected Cartan restriction](../../centralizer_20261222/RANK.md) is a regular chain map with this leading value and zero target differential. Hence this nonzero leading product cannot be a boundary even after Laurent extension. The same applies to any individual term chosen from the translation distribution with nonzero top split. The observable conclusion is about a **surviving** protected product whose given cochain completion needs a high order.
