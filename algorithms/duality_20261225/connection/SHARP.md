# An indispensable coefficient at order $2m-3$

[Upper bound](RIGIDITY.md) · [Degree prediction](FOREST_TEST.md) · [Split prediction](CLOSURE_TEST.md) · [One plane](PLANE.md) · [Checks](LAST_CHECKS.md)

Take the classical series $SU(N), SO(2r+1), Sp(r)=USp(2r), SO(2r)$ in the ordered $\mathcal N=4$ theory. Use $X,Y,Z$ for the three scalar flavours of the odd field $C$. Start with the defining trace of $X^{2m-2}$ translated once in the third **odd** direction, and the defining trace of $Y^{2m-2}$. Multiply these, then multiply successively on the right by $m-2$ copies of the defining quadratic in $Z$ translated in the first and second odd directions. Translations act on the entire trace. These are [closed single gravitons](../contour/ORDERED.md#why-cycles-disappear).

For every $m\ge2$ let $n=2m-3$. Write $P_k$ for the coefficient of $\hbar^k$ in this left-associated product and $Q_k$ for the corresponding coefficient of the ordered charge. Then
$$
 P_k=0\quad(k>n),\qquad
 Q_0P_n=-\sum_{\substack{1\le k\le n\\\text{charge orders}}}Q_kP_{n-k}\ne0
$$
for sufficiently large rank. For instance $N\ge\max(3,m)$ or $r\ge\max(3,m)$ suffices. The first equality is [the general bound](RIGIDITY.md). The identity is closure at order $n$. The nonvanishing below is on the relative cochains, so it also proves $P_n\ne0$. It shows that the sum of the lower terms fails the charge equation at order $n$. The obstruction to **solving** that equation vanishes, with the displayed solution.

## One contracted graph

The top graph uses only triangles with two original trace slots each. The first multiplication takes at most one triangle. Each new quadratic can supply at most two. Attainment requires one and then two at every step, so no previous quadratic has a spare slot. Two attachments to the same base would repeat an edge. Thus there is one base edge and each additional trace connects to both bases.

There are $2n$ distinguished slot derivatives and $n$ common translations on $3n$ odd differences after the cubic integrations. All must enter those differences. The uncontracted slots are $m-1$ copies each of $X,Y$. Every cubic survivor has zero flavours and at least one dot. The base edge between the first two flavours needs the third translation. The edges from a new quadratic to $X,Y$ need its second and first translations respectively. The first trace has no translations left for these latter edges. Equivalently the determinant in [the exterior calculation](RIGIDITY.md#the-surviving-exterior-factor-is-a-rigidity-determinant) on the translation columns is triangular with unit diagonal up to signs.

The slot assignments add. In each trace the differentiated fields are even. Permuting the distinguished slots in the polarized trace gives the symmetric derivative tensor. In the odd displacement description a permutation of slots changes the determinant by the same sign as permuting the original odd fields. Interchanging the two cubic labels exchanges two blocks of three odd differences and also the two odd survivors. The two signs again cancel, and the interaction factorial removes label repetitions. This leaves a common nonzero factor for the trace derivatives, orientation, supplied cubic vertices and edge weights. We display separately the momentum and colour factors of this coefficient. No change to $\hbar$, the field dictionary, the trace or the invariant pairing is made.

## The nested currents

Use $z^+,z^-$ for the two holomorphic arguments. Test the surviving $X$ scalars by the same matrix times $\exp(p z^+/(m-1))$, so their total first momentum is $p$, and take $Y$ constant. Test the zeroth flavour coefficient of $C$ by $z^-\chi$ with $\chi$ an odd matrix. Only derivatives of this coefficient occur. Remove the common orientation of the dotted determinant evaluated with transverse survivor and longitudinal spectator. For this test each survivor must contribute one transverse derivative, already forced by its determinant.

Number the stages $2,\ldots,m$. At stage $j\ge3$ use $z_{Xj},z_{Yj}$ for the two simplex masses in [the binary current formula](BINARY.md#the-formula) and $z_{0j}=1-z_{Xj}-z_{Yj}$. These are integration variables. The normalized density is $6z_{0j}$ and the stages are independent. Write $L_j$ for the longitudinal momentum of the old spectators at that stage, including any slots contracted later. Each of the two old spokes contributes respectively $-z_{Xj} L_j,-z_{Yj} L_j$ to an earlier spectator momentum. Indeed for the orientation from cubic to trace, the argument of the exponential is $-y_e(x_{\rm start}-x_{\rm end}+z_e)$ in the [original kernel](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L3130-L3165). A derivative at the **end** inserts $+y_e$.

For $j\ge3$ both earlier bases are on the old side. At stage two only the first base is on the moving side. Therefore
$$
 L_j=p\prod_{\substack{k>j\\\text{later stages}}}z_{0k}\quad(j\ge3),
 \qquad
 L_2=p-\sum_{\substack{3\le j\le m\\\text{double stages}}}z_{Xj}L_j .
$$
This includes every derivative of an earlier product which lands on a slot subsequently contracted. Conditional on the $z_{0j}$ the mean of $z_{Xj}$ is $(1-z_{0j})/2$. The sum telescopes, giving
$$
 \mathbb E(L_2\mid (z_{0j})_j)=
 \frac p2\left(1+\prod_{\substack{3\le j\le m\\\text{double stages}}}z_{0j}\right),
 \qquad \mathbb E(z_{0j}^k)=\frac6{(k+2)(k+3)} .
$$
The current factorial is $1/2$ at the first stage and $1/6$ at every double stage. At $p=1$ the momentum coefficient is
$$
 \frac{\mathbb E\!\left[L_2
                   \prod_{j\ \mathrm{double}} L_j^2\right]}{2\cdot6^{m-2}}
 =\frac14\left(\frac1{(2m-3)!}+\frac2{(2m-2)!}\right)
 =\frac{m}{2(2m-2)!}.
$$
For the first four input counts this gives $1/2,1/16,1/360,1/16128$.

## Invariant colour

Use the same letters for the test matrices of the scalar fields. In the complexified Lie algebra take opposite long-root matrices $X,Y$ with $H=[X,Y]$. Write $E_{ij}$ for a defining matrix unit. In order take
$$
 X=E_{12}\quad(SU),\qquad X=E_{1,-1}\quad(Sp),\qquad
 X=E_{1,-2}-E_{2,-1}\quad(SO),
 \qquad Y=X^{\mathsf T}.
$$
For the signed series use paired isotropic basis labels $i,-i$, with one extra zero direction in odd dimension. Then $X^2=0$ and for every colour matrix $A$ in the Lie algebra
$$
 XAX=\frac{\operatorname{Tr}(XA)}{\operatorname{rank}X}X .
$$
This follows from rank one in the first two cases. In the orthogonal case the two-by-two restriction from the isotropic image to its dual is alternating, hence proportional to the specified alternating block. Taking traces on that block gives the factor $1/2$. The transpose has the same properties.

In a trace with $k=m-1$ uncontracted copies of $X$ and $k$ differentiated slots tested by $A_1,\ldots,A_k$, the only nonzero words alternate. The full symmetric derivative on the defining trace gives
$$
 \frac{2k!}{(\operatorname{rank}X)^{k-1}}
        \prod_{\substack{1\le i\le k\\\text{contracted slots}}}
             \operatorname{Tr}(XA_i) .
$$
There are two parities of the alternating positions. Thus the base supplies $X$ and $Y$ at the respective spokes, up to the nonzero trace and colour-form factors. The quadratic connects its two other spokes by the invariant pairing $\kappa$. The uncontracted colour expression with odd outputs in leg order is, up to those factors,
$$
 \kappa(H,\chi_0)
 \prod_{\substack{3\le j\le m\\\text{double stages}}}
   \kappa([\chi_{Xj},X],[\chi_{Yj},Y]).
$$
Here the subscripts indicate the base output and the two outputs in each stage. Assign every output the same odd matrix $\chi$. For the base select its $H$ coefficient. For each $k=3,\ldots,m$ take an independent pair of odd coefficients in the directions
$$
 U_k=E_{k1}\quad(SU),\qquad
 U_k=E_{k1}-E_{-1,-k}\quad(Sp,SO),\qquad V_k=U_k^{\mathsf T}.
$$
Only the $H$ colour can be paired with the base. At an additional stage $[V_k,X]=[U_k,Y]=0$, and
$\kappa([U_k,X],[V_l,Y])$ is diagonal and nonzero on the diagonal, as follows by matrix multiplication or pairing the opposite nonzero root brackets. Every full pair permutation has even sign. The coefficient on these $2m-3$ independent odd variables is therefore nonzero, including the factor $(m-2)!$. These are evaluations of genuine invariant traces for each group.

## The classical split is nonzero

Let $m\ge3$. Add $z^+\psi T$ to the tested zeroth flavour coefficient, with a new odd coordinate $\psi$. Choose $T$ diagonal, zero on indices one and two and one on indices $k\ge3$, with opposite entries on the negative partners and zero on the fixed line. In the unitary case subtract its mean times the identity. Then
$$
 [T,X]=[T,Y]=[T,H]=0,\quad [T,U_k]=U_k,\quad [T,V_k]=-V_k .
$$
Take the coefficient with $\psi$ first followed by the previous transverse coordinates. Use $Q_0 C=[C,C]/2$ and the induced scalar action by commutator with the zeroth flavour component, as in [the split convention](../../n4_d2_20261219/WARD.md#the-line-integral). In particular no undifferentiated ghost is being tested. Denote the weight of the colour in output leg $i$ on $T$ by $w_i$. On the nonzero colour assignments these are $0$ at the base and $1,-1$ on the two outputs of every double stage.

First split one of the output letters. The term with $\psi$ and one of the transverse coordinates gives $w_i z^+z^-$ on that leg, after moving $\psi$ to the front. The two Koszul signs for passing the preceding odd outputs cancel. A term with two transverse coordinates would leave $T$ as another ordinary output. It vanishes since $T$ commutes with both bases.

Here is the current calculation for the first kind of term. At each stage write $\lambda_i$ for the two-component momentum of output $i$. Before specializing any components, a determinant in leg $i$ uses a second argument linear in all spectator and survivor momenta. Its part proportional to $\lambda_i$ drops identically. The term $w_i z^+z^-$ is obtained by putting a longitudinal variation of size $w_i$ on the leg's momentum and taking its transverse derivative once. If the longitudinal variation is taken from the leg's own first determinant argument, no other factor can supply its transverse derivative. In fact at zero variation all other first arguments are transverse, so the other determinants only use longitudinal second arguments. Thus only the changes of the second arguments on **other** legs enter. Equivalently vary all second arguments together and omit each leg's own coefficient.

For a double stage $j$ its second argument is the total old momentum plus $a_{Xj}\lambda_{Xj}+a_{Yj}\lambda_{Yj}$, with independent uniform $a_{Xj},a_{Yj}$. The longitudinal changes from completed earlier pairs sum to zero. The new pair contributes $a_{Xj}-a_{Yj}$, of mean zero. Later pairs enter through the **sum** of the two spoke currents. This sum is the same weighted pair minus $(1-z_{0j})$ times the second argument at its stage. Hence recursively all changes of double-stage second arguments have mean zero conditional on the simplex masses. The two self-coefficients to be omitted have equal means, by interchange of the two legs, and opposite weights. In each variation the unvaried double-stage factors are $L_j$ and the unvaried base is $L_2$, independent of all $a$'s. These changes therefore integrate to zero.

For the base only the first spoke of each double stage enters. Its change has conditional mean $1/2$, from $a_{Xj}$, since the term proportional to $z_{Xj}$ multiplies a change with zero conditional mean. The base has weight zero. This leaves the net variation $(m-2)/2$ in the base factor.

It remains to consider splitting a scalar spectator. A rotation by $T$ is zero. A transverse rotation leaves $T$ as an ordinary output. It cannot occur at the base since both $X,Y$ commute with $T$. At another leg the rotation must act on that very leg's base colour to have a nonzero coefficient. Indeed all scalar momenta in a given base occur by their sum in the kernel. Differentiating this sum gives the same weight for each scalar slot. The simultaneous rotation of its trace tensor rotates each of its effective spoke colours by equivariance. This holds for the full tensor before selecting alternating words. If the test leg has colour $T$ in an $X$ spoke, the rotated bracket is
$$
 [T,[\chi,X]]=[[T,\chi],X] .
$$
The same identity holds for $Y$. Thus relative to the original colour the weight is $w_i$. The new transverse coordinate and $\psi$ exchange places, giving a minus sign. The determinant on the test leg now has longitudinal first argument and must take the transverse variation of the scalar spectator momentum. This gives the opposite orientation. The coefficients of **either** scalar momentum in that double stage's second argument are the same, namely the product of the later $z_{0k}$. The two contributions therefore cancel by their opposite colour weights. No third possibility for the split remains.

After removing the same nonzero colour, slot and determinant factors, the split coefficient at unit longitudinal momentum is
$$
 \frac{m-2}{4\cdot6^{m-2}}\,
 \mathbb E\!\left[\prod_{j\ \mathrm{double}}L_j^2\right]
 =\frac{m-2}{4(2m-3)!}.
$$
At $m=2$ use $T=H$ and also $\chi$ along $H$ with an independent odd coordinate. Only the first scalar is differentiated. Its two rotations give the same sign, by the change of determinant orientation and the exchange of the two odd variables. Both use $[H,X]=2X$. The split factor is $2$ after the triangle integral. This completes the proof in all four series.
