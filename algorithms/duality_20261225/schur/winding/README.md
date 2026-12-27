# Every winding of one adjoint line at ranks three and four

[Question](../WINDING_TEST.md) · [Algebraic reduction](CURVE.md) · [Two insertions](HAAR.md) · [Verification](CHECKS.md)

Let $U$ be the gauge holonomy, $\chi_n(U)=\operatorname{Tr}_{\rm adj}U^n$ and $\langle\ \rangle$ the **unnormalized** flavoured Schur integral in four-dimensional $\mathcal N=4$ Yang–Mills. At ranks $r=3,4$,
$$
 \boxed{\displaystyle
 \langle\chi_n\rangle_{SO(2r+1)}
   =\langle\chi_n\rangle_{USp(2r)}
 \qquad(n\ge1).}
 \tag{1}
$$
Both surviving fugacities are independent. The proof below uses exact polynomial calculations. There is no cutoff on winding, Schur weight or flavour. These are two **electric** insertions. This test comes from the ordinary vacuum index, separately from the [electric versus magnetic line identity](../README.md). For $n>1$ the insertion is the power operation on the character. Taking $n$ copies of the character gives a different insertion.

## The direction away from Schur

Use the [full-index variables](../../giant/README.md) $t,u,v$ for scalars and $p,q$ for derivatives. On the Schur locus set $t=q$ and $p=uv$, so the surviving nome in this calculation is $p$. For $|u|,|v|<1$ define
$$
 A_n=\frac{(1-u^n)(1-v^n)}{1-p^n},\qquad
 H_n(x)=\frac{x^n}{1-x^n}.
$$
Fix $q,u,v$ and take the curve $(t,p)=(qe^\epsilon,uv e^\epsilon)$. This keeps the physical relation $tuv=pq$. The coefficient of $\chi_n/n$ in the logarithm of the insertion above Haar measure is
$$
 1-\frac{(1-q^n e^{n\epsilon})(1-u^n)(1-v^n)}
          {(1-p^n e^{n\epsilon})(1-q^n)} ,
 \qquad p=uv .
$$
Differentiation at zero gives $n A_n(H_n(q)-H_n(p))$. Consequently, if $\Delta$ takes the orthogonal value minus the symplectic value,
$$
 \left.\partial_\epsilon \Delta I\right|_{\epsilon=0}
 =\sum_{\substack{n\ge1\\\text{windings}}}
  A_n\big(H_n(q)-H_n(p)\big)\Delta\langle\chi_n\rangle .
 \tag{2}
$$
At $\epsilon=0$ the entire measure is independent of $q$. The coefficient of $q^k$ at $k>0$ in (2) is the sum of $A_n\Delta\langle\chi_n\rangle$ over divisors $n$ of $k$. Thus (2) vanishes identically if and only if (1) holds at every winding, by induction on $k$. The analytic interchanges hold on compact subdisks, since $|\chi_n|$ is bounded by the adjoint dimension on the group.

Together with the [all-rank vacuum theorem](../../macdonald/README.md), (1) proves that the balanced full-index difference at these two ranks has **a zero of order at least two** in $\epsilon$. In particular this derivative is not determined by knowing the Schur specialization alone. One can permute the three scalar weights or exchange the two derivative weights. The order of a zero in a fugacity does not measure a loop order in the supercharge.

## An elliptic integral with one Fourier mode

Use $\theta(Z;p)=(Z;p)_\infty(p/Z;p)_\infty$ with $(Z;p)_\infty=\prod_{j\ge0}(1-p^j Z)$. For an additive argument $x$ the opposite-root pair and Cartan factor per rank are
$$
 \frac{\theta(e^x;p)\theta(e^{-x};p)}
      {\theta(ue^x;p)\theta(ue^{-x};p)},\qquad
 C=\frac{(p;p)_\infty^2}{\theta(u;p)} .
$$
Write $P=\log p$ and $U_0=\tfrac12\log u$. Use the Weierstrass function $\wp$ with periods $2\pi\mathrm i,P$ and leading coefficient one at the double pole. Set
$$
 R(x)=\frac{1}{\wp(x)-\wp(2U_0)} .
$$
The pair above equals $-C^2 R(x)$. The quotient is elliptic without poles by the matching double zero at zero and simple poles at $\pm2U_0$. The leading coefficient at zero fixes the constant.

In the logarithmic torus coordinates $x_i$ the positive-root arguments are
$$
 \delta x_i,\qquad x_i+x_j,\quad x_i-x_j\quad (i<j),
 \qquad
 \delta=1\ \text{for }B_r,\quad \delta=2\ \text{for }C_r .
$$
Write $D_\delta$ for the product of $R$ over these $r^2$ arguments. Constant term means integration of each coordinate up its period $2\pi\mathrm i$, with measure $dx_i/(2\pi\mathrm i)$. Removing the $r$ zero weights and using signed permutations gives
$$
 \frac{2^r r!}{2r\, C^r(-C^2)^{r^2}}
 \big(\langle\chi_n\rangle-r\langle 1\rangle\big)
 =
 \operatorname{CT}D_\delta
 \left(e^{n\delta x_1}+(r-1)e^{n(x_1+x_2)}\right).
 \tag{3}
$$
The subtracted terms are equal by the vacuum theorem. It suffices to compare the two constant terms in (3).

## Reducing all windings to finitely many periods

Use the difference method of [Li and Pan, sections 3.1–3.5](https://arxiv.org/abs/2608.15878v3). We give the recursion, including the prescription used to treat coincident poles. For each term first integrate a variable $x_i$ with exponent $mn\ne0$. The other factors are still periodic under $x_i\mapsto x_i+P$. Translation to the inner circle therefore gives the residue sum in the annulus divided by $1-p^{mn}$. At this stage all factors except the exponential are divided derivatives or Laurent coefficients of $R$.

Every pole sets $x_i$ equal to a constant or to a constant plus one remaining variable with sign. Indeed the available linear parts start with single coordinates, doubled coordinates and signed pairs. This list is closed under substitution. Thus the sum of absolute values of the exponential coefficients after extracting $n$ never increases from its initial value of at most two. Clear $1-p^{2n}$ at **each** step. With $s=p^{n/2}$ the cleared multipliers for $m=1,2,-1,-2$ are respectively
$$
 1+s^2,\qquad 1,\qquad -s^2(1+s^2),\qquad -s^4 .
$$
Once the exponent has become zero, it stays zero. For these steps use
$$
 L(x)=\frac{d}{dx}\log\theta(e^x;p)-\frac12,\qquad
 L(x+P)=L(x)-1,\qquad L(-x)=-L(x).
$$
Let $T_i$ translate by $P$ in $x_i$. A product $f$ of the remaining factors is now a polynomial in $L$ at affine arguments with periodic coefficients. All its positive derivatives of $L$ are periodic. The following expression solves the period difference equation.
$$
 B=\sum_{\substack{j\ge0\\\text{finite differences}}}
     \binom{L(x_i)}{j+1}(T_i-1)^j f,\qquad
 (1-T_i)B=f .
 \tag{4}
$$
The sum terminates because each difference lowers the degree in undifferentiated $L$. Pascal's rule cancels consecutive terms. Use the residues of $B$, including its new poles at the period lattice, and multiply by $1-s^4$. Any later undifferentiated $L$ is treated in the same way. No periodicity after an unweighted integration has been assumed.

### Annuli and multiple poles

Start on the open chamber about $|u|=|p|^{1/100}$. Move the radii $|e^{x_i}|$ from one to $|p|^{3^{i-1}/(10000\cdot3^r)}$. No original matter pole crosses. For a linear coefficient $k=\pm1,\pm2$ in the variable being integrated, solve the affine equation at $\pm2U_0$ for $R$ or zero for $L$. Include both periods before dividing by $k$. There are $|k|^2$ representatives, each translated by whole multiples of $P$ to the open annulus between the two radii related by $p$. In particular **both signs and both period classes** occur at a doubled coordinate. The [period calculation](periods.py) checks integrality of the remaining slopes and half-period coordinates and strict separation from the contour at every step. Equal affine locations are included once. Distinct moving locations can be kept apart on the spectator contours by generic infinitesimal radius changes. Equivalently, one can take the residues at generic spectator values and extend their sum meromorphically. All actual intermediate pole families are checked against their own subsequent annuli. The finite list of strict inequalities persists on an open set.

At each location substitute $x_i=y+\zeta$. For a factor $f^{(j)}/j!$ whose argument becomes constant $z$ plus $k\zeta$, its term from the Laurent coefficient $[\zeta^d] f(z+\zeta)$ has multiplier
$$
 \binom dj k^{d-j}\zeta^{d-j}.
$$
This includes $d=-1$. A moving argument uses the same formula with $d\ge j$ and its divided derivative of order $d$. The exponential gives degrees $a\ge0$ with coefficient $m^a n^a/a!$. Take the coefficient of $\zeta^{-1}$ in the **whole** product. Thus coincident poles, zeros and derivatives contribute with their multiplicities.

After clearing $(1-p^{2n})^r$ each term is a constant independent of $n$ times
$$
 u^{an/2}p^{bn/2}(-1)^{hn}n^j,\qquad a,b\in\mathbb Z,\quad h=0,1 .
$$
The [curve calculation](CURVE.md) proves that every coefficient of the difference vanishes separately. This proves (1) throughout the original open chamber. Holomorphy of the Schur integrals for $|u|,|v|<1$ then gives the claimed domain and the formal series statement.
