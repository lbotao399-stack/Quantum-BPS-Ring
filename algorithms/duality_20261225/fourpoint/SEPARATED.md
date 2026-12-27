# A separated four-point function at charge one

[Action and assumptions](SATURATION.md) · [Projection on the sphere](operators/PAIRS.md) · [Logarithm](LOG.md) · [Checks](saturation/README.md)

Let $X=\Phi^{12}$, $\bar X=\Phi^{34}$. Use $e_{2j}(X)$ for the degree $2j$ coefficient of $\det(1+tX)$ in the defining representation. Take positive integers $p_i$ with
$$
 p_1+p_3=p_2+p_4=p+1,\qquad 1\le p\le r,\qquad d=r-p .
$$
Use $X$ at sites 1 and 3 and $\bar X$ at 2 and 4. Strip $e^{2\pi i\tau}$ and divide out one factor $g^2/(8\pi^2)$ per free propagator, so that each scalar component in a trace-orthonormal basis pairs with its conjugate as $1/x^2$.

At the first possible weak order the correlator of the four $e_{2p_i}$ is
$$
 \begin{aligned}
 &\frac{4(2p-1)!}{2^{2p+2}\pi^2}
 \frac{(2r+1)!}{(2p+1)!\,d!}
 \left(\frac{g^2}{64\pi^2}\right)^d
 \left(\prod_{i=1}^4 2p_i(2p_i+1)\right)
 (x_{13}^2 x_{24}^2)^2\\
 &\hspace{12mm}\times
 \int_{\mathbb R^4\times\mathbb R_+}
 \frac{d^4x_0\,d\rho}{\rho^5}
 \prod_{i=1}^4
 \left(\frac{\rho}{\rho^2+|x_i-x_0|^2}\right)^{2p_i+2}.
 \end{aligned}                                                     \tag{2}
$$
Here $x_{ij}=x_i-x_j$. The integral is positive for distinct Euclidean points. It converges at the boundary because each exponent is smaller than the sum of the other three and the total is greater than four. Inversion also controls infinity. No collision subtraction enters (2).

## Geometry of the measure

Use the flat quaternionic ADHM measure at $k=1$. In the independent real coordinates $x_0,w\in\mathbb H\times\mathbb H^r$ the induced metric is $8\pi^2|dx_0|^2+16\pi^2|dw|^2$. This follows from [(2.66)–(2.68)](https://arxiv.org/abs/hep-th/0206063) since the two columns of $w$ have equal squared norm $\rho^2$. Each of the four fermion measures has the inverse Pfaffian of half the induced symplectic form. The translation block gives $2\pi^2$ and each quaternion in $w$ gives $4\pi^2$ by (4.37)–(4.38), (5.13)–(5.15) of the same reference. In geometric variables the bosonic Jacobian contributes $g^{-4r-4}$ and the fermionic one $g^{8r+8}$. Before the discrete quotient the numerical density is
$$
 \frac{(4\pi)^2(8\pi)^{2r}}
      {[(4\pi^2)^r\,2\pi^2]^4}=2^{-2r}\pi^{-6r-6}.
$$
The quotient by $O(1)$ gives one half the area $2\pi^{2r}/(2r-1)!$ of the unit sphere in $\mathbb R^{4r}$. Use normalized angular integration, suppressed on invariant expressions. Write the components of the fermion along this line as $\rho\bar\eta$ and the translation components as $\xi$, without absorbing a numerical factor into either. The eight complex Grassmann entries scaled by $\rho$ supply $\rho^{-8}$. The charge-one measure becomes
$$
 \frac{g^{4r+4}}{2^{2r}\pi^{4r+6}(2r-1)!}\,
 d^4x_0\,\rho^{4r-9}\,d\rho\,d^8\xi\,d^8\bar\eta\,d^{8r-8}\nu .
                                                                  \tag{3}
$$
There is a convention sensitivity here. If one identifies all independent real and Grassmann differentials literally, the constant $a_1 C_1''$ in [(3.3) of hep-th/9910118](https://arxiv.org/abs/hep-th/9910118) gives a factor four less before the discrete quotient. We use the metric and Pfaffian above throughout. The absolute localized coefficient below tests this choice.

## The scalar on the core

Write $f_i=(\rho^2+|x_i-x_0|^2)^{-1}$ and $\zeta_\alpha^A(x_i)=\xi_\alpha^A+(x_i-x_0)_{\alpha\dot\alpha}\bar\eta^{\dot\alpha A}$, with the quaternionic spacetime matrix of determinant $|x_i-x_0|^2$. The linear ADHM column projected onto the framed colour space has components
$$
 B_i^A=(\rho\sqrt{f_i}\,\zeta^A(x_i),\,\nu^A)
$$
up to a symplectic transformation at the point. Indeed the null two-plane for the embedded block is the normalized orthogonal complement of the column $(\rho\,1_2,x_i-x_0)$. Its contraction with the two fermion blocks gives the displayed combination, up to the common sign choice of the modes. The perpendicular colours are unchanged. Put $T_i^{AB}=(B_i^A)^t B_i^B$. In the [minimal scalar formula](SATURATION.md#computing-the-first-surviving-tree) use $B_i$ in place of $\nu$.

Write $(T_i)_{12}$ for the principal two by two submatrix on flavours 1 and 2. The Grassmann trace formula and the two by two characteristic equation give, for $u_i=f_i^2\det((T_i)_{12})/8$,
$$
 \operatorname{tr} X^{2j}=-2u_i^j,\qquad
 \det(1+t X)=\exp\left(-\sum_{j\ge1\ {\rm powers}}
             \frac{t^{2j}}{2j}\operatorname{tr}X^{2j}\right)
        =(1-t^2u_i)^{-1}.
$$
Higher powers vanish by Grassmann degree. In particular $e_{2j}(X)=u_i^j$. On any homogeneous product of defining traces at this site of degree $2p_i$ the substitution is to replace **each trace** by $-2$ and multiply by $u_i^{p_i}$. The conjugate uses flavours 3 and 4. This is the same linear functional as in [the one-column sphere projection](operators/PAIRS.md#exact-first-weak-order-in-the-symplectic-theory).

There are only four available exact-mode combinations per polarized insertion. All four at each site are necessary. For a symmetric two by two matrix $H$ and two two-component Grassmann columns $\zeta$, taking their top coefficient gives
$$
 [\zeta^4]\det(H+s\,T_\zeta)^j
       =2j(2j+1)s^2(\det H)^{j-1}.
$$
Indeed for $H=1$ the quadratic contribution is $6j+4j(j-1)$. Congruence gives the general case. Here $s=\rho^2 f_i$. For each shared flavour the product of the two two-component forms integrates to the determinant of the difference of the two spacetime matrices. This gives the distance factor in (2).

For general null polarizations use a decomposable flavour two-form at each site. Restrict $T_\nu$ to its two chosen flavour combinations in the same formula. The sixteen $\zeta$ forms now give the determinant of their coefficients in $(\xi,\bar\eta)$. On the Schur plane one linear combination at each site is the doublet $(1,\bar z_i)$ in a common flavour two-plane, with the spacetime matrix diagonal in $z_i,\bar z_i$. For the second spin component the four rows then depend on $1,\bar z_i,\bar z_i^2$ only. The determinant vanishes. A generic choice gives a nonzero determinant.

## The remaining modes

For a symmetric source $H$ on four flavours write $\partial_H$ for the symmetric matrix of derivatives, with off-diagonal entries half the derivative in the independent entry. Pairing successive symplectic components gives
$$
 \int d^{8r-8}\nu\,
   \exp(\tfrac12\operatorname{tr} H T_\nu)=(\det H)^{r-1}.
$$
In particular any remaining polynomial is evaluated by $T_\nu\mapsto 2\partial_H$ at zero after differentiation. On the prescribed polarizations the four insertions leave each of the two complementary principal determinants to power $p-1$. The missing $8d$ modes come from expanding $e^{-S_8}$, inserting $(\det T_\nu)^d$.

For clarity the symmetric determinant identity in size $m$ is
$$
 \det(2\partial_H)(\det H)^j
   =\left(\prod_{i=0}^{m-1}(2j+i)\right)(\det H)^{j-1}.
$$
Congruence reduces this to the identity matrix. For a check on the constant take $j=-k/2$ with $k\ge m$ an integer and use the Gaussian integral over $k$ independent standard real vectors. The derivative brings down $(-1)^m$ times the determinant of their sample Gram matrix in $m$ coordinates. Orthogonalizing its $m$ rows gives the product $k(k-1)\cdots(k-m+1)$ of the expected squared residual lengths. Polynomial continuation at the identity proves the assertion.

Apply the identity first in size four, then in the two complementary blocks at block-diagonal $H$. The mode integral is
$$
 \begin{aligned}
 \int d^{8r-8}\nu\ (\det T_\nu)^d
       \left(\det((T_\nu)_{12})\det((T_\nu)_{34})\right)^{p-1}
 &=((2p-1)!)^2\prod_{j=p}^{r-1}(2j)(2j+1)(2j+2)(2j+3)\\
 &=\frac{(2p-1)!(2r-1)!(2r+1)!}{(2p+1)!}.
 \end{aligned}                                                    \tag{4}
$$
Multiplying (3), (4), $(\pi^2/(16g^2\rho^4))^d/d!$, the four exact-mode factors and $(\pi^2/g^2)^{2p+2}$ from the normalized scalar pairs gives (2). In particular the net power $4r-9-4d+16=4p+7$ is exactly the one required by the spacetime integral.

## The absolute integrated coefficient

Set $(p_1,p_2,p_3,p_4)=(1,1,p,p)$. The squared free norm of $e_{2p}$ is
$$
 R=\frac{(2r+1)!}{4^p(2d+1)!}.
$$
For instance the alternating Gaussian polynomial has odd occupations $1,3,\ldots,2r-1$. The column replaces $2d+1$ by $2r+1$. Equivalently in the holomorphic free norm restrict to the Cartan by the Weyl alternating inner product. Each eigenvalue variable has squared norm $1/2$ in the defining trace convention, giving the stated factorial ratio. [Direct Wick checks](saturation/bulk.py) use the independent symmetric entries.

Use the Ward and integration conventions [(2.10)–(2.14) of Paul, Perlmutter and Raj](https://arxiv.org/abs/2209.06639) with external quadratic $e_2=-\operatorname{tr} X^2/2$. In the frame $x_1=x,x_2=e,x_3=\infty,x_4=0$, $e^2=1$, the R cross-ratios are $(0,1)$ and the Ward factor is one. The prefactor from the external propagators cancels the denominator of the integration kernel. The normalized second mass response is $-2/(\pi^2 R)$ times the integral of the separated correction over $d^4x$.

Let $n=2p+2$. Integrating the first kernel gives $\pi^2/6$. The integral of the remaining spacetime part, including this factor, is
$$
 \frac{\pi^2}{6}
 \int\frac{d^4x_0\,d\rho\,\rho^{2n-1}}
 {(\rho^2+|x_0-e|^2)^4(\rho^2+|x_0|^2)^n}
 =\frac{\pi^4}{72}\int_0^1 t(1-t)^{n-3}dt
 =\frac{\pi^4}{72(n-2)(n-1)} .
$$
Combining denominators with parameter $t$, the centre integral supplies $\pi^2\Gamma(n+2)/(6\Gamma(n))$ including the parameter normalization. The scale integral gives $\Gamma(n)/(2\Gamma(n+2)[t(1-t)]^2)$. Substitution in (2) now yields
$$
 -\frac{(2d+1)!}{d!}\left(\frac{g^2}{64\pi^2}\right)^d .
$$
This equals the independent [charge-one pole calculation](operators/PAIRS.md). For the last characteristic coefficient it is exactly $-1$. For degree two multiply by $r(2r+1)/8$ to recover the convention of [the stress correlator](CLASSICAL.md).
