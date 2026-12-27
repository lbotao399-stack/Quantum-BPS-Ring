# The entire integrated matrix from two contact varieties

[Operator lattice](README.md) · [Geometric insertion](NASH.md) · [Smooth cone](../CONE.md) · [Test](CONTACT_TEST.md) · [Checks](contact.py) · [Results](contact.txt)

Let $Y=G/P_\theta$ be the projective orbit of the highest-root line. Use $h=c_1^T(\mathcal O_Y(1))/2$ in equivariant cohomology for the framing torus, and the contact hyperplane distribution $\mathcal D\subset TY$, the kernel of the quotient to $\mathcal O_Y(1)$. For a homogeneous invariant polynomial $f$, restrict to the Levi of $P_\theta$ and scale the direction of $\theta^\vee$ by $z$ before applying $f$. Write $f_z$ for the resulting equivariant characteristic class. It is well defined because the Levi Weyl group fixes this direction. If $x_i$ are the equivariant Chern roots of $\mathcal D$, the output polynomial in the Cartan is
$$
           \int_Y zh\, f_z\prod_{i\ {\rm contact\ roots}}
                       (x_i+(z-1)h).                             \tag{20}
$$
Take its coefficients of $z^{2j+1}$. Pair them with the opposite polynomial in the top alternating Gaussian degree as in [the normal projection](README.md#orthogonal-projection-in-one-root-direction). This gives the long-root matrix of weights before subtracting the vacuum. For short roots use the dual contact variety and identify the Euclidean Cartans. In simply laced types there is only one orbit.

To prove this, evaluate at a signed long root $\alpha$ with Cartan value $a=\alpha(u)$. The hyperplane class is $-a$. The contact weights are $-\beta(u)$ for $\beta\cdot\alpha^\vee=1$ by the root grading. Write $R_\alpha(z)u=u+(z-1)a\alpha^\vee/2$. Localization of (20) at the root gives
$$
 \frac z2 f(R_\alpha(z)u)
     \prod_{\beta\cdot\alpha^\vee=1}
       \frac{\beta(u)+(z-1)a/2}{\beta(u)} .
$$
Pairing opposite roots gives precisely the rescaling of the discriminant times the rescaled polynomial. Thus (20) holds before taking any scalar product. The class $f_z$ matters even when $f$ spans a one-dimensional sector. Replacing it by $f(u)$ would give zero connected answer on every polynomial. The vacuum formula $f=1$ agrees with [the Chern number differences](../CONE.md#proof-for-all-levels). The [residue theorem](NASH.md) supplies the all-charge interpretation. The integral (20) itself is a finite identity of characteristic classes.

## The first odd exceptional invariant

In $E_6$ take $f$ to be the fifth power sum in the 27. The invariant degrees are $2,5,6,8,9,12$. There is only one degree-five line and no lower odd invariant. The output in (20) is therefore determined by division by $f(u)$ at any regular point off its zero locus, without a Gaussian integral. The normalized connected first harmonic has power-zero coefficient
$$
                    -\frac{2720853}{4194304}.
$$
Indeed only the first odd level enters at power zero. All [twelve weights](contact.txt) are obtained by the following two methods.

1. Generate the minuscule orbit in simple coordinates from the outer fundamental weight. Compute (20) at two Cartan points, interpolate in the odd powers and check at extra arguments.
2. In a second Cartesian model with $D_5$ roots on the first five coordinates, write the sixth Cartan coordinate as $\sqrt3\,v$. The other roots evaluate to $(\sum_{i\ {\rm five\ axes}} s_i u_i+3v\prod_i s_i)/2$ for five signs $s_i$. The 27 weights give
   $$
     f=(2v)^5+\sum_{\substack{i\ {\rm five\ axes}\\s=\pm1}}(s u_i-v)^5
       +\sum_{\substack{s_i=\pm1\\\prod_i s_i=-1}}
          \left(\frac{\sum_{i\ {\rm five\ axes}}s_i u_i+v}{2}\right)^5 .
   $$
   At $v=0$ this is $-60\prod_i u_i$. Directly rescale each of the 36 root directions in this polynomial and the full discriminant. The independently computed polynomial agrees at three points in more arguments than its degree in the rescaling parameter.

## Oriented orthogonal insertions

In $D_r$ the product of the Pfaffian and the alternating Gaussian polynomial is the $B_r$ discriminant. The long roots of $B_r$ are exactly the roots of $D_r$. Consequently the normalized connected weights for two Pfaffians are the long weights of $B_r$ minus the vacuum weights of $D_r$. This applies to polynomials on the squared eigenvalues multiplying either Pfaffian as well, retaining the original $D_r$ vacuum subtraction. Cross terms with one even and one odd external polynomial vanish by a single coordinate sign. See [the direct contour calculation](PFAFFIAN.md) for the additional term that can occur before fixing an insertion convention.

Two independent symmetries check this identification. For $D_3=A_3$ take the four weights $(s u_1+t u_2+st u_3)/2$, $s,t=\pm1$. Their cubic sum is $3u_1u_2u_3$. For $D_4$ a triality rotation sends the product of the four coordinates to
$$
 \frac{2\sum_{i\ {\rm axes}}u_i^4-(\sum_{i\ {\rm axes}}u_i^2)^2
               +8\prod_i u_i}{16}
$$
up to the overall choice of orientation. The other component of the triality doublet is thus an ordinary even trace polynomial. Direct rescaling on that polynomial gives the same full list of weights as (20) on the Pfaffian. In particular the first coefficients are $-19/16$ at three and $-153/128$ at four.
