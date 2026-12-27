# A surviving product requiring order $n$ for every positive integer $n$

[Test](FIXED_TEST.md) · [Three directions](FIXED.md) · [The star graph](PLANE.md) · [Exact checks](LAST_CHECKS.md)

Fix any of the groups in [the fixed-colour result](FIXED.md). Use the trace of $X^{2n}$ and $n$ copies of the quadratic trace in $Y$, each translated once in the third odd direction. Before multiplying give the latter factors respectively $0,1,\ldots,n-1$ ordinary minus derivatives. Multiply on the right in the stated order. There are only two differentiated flavour directions. The coefficient of order $n$ on ordered cochains has a **nonzero classical split** and every higher coefficient vanishes.

At leading order the diagonal sees the product. For example, take the two commuting scalars constant in the same diagonal direction with one pair of opposite eigenvalues. On that direction retain independent minus derivatives of the two-flavour jet on flavours two and three. The undifferentiated odd factor and its $n-1$ derivatives have a nonzero exterior product. The leading term thus survives by [regular restriction](../../centralizer_20261222/RANK.md). This is why the new inputs carry different derivatives even though the quadratic colour polynomial is the same.

## The coefficient on one colour

Only the star of [the coplanar proof](PLANE.md) occurs at order $n$. In that proof take the **one-colour** test used at $n=1$, embedded by adding zero directions. Use the same first square-zero matrix $X$ on all $n$ first scalar spectators. The alternating trace argument applies to every $n$. Only the quadratic in $Y$ is used here, so a single root colour $U$ with
$$
 [T,Y]=0,\qquad [T,U]=U,\qquad \kappa([X,Y],U)\ne0
$$
suffices. Take the odd coordinate on $U$ at each minus degree $1,\ldots,n$, independently. Keep the same total first scalar momentum one in the plus direction. Use the earlier $b_i,Z_i$ for the triangle masses and their tail products. Let $d_i=1-a_i$ be the complementary uniform fraction of the new leg at each step, and $t_i$ its transverse momentum.

Let $M_j$ denote the transverse total momentum just after multiplication $j$, with $M_0$ the momentum on the first trace alone. It includes the currents on every field subsequently contracted. At zero final scalar transverse momenta the new triangle gives $M_{j-1}=b_j(M_j-d_jt_j)$ with $M_n$ the sum of the $t_i$. Introduce commuting test variables $c_1,\ldots,c_n$ and $c_0=c_{n+1}=0$. Put
$$
 W=\sum_{\substack{1\le j\le n\\\text{new inputs}}}c_j(M_j-M_{j-1}),
 \qquad
 R_i=\frac1{Z_i}\sum_{\substack{0\le h<i\\\text{prefixes}}}(c_h-c_{h+1})Z_h,
 \qquad u_i=d_i R_i .
$$
Thus $W$ is linear in the $t_i$. Its coefficients are one common term minus $u_i$. This follows immediately by solving the preceding recursion for $M_j/Z_j$. Each $R_i$ involves only $c_1,\ldots,c_i$, with last coefficient $-b_i$.

All determinants supply one transverse momentum on each ghost. Antisymmetrize the remaining powers $0,\ldots,n-1$ on the legs, as in [the two-colour proof](FIXED.md#a-positive-integral). Let $D=n(n-1)/2$. Extracting the coefficient of the monomial with powers $j-1$ on $c_j$ in $W^D$ implements the new input derivatives up to the multinomial factor. The same factor occurs from the antisymmetrized output and cancels. Subtracting the common term from the columns gives the determinant of $(-u_i)^{j-1}$.

For the selected monomial, $c_n^{n-1}$ can come only from the last row using the last power. Descending on $i$ forces the diagonal permutation throughout. The coefficient is the product of $(b_i d_i)^{i-1}$. Including the original $Z_i$ from every triangle, the momentum factor is
$$
 \frac1{2^n}\mathbb E\!
 \left[\prod_{\substack{1\le i\le n\\\text{stages}}}
       b_i^{2(i-1)} d_i^{i-1}\right]
 =\frac1{2^n(n!)^2}.
$$

## The split on all derivative assignments

Again test $\psi T$ at plus degree one. Write $C_{ij}$ for the coefficient of the transverse momentum of leg $j$ in the old injection at stage $i$, divided by $Z_i$. The [injection recursion](PLANE.md#the-split-including-the-surviving-test-colour) gives
$$
 C_{ij}=\begin{cases}
     1&j<i,\\
     1-1/Z_i&j=i,\\
     1-d_j/Z_j&j>i .
 \end{cases}
 \qquad C_i(t)=\sum_{\substack{1\le j\le n\\\text{legs}}} C_{ij}t_j .
$$
Remove the common product of $Z_i t_i$ and keep the input translation power $W^D$ until the end. The variations give
$$
 \left(-n^2 +\sum_{\substack{i,j\\\text{stage and leg}}} C_{ij}\right)W^D
 +\sum_{\substack{1\le i\le n\\\text{test legs}}}
        \frac{C_i(t)}{t_i}\left(W^D\big|_{d_i=1}-W^D\right).
 \tag{1}
$$
Here is the accounting.

* A first scalar rotating by $T$ gives $-n^2$ as in the original calculation. The extra input derivatives are all transverse.
* A split with the test colour on a ghost varies every longitudinal ghost momentum by one. In a determinant the variation of the second argument gives the row sum. Varying the first argument contributes $-C_i(t)/t_i$, retaining all cross terms.
* If the test colour survives in slot $i$, the transverse ghost must instead rotate the spectator of its $Y$ quadratic. The surviving longitudinal determinant reverses the sign, compensated by the odd exchange. In the momentum recursion replace the transverse momentum of the ghost by zero and add the same momentum to that quadratic spectator. Then $L_i$ stays unchanged. In the recursion for earlier prefix momenta the weight of this new spectator is one in place of $d_i$. This gives exactly the term with $d_i=1$. Rotations of any other slot are killed by $[T,Y]=0$. Two transverse colours have zero bracket.

The apparent divisions by $t_i$ in (1) are harmless. The last difference vanishes at $t_i=0$. Integrating the difference in the uniform variable $d_i$ is equivalent to integrating $d_i\partial_{d_i}W^D$ by parts, since $C_i(t)$ is independent of $d_i$. This derivative inserts $-u_i t_i D W^{D-1}$. The factor $t_i$ cancels the denominator. On the alternating polynomial $\Delta(u)=\det[(-u_i)^{j-1}]$, the common shift of all arguments acts by zero. In detail the first term of (1) has coefficient minus the sum of $(1+(j-1)d_j)/Z_j$. In the second term replace $D t_j W^{D-1}$ by minus the derivative with respect to $u_j$. The all-ones part of $C_{ij}$ cancels by common shift invariance. The resulting integrated expression acts on the determinant as
$$
 -\sum_{\substack{1\le j\le n\\\text{stages}}}\frac1{Z_j}
  \left[
    (1+(j-1)d_j)\Delta(u)+
    \left(u_j+d_j\sum_{\substack{i<j\\\text{earlier stages}}}u_i\right)
        \partial_{u_j}\Delta(u)
  \right].
$$
The terms $u_i\partial_{u_j}$ for $i<j$ cannot contribute. After all higher powers of $c_k$ with $k>j$ have selected their diagonal rows, the required power $j-1$ of $c_j$ is no longer attainable. The diagonal derivative gives the factor $j-1$. With the top integrand as weight the mean of $d_j$ is $j/(j+1)$ and the mean of $1/Z_j$ is the product of $2k/(2k-1)$ over $k>j$, independently. The final signed split momentum coefficient is
$$
 -\frac1{2^n(n!)^2}
   \sum_{\substack{1\le j\le n\\\text{stages}}}
      \frac{2j^2}{j+1}
        \prod_{\substack{j<k\le n\\\text{later stages}}}\frac{2k}{2k-1}<0 .
$$
For $n=1,2,3,4$ the values are $-1/2,-1/4,-31/960,-149/80640$. At every $n$ all colour and trace factors removed in this test are nonzero. The [direct calculation](fixed.py) separates the three terms before any determinant simplification.
