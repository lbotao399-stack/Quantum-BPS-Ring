# The weighted Pieri identity follows from the rank response

[Prediction](COMMUTATOR_TEST.md) · [One adjoint insertion](PIERI.md) · [Rank derivative](WRAPPING.md)

Use the stable odd orthogonal average $L$ with $L(P_\mu)=B_\mu$. Write
$$
 J(f)=\frac{[T^2] B_f(T)}{q/t-1},\qquad J_\mu=J(P_\mu).
$$
For every partition $\sigma$ of odd size, using [the one-box coefficients and contents](PIERI.md),
$$
 \boxed{\displaystyle
 \sum_{\substack{b\ {\rm addable}\\\text{to }\sigma}}
 U_{\sigma+b,\sigma}\big((1-q)J_{\sigma+b}+q b B_{\sigma+b}\big)
 =
 \sum_{\substack{z\ {\rm removable}\\\text{from }\sigma}}
 D_{\sigma-z,\sigma}\big((1-q)J_{\sigma-z}+t z B_{\sigma-z}\big).}
 \tag{3}
$$
This implies (II) whenever (I) holds on the adjacent shapes. It removes one of the two independent tests in the [reduction](PIERI.md).

## Macdonald operator

Put $s=1/t$. Use the Laurent coefficients $\eta_j=[w^j]\eta(w)$ of
$$
 \eta(w)f=
 \exp\left(\sum_{\substack{n\ge1\\\text{power sums}}}
 \frac{1-s^n}{n}w^n p_n\right)
 f\big[p_n+(q^n-1)w^{-n}\big].
$$
The constant coefficient on $P_\mu$ has eigenvalue
$$
 1+(q-1)(1-s)\sum_{(i,j)\in\mu} q^{j-1}t^{1-i}.
$$
Indeed on a finite alphabet of size $m$ take the residues at the reciprocal entries and infinity. The operator is $s^m$ times the identity plus $(1-s)t^{1-m}$ times the first type A Macdonald operator with eigenvalue $\sum_{i=1}^m t^{m-i}q^{\mu_i}$. This is the simultaneous inversion of the [operator used in the computation](COLUMNS.md#extracting-the-monic-polynomial).

Since $p_1^\perp=(1-q)\partial_{p_1}/(1-t)$, the commutators are
$$
 [\eta_0,p_1]=(q-1)\eta_1,\qquad
 [p_1^\perp,\eta_0]=s(q-1)\eta_{-1}.
$$
Taking differences of the eigenvalues gives
$$
 \begin{aligned}
 L(\eta_1 P_\sigma)&=(1-s)\sum_{b\ \mathrm{addable}}U_{\sigma+b,\sigma}\,bB_{\sigma+b},\\
 L(\eta_{-1} P_\sigma)&=(1-s)t\sum_{z\ \mathrm{removable}}D_{\sigma-z,\sigma}\,z B_{\sigma-z}.
 \end{aligned}
 \tag{4}
$$

## Integrating the two modes

Use $K(y)=(1-sqy)/(1-qy)$ and $G_f$ of [the first wrapping](WRAPPING.md). The stable Gaussian has variance $n(1-q^n)/(1-t^n)$ at mode $n$, zero odd means and mean $(1+q^n)/(1+t^n)$ at mode $2n$. Completing its square yields
$$
 L\big(\eta(\sqrt t\,y)f\big)=K(y^2)G_f(y,y^{-1}).
$$
Indeed the extra translation due to the exponential is $-(1-q^n)(y/\sqrt t)^n$. The sum of the mean and variance contributions to the logarithm of its expectation is
$$
 \sum_{\substack{n\ge1\\\text{Gaussian modes}}}
 \frac{(t^{n}-1)q^n}{t^n}\frac{y^{2n}}n
 =\log K(y^2).
$$

Apply (2) there to $(p_1-p_1^\perp)f$ for odd $f$. Without any translation the expectation is zero by integration by parts. The fixed pair $(1,-1)$ has vanishing first power sum so also drops out. The moving pair multiplies $G_f$ by $-(1-q)\sqrt s(y+y^{-1})$. Now
$$
 (1-q)(y+y^{-1})K(y^2)K(y^{-2})
 =(y-sq/y)K(y^2)+(y^{-1}-sqy)K(y^{-2}).
$$
Each term gives the same constant coefficient since $G_f$ is invariant under inversion. Hence
$$
 \begin{aligned}
 [T^2]B_{(p_1-p_1^\perp)f}(T)
 &=-\frac{(1+t)K(1)s}{1-s^2}
 L\big((\eta_{-1}-q\eta_1)f\big).
 \end{aligned}
$$
Substitute (4) and $K(1)=(1-q/t)/(1-q)$ to obtain (3).

## Specializing to one odd column

Let $a$ be the content of its bottom box. Let $S$ be the sum of the top contents of all vertical pairs, counted from the top of each column of $\sigma$. By (I) and the [paired theorem](../macdonald/ZEROS.md), writing
$$
 E(a,b)=b-\frac{(b-(q/t)a)(b-ta)}{(1-q)(a+b)},
$$
one has
$$
 J_{\sigma+b}=(S+E(a,b))B_{\sigma+b},\qquad
 J_{\sigma-z}=(S-tz+E(a,tz))B_{\sigma-z}.
$$
For the paired neighbours use $E(a,a/t)=a$ and $E(a,ta)=ta$. No division by any moment is needed.

The two multipliers in (3), apart from the common $(1-q)S$, evaluate the same function
$$
 (1-q)E(a,b)+q b
 =(1+t+q/t)a-\frac{(1+t)(1+q/t)a^2}{a+b}
$$
at $b$ and $tz$. This is affine with nonzero slope in $k(b/a)=(b-qa)/((1-q)(a+b))$. The constant part cancels by $L((p_1-p_1^\perp)P_\sigma)=0$. What remains is exactly (II).

## Independent check

[commutator.py](commutator.py) obtains both moments from the [Koornwinder equations](WARD.md), without using the wrapping formula or restricting the number of odd columns. It checks the cleared identity on all 112 partitions of odd size through eleven, including the 67 with more than one odd column. The [receipt](commutator.txt) records the distribution by odd columns and the SHA-256 digest of the reduced common values with the [integral-form scales](COLUMNS.md). Replay here with Python 3.13 and python-flint 0.9.0.

~~~sh
set -eo pipefail
python3 -B commutator.py 6 | diff -u commutator.txt -
~~~
