# The coefficient linear in the second scalar

[Proof without the degree cutoff](RESPONSE.md) · [Mixed expansion](README.md) · [Pieri reduction](PIERI.md) · [First wrapping](WRAPPING.md) · [Polynomial results](columns.txt)

With $p=tuv/q$ the coefficients of $u^i v$ and $uv^i$ agree at every rank for $0\le i\le10$. The derivative and the first scalar have unrestricted independent weights $q,t$. The [two identities](PIERI.md) are proved for this range by exact polynomial arithmetic. There is no assumption about the general elliptic transformation.

At $p=v=0$ the derivative at fixed $t,q,u$ along the balanced locus inserts the adjoint times $(1-t)(1-u)(1-tu/q)/(1-q)$. Indeed in the [letter coefficients](README.md#balancing-cancels-the-difference) only the first cycle contributes to the derivative. With the remaining Macdonald power $u^{m-1}$ the Pieri calculation needs even shapes of size $2m$ with zero or two odd columns, and shapes of size $2m-1$ with one. The outer polynomial in $u$ requires only these and earlier degrees. At $m\le11$ every shape required has first row at most $12$, since its odd columns have at least one box and all other columns have at least two.

## Two computations of the rank derivative

Write $T=t^N$ for rank $N$. In the following comparisons multiply both the constant and quadratic coefficients in $T$ of a defining monomial moment of size $d$ by
$$
 t^d\prod_{i=1}^{\lfloor d/2\rfloor}(1-t^{2i}).
$$
For odd sizes keep only the linear coefficient with this scale.

* [columns.py](columns.py) solves the [orthogonal residue equations](WARD.md) modulo $T^3$. Terms of odd size start at order one and can affect even sizes only through the linear part of the matrix. The program checks parity, strict triangularity off the diagonal, the nonzero constant diagonal and exact polynomial division. Through size 18 this uses 1,477 rows including the unit.
* [wrapping.py](wrapping.py) uses the [two components of the first wrapping](WRAPPING.md#direct-first-wrapping-with-a-polynomial-insertion) and the stable Gaussian. For each monomial in the variables of $F$, differentiate the exponential by total weight for the constant moment. For the derivative in $T^2$ multiply that same exponential by the indicated two Fourier averages. The odd rows are unnecessary. The code converts to the scale above before diagonalizing. There are 2,369 positive even rows through size 22.

These calculations share the monomial arithmetic, the eigenvector test and the two final identities. They obtain the rank derivative in different ways. Both retain $q,t$ as indeterminates.

## Extracting the monic polynomial

For the alphabet $X$ and power sums $p_j$ the degree-preserving part of the orthogonal residue operator at $T=0$ is
$$
 \operatorname{CT}_z\prod_{y\in X}\frac{1-tzy}{1-zy}
 \left(f[p_j+(q^{-j}-1)z^{-j}]-f[p_j]\right).
$$
Here $\operatorname{CT}$ denotes the Laurent constant term, and the substitution changes all power sums at once. In the zero residue of [the Ward formula](WARD.md#residues), moving any positive weight to $F(qz)/F(z)$ or using a nonconstant term in $h_B$ lowers the degree. This leaves the displayed operator. In the first program it is cleared by $(qt)^d$, in the second by $q^d$.

On a finite generic alphabet, the difference vanishes at infinity. Moving the coefficient contour past $z=1/y$ gives $1-t$ times the sum over letters $y$ with factors $\prod_{w\ne y}(y-tw)/(y-w)$, acting by replacement $y\mapsto q^{-1}y$ minus the identity. This is the type A Macdonald operator at $q^{-1},t^{-1}$ up to a scalar and subtraction of its vacuum. Its eigenvalue on $P_\lambda$ before clearing is
$$
 (1-t)\sum_{\substack{1\le i\le\ell(\lambda)\\\text{rows}}}
 t^{i-1}(q^{-\lambda_i}-1).
$$
The simultaneous inversion preserves the monic polynomials. The two programs check distinct eigenvalues and triangular elimination in the monomial basis. The leading coefficient used is
$$
 L_\lambda=\prod_{\square\in\lambda}(1-q^{\operatorname{arm}(\square)}
 t^{\operatorname{leg}(\square)+1}),
$$
where the arm and leg count boxes strictly right and below. Thus the output is the moment of the integral form $L_\lambda P_\lambda$. Every division is checked with zero remainder. The maximum first-row cutoff is closed under the triangular steps. The digest in [each row](columns.txt) covers all tested partitions with their two scaled integral-form moments, in lexicographic order.

## The two checks

For each even shape, clear the denominator and check [(1)](WRAPPING.md) with contents scaled by $t^d$. The rank pole and zero bounds and inversion prove the full rational identity (I) from this derivative. For each shape with one odd column, enumerate **every** one-box neighbour. With $L'_\lambda$ the product with arm incremented instead of leg, the norm factor is $b_\lambda=L_\lambda/L'_\lambda$. On the addition side use $L_\sigma/L_{\sigma+b}$ and on the removal side $L'_\sigma/L'_{\sigma-z}$ to convert from the stored moments. Restore the common size scaling and clear the denominators of (II).

| Through even size | Paired controls | Two odd columns | One odd column |
|---:|---:|---:|---:|
| 10 | 18 | 34 | 26 |
| 18 | 96 | 296 | 187 |
| 22 | 194 | 719 | 423 |

Each row is cumulative. The one-odd-column tests end one box earlier.

## Replay

Use Python 3.13 with python-flint 0.9.0 and assertions enabled, in this directory. The defaults on both programs stop at size ten.

~~~sh
set -eo pipefail
python3 -Bu wrapping.py 11 | diff -u columns.txt -
python3 -Bu columns.py 9 | diff -u <(head -9 columns.txt) -
~~~

The clean archive used the program files in this directory. Program digests (SHA-256) are

~~~text
74e24d6255eb0760875802c057b7b12c82f34fa44f0ef8e1fa2c9330c35fc534  columns.py
1e778cb36e5411a0242d8e2bb29c70e15c071e3386d19de11b5bb68a81e061dc  wrapping.py
1001446d47e3951baa57063e361c44bddaddf3f5de3b7e7ad0fd647e393466de  operator_moments.py
~~~

The two commands exited successfully in 1,165.25 and 307.49 seconds, respectively. Maximum resident sizes were 1,755,807,744 and 388,890,624 bytes. All nine digests in the overlap agreed exactly.
