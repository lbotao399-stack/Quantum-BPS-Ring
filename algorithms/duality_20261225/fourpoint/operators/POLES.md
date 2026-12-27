# Why two polynomials at the poles are enough

[The observable](README.md) · [Signed measure](../ALL.md) · [Unitary measure](../POLES.md) · [Question](../OPERATORS_TEST.md)

Use the same instanton prescription as for the [stress-tensor calculation](../README.md). The two rotation weights are $E=1+e,F=1-e$. Use the additive colours $u=ia$, with the long roots of squared length $2n_{\mathfrak g}$ and Gaussian $\exp(-2yn_{\mathfrak g}|a|^2)$ as in [the zero mode](../ZERO.md). Reversing all unitary colours interchanges the sign convention for box positions. This common change is immaterial in a pairing of two homogeneous polynomials of equal degree.

At charge $k$ insert a polynomial $f$ in the defining traces at the active pole. Write a trace as a power sum on the defining weights. For each instanton site $x$ add, to the power sum of degree $j$,
$$
 (x+e)^j+(x-e)^j-(x+1)^j-(x-1)^j .                 \tag{1}
$$
Use products **after** this substitution. The sites are as follows.

* In type $A$ a box in colour $u_i$ gives $u_i+1+i'E+j'F$, with both lattice coordinates starting at zero.
* In $B,D$ include both signs of each of the $k$ auxiliary eigenvalues. In $C$ include both signs of the $\lfloor k/2\rfloor$ eigenvalues and one zero for odd $k$.

These are the Chern characters of the universal bundles evaluated at the origin, [Fucito–Morales–Poghossian, (2.22)–(2.31)](https://arxiv.org/abs/1507.05426) and [Hollands–Keller–Song, (A.27),(A.28)](https://arxiv.org/abs/1012.4468). For example the extra exponential at a centred site is
$$
 -e^{(x-1)z}(e^{Ez}-1)(e^{Fz}-1).
$$
In degree two the change per site is $-2EF$. This gives the marginal derivative, including the factor two between the defining and basic traces of the orthogonal groups. We omit any common source factors that give the same polynomial at $e=0$. At the other pole use the ordinary polynomial.

## The polynomial remainder

Write $P(u)$ for the Weyl discriminant. For a root $\alpha$, its coroot $\alpha^\vee$ and $v=\alpha\cdot u$ use
$$
 W_\alpha(s)=\frac{v P(u+s\alpha^\vee)}{(v+2s)P(u)},\qquad
 n_\alpha=\frac{2n_{\mathfrak g}}{|\alpha|^2}.
$$
The apparent divisor $v+2s$ cancels. For each ordered factorization $pq=k/n_\alpha$ put $s=pE,t=qF,h=s+t$. Write $Z_k[f]$ for the instanton coefficient with (1), before integration of the Coulomb parameters, and $\mu=i m$ for the mass variable. At the zero $\mu=e$ use the removable quotient
$$
 \left.\frac{2 Z_k[f]}{e^2-\mu^2}\right|_{\mu=e}
 =c_k(e)f(u)+
 \sum_{\alpha\in\Delta}
 \sum_{\substack{p,q>0\\pq=k/n_\alpha}}
 \frac{s-t}{eh}
 \frac{W_\alpha(s)f(u+s\alpha^\vee)}{v+h}
 +L_k(u,e).                                            \tag{2}
$$
Here $c_k$ is the constant at generic common infinity for $f=1$. If $f$ has degree $d$ then $L_k$ is a Weyl-invariant polynomial of degree at most $d-2$. The entire expression is regular in the round limit. This degree statement is crucial for correlation functions.

For $A$ use the smooth resolution and the compact diagonal fixed loci in [the uninserted proof](../POLES.md#a-path-to-the-mass-derivative). Polynomial Chern classes introduce no new denominators there. In the signed integral the [regularity proof](../REGULAR.md) already permits arbitrary character insertions. For clarity, the [finite Fourier argument](../CHARACTER.md) can extract a polynomial of any fixed degree $j$ in the site weights. Take the coefficient of degree $j$ in the expansion of a sum of exponentials, first subtracting all lower Taylor powers by finite differences in the winding. For example $(e^{\beta x}-1)^j$ starts with $\beta^j x^j$. Symmetrize in the auxiliary Weyl group. Use the larger suppression order $2M$ in the Fourier insertion, exceeding the number of denominator factors plus $j$, and choose its Fourier frequency last. At the identity only the leading homogeneous term contributes to the coefficient of $\beta^j$. All other vertices give zero. This gives the same pole bounds with (1) and products of (1).

The [grid order bounds](../GRIDS.md) hold before summing the split residues. Every nonempty group costs at least one order. A polynomial cannot decrease the order. Hence the first order, including a degenerate grid, just multiplies its previous coefficient by evaluation on the limiting sites. The two vanishing lines and regularity give divisibility by $e^2-\mu^2$ and allow (2) to compute $\partial_m^2 Z_k[f]$ by taking $e\to0$. This also explains why an insertion cannot produce a mixed instanton and anti-instanton term in this derivative.

## Unitary rectangles

At generic $e$ every occupied colour contributes one zero per corner. Thus just one rectangular diagram survives the division. Its sites start at $u_i+1$. In (1) the interior cancels and the change of weights is
$$
 \{u_i,u_i+h\}\longrightarrow\{u_i+s,u_i+t\}.
 \tag{3}
$$
This notation subtracts two weights and adds two in the power sums. To evaluate the self factor take the product over $0\le i'<p,0\le j'<q$ of
$$
 \frac{w(w+F-E)}{(w+F)(w-E)},\qquad w=-i'E+j'F.
$$
Displace all $w$ by $\delta$. The product telescopes to $\delta(\delta+t-s)/[(\delta+t)(\delta-s)]$. Divide out its corner factor before taking $\delta=0$ and replace the corner by $-2/(EF)$ from the mass derivative. The result is $(t-s)/(est)$. The same cancellation for each other colour gives the coefficient
$$
 \frac{t-s}{est}
 \prod_{j\ne i}
 \frac{(u_i-u_j+s)(u_i-u_j+t)}{(u_i-u_j)(u_i-u_j+h)} .
$$
On $u_i-u_j=-h$, (3) is exactly evaluation at $u+s(e_i-e_j)$. The residue is $(s-t)/(eh)$ times the product of the spectator factors, namely $W_{e_i-e_j}(s)$ on this hyperplane. Unshifted poles cancel by permutation. This proves equality of all principal parts. The sum over ordered divisors at large generic colour gives $c_k=-2N\sigma_{-1}(k)/(1-e^2)$, where $\sigma_{-1}$ sums the inverses of the positive divisors.

## Signed rectangles

For the moving rectangles of [the signed calculation](../ALL.md#a-residual-integral-for-every-ordered-pair), take (3) with $u_i$ replaced by either sign of a colour, and include its negative. In the variable $w$ of (19) this means
$$
 \{\pm(w+h)/2,\ \pm(w-h)/2\}
 \longrightarrow
 \{\pm(w+t-s)/2,\ \pm(w-t+s)/2\}.                 \tag{4}
$$
This replacement is even in $w$. For a fixed rectangle use just $\{\pm h/2\}\to\{\pm(t-s)/2\}$, including the central zero site when present.

Multiply the whole integrand of (19) by $f$ with (4). At $w=\pm s$ the weights $\pm t/2$ cancel in (4). What remains is precisely the fixed rectangle of sides $2s,t$. At $w=\pm t$ interchange the sides. All cancellations between moving and fixed terms in the uninserted derivation therefore hold with the insertion. No contour at infinity is required for this step. One uses the residue at the opposite fixed pole by evenness. The terms of (20) have the fixed replacement with the two arguments multiplied by $j_*$, where $j_*=1$ for $C$ and $2$ for $B$.

The remaining moving contour has only the pair-root poles of (21). The removal of coincident poles on the same side, the zero at $w=0$ and the regularity of the reflected fixed residues all persist for the even polynomial (4). At a collision between different colours the two old signed weights are exactly those of the colliding pair and their negatives. The change is the coroot shift on $v=-h$. At a single-coordinate pole $u_i=\pm j_*h/2$ of (22) the replacement by $\pm j_*(t-s)/2$ is again that shift. This proves the claimed principal parts in (2) using [the uninserted coefficients](../ALL.md#all-coulomb-poles-at-generic-rotations). Only defining traces are used. A single Pfaffian in type $D$ requires an additional rule.

## Infinity and equal rotations

There are no unshifted poles in (2). In the root sum each would be at most simple, and Weyl symmetry removes it. In comparing with the original rectangles one may take all colours to generic common infinity in the original finite sums. The coefficients of the individual rectangles are bounded. Each replacement (1) lowers the degree of a power sum by at least two in this limit. The uninserted expression minus its constant has degree at most $-2$ on these rays by pairing opposite signs of the roots. The displayed root terms with $f$ have degree at most $d-2$ after the same pairing. Thus the regular difference has the claimed degree. For $SU(N)$ the same reasoning restricts to the traceless Cartan.

Interchanging $s,t$ in the sum over a root orbit changes the term with $W_\alpha(s)f(u+s\alpha^\vee)/(v+h)$ by a polynomial of degree at most $d-2$. The two shifted arguments on the polar divisor are related by reflection. Thus **after projection** one may take the round derivative as in [the signed limit](../ALL.md#the-mass-derivative), replacing $W_\alpha(p)$ by
$$
 W_\alpha(p)f(u+p\alpha^\vee)
$$
also **inside the derivative** in [(10)](../SHORT.md). Possible polar coefficients in $e$ of the remainder remain lower polynomials and pair to zero separately. This argument avoids extracting a derivative of an individual nonregular term.

If two polynomial expressions agree at finite rank, their regular Coulomb polynomials, including their common Gaussian projection, agree. On all the polar hyperplanes they agree after the actual coroot shift, even though their virtual characters can differ away from these hyperplanes. The difference integrates to zero against the opposite normal-ordered polynomial of the original degree. In particular one may use Newton identities at and above the rank without postulating that they hold on a virtual bundle.
