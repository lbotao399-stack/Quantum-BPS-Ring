# Integer polynomial certificate

[Result](README.md) · [Pieri factors](PATHS.md) · [Transport](TRANSPORT.md) · [Final residues](TERMINAL.md)

The proof needs a solution of (12) with the residue properties on these pages. Existence suffices. The construction uses modular arithmetic to find a candidate. **Every comparison needed in the proof is then performed in characteristic zero**, with independent variables. No inference from the number of samples or size of lifted coefficients is used.

## Reproduction

Use Python 3.13, python-flint 0.9.0, NumPy 2.3.2 and a C++17 compiler named $\texttt{c++}$ or specified by the environment variable $\texttt{CXX}$. From this directory run

~~~sh
set -eo pipefail
python3 -B verify.py | diff -u verify.txt -
python3 -B paths.py | diff -u paths.txt -
python3 -B direct.py | diff -u direct.txt -
~~~

The first program regenerates the polynomial from source in a temporary directory. No stored array or precomputed eigenvector is read. The other two calculations do not run the modular solver.

## The rational function

Let $D(x,y)=(x-ty)(x-y/t)$. For $Y$ of length three take
$$
 P(x;Y)=\frac{N(x;Y,Z)}
 {L\displaystyle\prod_{y\in Y}(y-rZ)D(x,y)
      \prod_{\{a,b\}\subset Y} D(a,b)^2},
$$
where
$$
 L=q^7 t^{12}(1+q)(q+t)(1+t)(t-1)^6(1+t^2)(u-1)^2.
$$
For each key $(i,j,k,l,m)$ take $Z^i x^j$ times the sum over **distinct** permutations of the exponents $(k,l,m)$ on $Y$. Use
$$
 i+j+k+l+m=19,\quad
 0\le i\le3,\quad 0\le j\le5,\quad
 0\le k\le l\le m\le10 .
$$
The integer coefficients of these monomials in $N$ are polynomials in $q,t,u$. This shape makes $P$ decay at infinity in $x$, with at most simple poles at $ty,y/t$. It is homogeneous of degree $-2$ under simultaneous scaling of $x,Y,Z$. Both sides of (12) have this degree. All subsequent identities follow this same rescaling by substitution, residues and division. Thus one may set $Z=1$ in the polynomial checks. In particular the $T$ dependence is retained. The factors $C,U,D,U',D'$ of the summation measure are never specialized in this step.

## Obtaining the integer coefficients

[The sampler](sample.cpp) uses $416$ keys. It solves linear equations at $Z=1$ modulo $67\,108\,859$. The search imposes zeros of the numerator at triples $a,ta,b$ with $b=qa,ta/q,t^2a,a/t$, except if $x$ is the middle of three consecutive powers of $t$. It also imposes the zero at $x=tZ$ with $Z$ in $Y$ and removes the extreme powers $0,15$ in the pair $x=ta,\ a\in Y$. The rank after these constraints is $332$. Sampling (12) gives rank $409$. The seven free coordinates are set to zero in the order printed by the program. These search constraints are unnecessary for the verification.

[The coefficient builder](candidate.py) multiplies by $L$ and interpolates on a $22\times28\times6$ grid in $q,t,u$. It takes the symmetric integer representatives of the result. The resulting $363$ nonzero orbits have $518\,381$ nonzero coefficients, the largest absolute value being $2\,858\,838$. The [receipt](verify.txt) includes a digest of the keys and the complete dense array. The next step verifies this particular integer polynomial even if a search bound was larger or smaller than necessary.

## Alternating comparison of (12)

On the four variables $S$ fix a reference order and put $\Delta(S)=\prod_{i<j}(x_i-x_j)$. Multiply (12) by
$$
 \Delta(S)\prod_{x\in S}(x-r)\prod_{\{x,y\}\subset S}D(x,y)^2.
$$
On moving the distinguished entry $x$ to the front with its permutation sign, the summand on the right becomes
$$
 \frac{N(x;Y,1)\Delta(Y)}{L}
 \left[
 (x-r)\prod_{y\in Y}(x-qy)(x-y/r)(x-y/t)
 -u(x-1)\prod_{y\in Y}(x-y/q)(x-ry)(x-ty)\right].
$$
[The alternating calculation](alternating.py) first expands the triplet with its Vandermonde, then applies the three cubics to each determinant and alternates in the fourth entry. The function $\texttt{lhs}$ computes this cleared sum. Its common scale is $q^3 t^4 L$.

For the opposite side, $\texttt{gshape}$ applies the ordered groups from [the paths](PATHS.md) with one $\Delta\prod D$ included. For a pair $x,y$ with $x$ later in the upward order the scaled factor is
$$
 qt (x-y)D(x,y) H(x/y)=(x-qy)(qx-ty)(tx-y).
$$
For a tie the factor is $qt (x-y)D(x,y)$. Downward motion reverses the order. Divide out $\Delta$ exactly, then combine these polynomials using (1). Separately $\texttt{phi}$ computes the determinant with the other $\prod D$, the Vandermonde and all rank denominators. At two entries in each half $(x,y),(z,w)$, the numerator of the determinant after clearing its denominators is
$$
 G(x,w)G(y,z)-G(x,z)G(y,w),\qquad
 G(x,y)=(x-ty)(x-qy).
$$
The normalization from $\Phi_0(tS)$ is $-1/(q^2 t^5)$ before clearing the six factors of $t$ in the cross and rank factors. The two signs apply $R$ to the second half and to the entire set, respectively. All denominators in the signs are checked equal before subtraction.

An alternating polynomial is determined by the coefficients with strictly decreasing exponent lists. The union of the three supports has $358$ such lists. After cross multiplication every residual coefficient in $\mathbb Z[q,t,u]$ is zero. This proves (12).

## Lower residues

[The rational arithmetic](algebra.py) uses integer multivariate polynomials, with exact divisions checked by remainders. [The residue tests](residues.py) and [driver](verify.py) perform these checks in order.

| Calculation | Exact assertion |
|---|---|
| $\texttt{double_pole}$ | Substitute the pair $a/t,a$ after removing its double pole. In the moving variable the remaining numerator has degree at most one. Check both residues and the complete equality (13). |
| $\texttt{topF}$ | Take the upward residue of $P$. Subtract $G_+$ as in (17). With argument $t^2 c$ the denominator in $c$ is precisely the product of $t^2 c-i,tc-i,c-ti$ for $i=y,z$ up to a constant in $c$. Check boundedness at infinity. |
| $\texttt{linearpart}$ | Check $d_1=0$ and the full decomposition (19) including the absence of a polynomial part. Compute the two endpoints in (18). |
| $\texttt{regularity}$ | After removing the rank denominators, the variable-dependent denominators in (13), (17), (19) and the pair ratios of (7)–(8) divide products of $a-t^j b$ and $b-t^j a$ for $0\le j\le3$ between distinct entries. |
| $\texttt{pairs}$ and $\texttt{splitpair}$ | Compute (23) from (8) and (15), check $M_{--}+M_{++}=M_{-+}+M_{+-}$, then check (24) as rational functions. The only permitted extra denominator in $b_\alpha(z)$ is $q-z$ at $Z=1$. |
| $\texttt{checkfinal}$ | Determine $m,n$ from (24), check (21), (26) and both equations in (28). |

The other reductions on these pages are identities of the Pieri coefficients and ordinary residue theorems. No degree cutoff in the paired base enters these polynomial checks.

## Independent calculations

[Vertical strips](paths.py) compute the same matrix elements directly in row variables with the [elementary Pieri rule](../../parent/pencil.py). In particular the exterior second power operation is $e_2^2-2e_1e_3+2e_4$, with $e_j$ the elementary functions. The symmetric second operation is $(e_1^2-2e_2)^2$ minus this expression. At each of two rational choices of $q,t,u$ the [receipt](paths.txt) includes both directions on all 35 multisets of four positions, at five paired bases. Among the 700 tests, 418 transitions violate the partition boundary, eight legal coefficients vanish, and 274 are nonzero. The factored formulas give the same value in every case.

[Direct projection](direct.py) uses row Pieri multiplication and a separate stable recursion, then the [finite determinant](../determinant.py) for the rank dependence. Write $X_n,Y_n$ for the two integrated differences at starting power $u^n$ with multipliers $c_1^2,c_2$ respectively, before the scalar factors of (1). For $A_n=X_n+Y_n,\ C_n=X_n-Y_n$ the tested combination is
$$
 A_n-(1+1/r)C_{n-1}+A_{n-2}/r.
$$
Multiply by a common product of distinct rank denominators and compare all coefficients of $T^2$. At $(q,t)=(1/2,1/3)$ through $n=11$ and $(2/3,3/7)$ through $n=10$, every numerator vanishes. Replacing $1/r$ in this combination by $2/r$ leaves a nonzero numerator at every tested $n\ge2$. The [receipt](direct.txt) gives both degrees, with $-1$ denoting a zero polynomial. These independent finite tests supplement the all-degree argument.

A separate clean archive of commit `9a9207dc4ce32ee59ea6fcd01e988119f49184c9` with only this directory, `elliptic/determinant.py` and `parent/pencil.py` reproduced all three receipts byte for byte. The exact proof, vertical tests and rank calculation took 55.06, 2.13 and 8.76 seconds respectively. Their maximum resident sizes were 534,249,472, 56,688,640 and 228,802,560 bytes.
