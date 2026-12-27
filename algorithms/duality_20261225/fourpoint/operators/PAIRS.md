# Which integrated correlators vanish?

[Operator matrix](README.md) · [Question](../SELECTION_TEST.md) · [Exact weights](weights.py) · [Determinants](GIANT.md)

Use the ordinary Schur polynomial indexed by a partition $\lambda$, in the Cartan variables in $U(N)$ and their **squares** in $B,C,D$. Here Schur refers to the symmetric polynomial, independently of the Schur cohomological sector. For the unitary group let $r=N$. Pad the partition by zeros to length $r$. The descending exponents of the associated alternating determinant are
$$
 n_i=
 \begin{cases}
 \lambda_i+r-i & U,\\
 2(\lambda_i+r-i)+1 & B,C,\\
 2(\lambda_i+r-i) & D\ \text{in the trace subalgebra}.
 \end{cases}
$$
Call this the occupied set. In the following matrix divide a pairing by the massless norm squared of the output. This gives the coefficient on the corresponding Schur polynomial. Use the same normalization in every instanton sector.

## Two selection rules with converses

1. Two distinct partitions of equal size can couple precisely if **two** occupied values are replaced. A change of a single occupation cannot preserve the size. For example in rank four the degree-ten entries $(2,1,1,1)$ and $(3,2)$ have respective sets $(11,7,5,3)$ and $(13,9,3,1)$ in $B,C$. Only one is shared. The whole connected entry vanishes at all couplings.
2. Each allowed off-diagonal entry in $C$ has exactly the even nonzero Fourier frequencies. In $B$ it has **all** nonzero frequencies. As functions of the coupling they differ just by evaluating the same modular function at $2\tau$ and $\tau$. The distinction concerns an identically zero Fourier coefficient as a function of $\operatorname{Im}\tau$. It imposes no sign condition and does not exclude isolated zeros.

In $SU(N)$ first project the polynomials to the traceless Cartan. The rule for individual $U(N)$ determinants applies to the resulting linear combinations term by term. A change of basis can destroy sparsity.

## Matrix elements of scaling a root direction

In the normal ordering of [the matrix proof](README.md#orthogonal-projection-in-one-root-direction) each monomial in the alternating determinant is replaced by its monic Hermite polynomial. The free norm squared is proportional to the product of the factorials of the occupied values, with a common factor at fixed total degree. Scaling one axis by $z$ in the top degree therefore gives the diagonal weight $\sum_{\substack{i=1,\ldots,r\\\text{occupations}}} z^{n_i}$ for the orbit of all coordinate lines. Subtract the empty partition's weight on the diagonal. This is the long contribution in $C$ and the short one in $B$.

For a difference of two axes take input exponents $a>b$ and output $c>d$, conserving $a+b=c+d$. In this paragraph the letters denote integer exponents. The contribution for this replacement is
$$
 \frac{1}{2^{a+b-1}}
 \sum_{\substack{1\le n\le a+b\\n\ {\rm odd}}}
 [w^n](1+w)^a(1-w)^b\
 [x^d](1+x)^{a+b-n}(1-x)^n\,z^n.                     \tag{6}
$$
Indeed put the two variables equal to the mean plus and minus half the difference. Antisymmetrizing their powers retains twice the odd terms. Multiply by the sign of removing the two positions in the input and reinserting in the output. With positions $i,j$ and $i',j'$ this sign is $(-1)^{i+j+i'+j'}$. For the signed groups multiply by two since the additional plus direction is related by an axis reflection. For unchanged occupations sum the diagonal answer over all occupied pairs, then subtract the empty partition. No extra combinatorial factor occurs. In the expansion on a specified ordered monomial of the output, the positions outside the chosen pair have already been matched.

The coefficient of $z$ in (6) is
$$
 2^{1-a-b}(a-b)\binom{a+b}{d}\frac{c-d}{a+b}\ne0.
$$
This proves the nonvanishing of the pair polynomial for distinct sets differing by two occupations. The coordinate orbit cannot contribute to such an entry. At $r=4$ for the replacement $(2)\to(1,1)$ the pair coefficients in order of odd powers $1,3,\ldots,15$ are
$$
 \frac1{4096}(2145,715,-935,-1925,-1925,-935,715,2145).
$$
The first four coefficients after stripping the first allowed exponential, in ascending powers of $1/Y$ where $Y=y$ in $B$ and $2y$ in $C$, are
$$
 \frac{2145}{4096},\qquad-\frac{2145}{16384},\qquad
 -\frac{825}{65536},\qquad\frac{5775}{131072}.
$$

## No further missing frequencies

Take a nonzero finite list in (3) of [the matrix proof](README.md). Its kernel $K$ cannot vanish. The fractions before differentiation are independent polynomials in $(t-1)/(t+1)$ times $1/(t+1)$, and $t^{-1/2}$ is not rational. The only possible finite pole is $-1$ and this is an actual pole since $K$ tends to zero at infinity.

In the integral for a pair $p,q$ write $t=(p/q)e^x$ and set $L(x)=e^{x/2}K(e^x)$. By inversion $L$ is even. The exponent becomes $-2ky(\cosh x-1)$. Apart from a common factor the sum for a given charge is the Laplace transform in $2k(\cosh x-1)$, on $x\ge0$, of the even function
$$
 \sum_{\substack{\text{root orbits}\\n_\alpha\mid k}}
 \sqrt{n_\alpha}
 \sum_{\substack{p,q>0\\pq=k/n_\alpha}}
 L_\alpha(x+\log(p/q)).
$$
The positive Jacobian does not affect uniqueness. Were the coefficient identically zero this sum would vanish. But each nonzero kernel has a pole on $\operatorname{Im}x=\pi$ at the negative of its shift. All shifts are distinct, even across lengths, since equality requires $n_\alpha p^2=n_\beta p'^2$ and two is not a rational square. This proves the converses and also applies to diagonal entries with the indicated nonzero orbit weights.

## Exact first weak order in the symplectic theory

At charge one only the coordinate orbit contributes. For a single odd level $n=2j+1$ the stripped contribution is, by the square case of the [Hermite transform](../UNITARY.md#reduction-to-one-coordinate),
$$
 \frac4{(4y)^j j!}\int_0^\infty x^{2j+1}e^{-2x-x^2/(4y)}\,dx .
$$
This formula refers to the resonant part after the constant in (2) is removed. In the connected combination its weight is (3). Its coefficient at $y^{-m}$ for $m\ge j$ is
$$
 \frac{(-1)^{m-j}(2m+1)!}{16^m j!(m-j)!}.
$$
The Taylor remainder for the Gaussian on the positive ray bounds the integrated error by the next absolute term. For a nonempty partition of length $\ell$ the first missing ground occupation is $2(r-\ell)+1$. All lower occupations are unchanged. Thus the first nonzero term on the diagonal occurs at $m=r-\ell$ and has coefficient
$$
 -\frac{(2m+1)!}{16^m m!}.                               \tag{7}
$$
At total scalar degree $2p\le2r$ the matrix at order $y^{p-r}$ has rank **one**, supported on the single column $(1^p)$. At $p>r$ the order-zero rank is exactly the number of partitions of $p$ of length $r$. For $p=1$ multiply (7) by $r(2r+1)/8$ to recover [the independent stress-tensor answer](../CLASSICAL.md#unitary-and-symplectic-families). For $p=r$ the last characteristic coefficient has leading response $-1$.

In the trace basis, coefficient extraction on the single column is the sign character on the power sums in the squares. One positive even defining trace contributes $2(-1)^{j-1}$ at degree $2j$. Consequently on the fixed degree $2p$ one may equivalently replace each such trace by $-2$ and multiply by $(-1)^p$. This holds for each input to the leading pairing with the column norm kept. The [separated one-instanton calculation](../SATURATION.md) gives the same trace ratios independently.
