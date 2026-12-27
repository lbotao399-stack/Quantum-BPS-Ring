# Reproducing the orthogonal determinant calculations

[Result](RANK.md) · [Stable proof](STABLE.md) · [Independent derivative](RESPONSE.md) · [Moving height](HEIGHT.md)

Use Python 3.13 with python-flint 0.9.0 and assertions enabled. In this directory run

~~~sh
set -eo pipefail
python3 -Bu height.py 11 14 | diff -u height.txt -
python3 -Bu rectangle.py | diff -u rectangle.txt -
python3 -Bu compare.py | diff -u compare.txt -
~~~

The code uses [the determinant](determinant.py) with Laplace elimination at a forced entry $x=ty$ or $x=qy$ before taking the ordinary rational determinant. It keeps the two Vandermonde orientations identical.

## Tests and ranges

* [height.py](height.py) uses [the elementary series and the first wrapping](HEIGHT.md), with $q,t,t^m$ independent, on all 195 tails of size zero through eleven. The bins in [height.txt](height.txt) give the number of unmatched columns and the reduced denominator degree. The next count records repeated sets of unmatched contents, for which the extra response agrees. All two-column identities, the even-prefix independence and the three displayed counterexamples to the proposed degree rule are checked exactly. For sizes through fourteen, [the Ward calculation](columns.py) gives both moments on 286 shapes in the overlap. It compares them as rational functions after restoring the stable column, size scale and leading hook product.
* [rectangle.py](rectangle.py) checks [(18) before taking any limit](RANK.md#separating-the-new-columns) by [separate vertical Pieri averaging](../parent/pencil.py). At $q=1/3,t=1/5$ take rectangle heights seven and nine and widths two and four. Every nonempty even-size shape through eight fitting the height is included. [158 ratios](rectangle.txt) agree.
* [compare.py](compare.py) uses [Gram–Schmidt on power sums](../macdonald/direct.py) with Gaussian recursion through size ten. At each of $(q,t)=(2,3),(1/3,1/5)$ the stable value and rank derivative agree on 82 shapes. Through size eight the moving and fixed components are compared **separately** with (13)–(14) on 40 shapes per point. For each auxiliary list of length $n$ the code multiplies the function of $\epsilon$ by $\epsilon\prod_{x}(\epsilon-tx)(\epsilon-x/t)$. The cleared numerator has degree at most $2n+1$. The constant in (7) follows by interpolation at $2n+3$ distinct negative integers, checking the rank and the residue.
* The same program solves [the virtual-rank equations](WARD.md) from scratch and takes monic eigenvectors of [the separate degree-preserving operator](wrapping.py). At $q=2,t=3$ the 294 nonempty even-size shapes through fourteen are checked at fifteen rank parameters. At $q=1/3,t=1/5$ the 159 shapes through twelve are checked at thirteen. The points are zero and the reciprocals of successive primes starting at seven. By the [pole bound](../macdonald/POLES.md) and boundedness at infinity the cleared even numerator in $T^2$ has degree at most the shape size. Thus these 6,477 evaluations suffice at those **two specializations** for all $T$.
* At $q=1/2,t=q^{10}$ the full $SO(7)$ root product terminates. The [two](finite.py) [Laurent calculations](../macdonald/direct.py) use different root and exponent orderings. They have equal vacuum and monomial moments. All 77 shapes fitting the alphabet through size ten agree with (16), and the five shapes too long have zero integral. The same [receipt](compare.txt) includes the Gaussian and virtual-rank results.

The finite tests supplement the arguments at arbitrary size. The Ward and torus solvers do not use the symmetric Higgs residue or the long-string limit.

A clean archive of commit `1eee615921af7c0de239695d20c1437cce2726cb` containing this directory, `macdonald/direct.py` and `parent/pencil.py` reproduced all three receipts byte for byte. The height, rectangle and comparison runs took 112.15, 28.24 and 61.36 seconds with peak resident sizes 577,961,984, 56,049,664 and 654,753,792 bytes respectively.
