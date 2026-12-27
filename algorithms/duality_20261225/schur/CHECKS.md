# Checks of the two line integrals

[Theorem](README.md) · [Prospective question](../SCHUR_TEST.md) · [Code](lines.py) · [All coefficients](lines.txt)

Use Python 3.11 or later with assertions enabled. The script needs the Cartan matrices and root orbits from [roots.py](../../root_collision_20261224/roots.py) and the standard library. From this directory run

~~~sh
set -eo pipefail
python3 -BSu lines.py | diff -u lines.txt -
~~~

Each row lists magnetic type and rank, node counted from one in the Cartan matrix, electric type and rank, number of charged root pairs, maximum $s$-degree and size of the support in $(s,x)$ including negative flavour weights. The remaining entries run by increasing degree $i$ from zero through the cutoff, then by increasing nonnegative flavour power $j$ with $j\le i,\ j\equiv i\pmod{2}$. The script checks the symmetry under $x\mapsto x^{-1}$ and the parity before printing.

| Magnetic algebra | Ranks | Nodes at each rank | Compared through |
|---|---|---|---|
| $A_r$ | 2–6 | All | $s^{12}$ |
| $B_r$ | 3–7 | 1 | $s^{18}$ at 3 and 4, otherwise $s^{12}$ |
| $C_r$ | 3–7 | $r$ | $s^{18}$ at 3 and 4, otherwise $s^{12}$ |
| $D_r$ | 4–6 | $1,r-1,r$ | $s^{12}$ |
| $E_6,E_7$ | 6,7 | $1,5$ and $6$ respectively in the code ordering | $s^{12}$ |

All 42 comparisons agree. There are 4,074 nonzero signed coefficients on either side. Every vanishing coefficient in the same range also agrees. The calculations use neither the Hecke algebra nor the equality of vacuum integrals.

## Independent input for each integral

For an uncharged root the factor $1-z^\alpha$ belongs to the centralizer Weyl denominator. The remaining single letter is
$$
 \frac{s(x+x^{-1})-2s^2}{1-s^2}.
$$
The $r$ Cartan letters use the same expression. For a charged root, expand $W_{s,x}(s z^\alpha)$ directly. There is no Weyl factor for it. Its single letter is
$$
 \frac{-s+s^2(x+x^{-1})-s^3}{1-s^2}.
$$
In each cycle of length $k$ replace the three variables $s,x,z$ by their $k$th powers and preserve the displayed signs. For each distinct length and charge type with multiplicity $m$ divide by $k^m m!$. Clear the common factorial of the maximum degree, then check exact divisibility at the end.

For the Wilson integral, begin both halves of the character inner product at $\rho+\lambda$, with $\rho$ the half sum of positive roots and $\lambda$ the minuscule weight. This inserts the Wilson character and its conjugate by the Weyl character formula. For the flux integral, begin each half at a weight with label one on each unbroken simple root and zero at the deleted node. Only the reflections at unbroken nodes enter the Weyl formula. Keep **all** labels in the weight vectors so that equality of weights also tests the abelian charge. The choice of central shift in this common starting weight cancels from the inner product.

In either calculation multiply the alternant by a cycle character by adding all its weights and reflecting back into the chosen open dominant chamber. Drop weights on chamber walls and include the determinant sign of the reflection. The two cycle characters are invariant under inversion, so cycles can be assigned to either half. The scalar product of the resulting integer lists gives the integral. For total cycle size through six a second allocation of the cycles checks every inner product.

For example the defining-line integral in $USp(8)$ has coefficients
$$
 [s^2]\langle W W\rangle=1+2(x^2+x^{-2}),\qquad
 [s^3]\langle W W\rangle=2(x^3+x^{-3}).
$$
The magnetic calculation for $SO(9)_+$ uses seven charged pairs and the remaining $B_3$ roots. The spinor integral in $\operatorname{Spin}(9)$ instead has
$$
 [s^2]\langle W W\rangle=1+2(x^2+x^{-2}),\qquad
 [s^3]\langle W W\rangle=x+x^{-1}+3(x^3+x^{-3}).
$$
Its magnetic calculation uses ten charged pairs and the unbroken $A_3$ roots in $USp(8)/\{\pm1\}$.
