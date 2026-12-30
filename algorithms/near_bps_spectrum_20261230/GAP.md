# The lowest levels measure the distance to a vacuum moduli space

[Where vacua open](#where-vacua-open) · [Bound](#a-bound-on-the-light-levels) · [Prediction](#prediction-of-unused-couplings) · [Consequence](#consequence-for-the-black-hole-gap) · [Spectrum](README.md) · [Checks](receipt.txt)

The [spectrum](README.md) has a small gap at a generic Leigh–Strassler coupling, and its lowest levels are not random. This page identifies them. They are states which become BPS where the theory acquires a moduli space of vacua. Their energy is the squared distance to such couplings, times a constant of the charge sector.

## Where vacua open

With $a=h_0+\kappa$, $b=h_0-\kappa$, $c=h_1$ the F-terms at fixed $i$ are, up to a multiple of the identity,
$$
a\,\phi_{i+1}\phi_{i+2}+b\,\phi_{i+2}\phi_{i+1}+c\,\phi_i^2=0 .
$$
This is the three-dimensional Sklyanin algebra. A vacuum of the $SU(3)$ theory is a traceless three-dimensional representation with nonzero gauge invariants. The one-loop condition makes $[a:b:c]$ a point of $\mathbb{CP}^2$ with the metric $|\kappa|^2+\frac5{18}(|h_1|^2+2|h_0|^2)$. Explicit solutions exist on thirteen lines.

| Lines | Equation, $\omega^3=1$ | Fields |
|---|---|---|
| 1, *anti* | $a=b$, that is $\kappa=0$ | $\phi_i=v_i\cdot\sigma\oplus0$ with $c\,v_i^2+2h_0\,v_{i+1}\!\cdot v_{i+2}=0$ |
| 4, *diagonal* | $c=0$; $a+b+\omega^jc=0$ | $\phi_i=x_iT$, $T$ diagonal, at a zero of the singular cubic $h$ |
| 8, *twisted* | $a=0$; $b=0$; $a+\omega^{\pm1}b+\omega^jc=0$ | $\phi_i=x_iM_i$ with clock and shift matrices, or their Fourier transform or transpose |

The blocks of the solutions have sizes $2+1$, $1+1+1$ and $3$. The $\beta$ deformation is the line $c=0$. The lines meet in special points: the $\mathcal N=4$ theory, eight further points of the type $\beta$ deformation with $q^3=1$, four Fermat cubics, and eight images of $\operatorname{Tr}\phi_1\phi_2\phi_3$. [vacua.py](vacua.py) checks all thirteen lines to $10^{-15}$. At a random coupling the same three forms have no solution.

## A bound on the light levels

Let $w$ be a coupling where the map $Q_w$ from $Y$ to $Y+1$ letters has rank smaller by $J$ than at a generic coupling $v$. The gauge part of $Q$ does not depend on the coupling. Weyl's inequality for singular values gives, for the lowest $J$ levels of that pair,
$$
\boxed{\quad \sqrt{E_1},\dots,\sqrt{E_J}\ \le\ \lVert Q_v-Q_w\rVert ,\quad}
$$
which is linear in the distance. So $J$ extra BPS states at $w$ force $J$ light levels around it. The common phase of $w$ can be chosen freely. In four blocks, eight couplings and seven kinds of $w$ the bound holds, with a largest ratio of the two sides of 0.88 ([bound.py](bound.py)).

The numbers $J$ are ranks at generic points of each line ([loci.py](loci.py), [table](data/extra-bps.csv)). Two points on different lines of one kind give the same number. In blocks with a flavour charge only some of the lines contribute, because the discrete flavour group exchanges the lines and the blocks. Examples, with $J$ for primaries:

| Derivatives, $\Theta$, block, pair | *anti* | *diagonal* | *twisted* | $\mathcal N=4$ point |
|---|---:|---:|---:|---:|
| 1, 4, even, (4,5) | 0 | 1 | 0 | 5 |
| 0, 7, odd, (5,6) | 2 | 0 | 0 | 18 |
| 0, 8, even, (7,8) | 4 | 4 | 2 | 46 |
| 1, 7, even, (6,7) | 4 | 5 | 1 | 88 |

## Prediction of unused couplings

The bound suggests
$$
E_1(v)\simeq\min_{\ell}\ C_\ell\,d_\ell(v)^2 ,
$$
where $\ell$ runs over the kinds of locus with $J_\ell>0$ in that pair and $d_\ell$ is the distance to the nearest member. The $C_\ell$ are fitted to up to 40 complex couplings. Then the real couplings, 13 to 29 of them and not used in the fit, are predicted ([gap_from_loci.py](gap_from_loci.py), [all pairs](data/gap-from-loci.csv)).

| | Predicted couplings |
|---|---:|
| Pairs of spaces tested | 60 |
| Correlation of predicted and actual $\log E_1$, median | **0.990** |
| Pairs with correlation above 0.95 | 49 |
| Pairs below 0.9 | 3 |
| Median root mean square error of $\log E_1$ | 0.24 |
| Median spread of $\log E_1$ itself | 1.71 |
| Same fit with the loci rotated at random, median correlation | -0.03 |

For the pair (4,5) at one derivative and $\Theta=4$ in the even block the diagonal lines alone give correlation 0.999 with **one** constant, $E_1=0.53\,d^2$, while $E_1$ varies by a factor of 270. In the sector (1,0,8), where 114 of 150 classical classes with one derivative and $\Theta=8$ are fortuitous, the five pairs tested have correlations between 0.986 and 0.997. The formula is less accurate where many kinds of locus contribute, since levels then mix. One real coupling at distance $10^{-4}$ from the line $\kappa=0$ is left out of the correlations because it would dominate them. Its levels are small as predicted, below $10^{-9}$.

## Consequence for the black-hole gap

* The small gap at a generic coupling, and its minimum next to the BPS charge, are not signs of a Schwarzian mode. They come from states which are BPS at nearby couplings with a flat direction.
* The number of such states sets where randomness begins. Most of them are BPS at the $\mathcal N=4$ point. Let $J$ be their number there for a given pair. The spacing ratio, averaged over the 31 pairs with $J\ge15$ ([collapse.py](collapse.py)), is

| Position above zero, divided by $J$ | Spacing ratio |
|---|---:|
| below 1/4 | 0.534 ± 0.005 |
| 1/4 to 1/2 | 0.569 ± 0.004 |
| 1/2 to 1 | 0.576 ± 0.003 |
| 1 to 2 | 0.590 ± 0.002 |
| 2 to 3 | 0.595 ± 0.002 |
| 3 to 5 | 0.597 ± 0.001 |
| Random Hermitian | 0.600 |

* A black-hole gap at weak coupling has to be separated from these levels, which exist at every coupling at bounded distance from the thirteen lines.

The statements concern one loop and $SU(3)$. The thirteen lines are those with the vacua above. They are complete in most blocks, but not in all. A [topological sum rule and a search without assumptions](../bps_bundle_20261230/README.md) find extra BPS states also on lines where $h$ is equivalent to a sum of three cubes, $h_0=0$ and $h_1=\omega^jh_0$. There $h$ is nonsingular and has an additional discrete symmetry instead of a flat direction. Such a state occurs in the blocks (1,0,6) and (2,0,6) with $c=1$. For $SU(N)$ the same argument applies with representations of dimension at most $N$, hence with points of every order up to $N$ on the elliptic curve of the algebra. More such loci appear as $N$ grows.
