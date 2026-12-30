# States which vanish on the Coulomb branch, from the exact index

[Single-field problem](#the-bound) · [Charges where fortuitous states dominate](#classical-cohomology-at-the-generic-point) · [Left spin](#one-left-spin-per-charge) · [Higher loops](#what-can-still-lift) · [Pure gauge theory](CONFINEMENT.md) · [Exact units](UNIT.md) · [Checks](receipt.txt) · [Replay](verify.py)

All previous windows of this repository lie at charges where multi-gravitons outnumber everything else. Enumeration cannot leave that regime, since at the $\mathcal N=4$ point with three colours the exact index overtakes the number of diagonal words only near level **4700** ([table](#the-n4-point)). Two facts change this.

* The index is constant on the conformal manifold, while a generic [Leigh–Strassler deformation](../quantum_fortuity_20261224/LEIGH.md) removes most gravitons. The crossing moves to level about **25–30**, where the cohomology can be computed.
* The number of classes surviving on diagonal fields is bounded by a problem with **one scalar and one fermion**, for every charge. With the exact index this gives a lower bound on the rest without any nonabelian cohomology. It reaches level 72 here.

## The bound

Take $SU(3)$ with a cubic superpotential $\operatorname{Tr}\Phi_1[\Phi_2,\Phi_3]+\tfrac13 h_{ijk}\operatorname{Tr}\Phi_i\Phi_j\Phi_k$, with $h$ symmetric. The classical charge acts on the letters $\partial c,\phi_i,\psi_i,f$ and all derivatives $\partial_\pm$. Let $n_\pm$ count derivatives, let $\phi,\psi,f$ have $\Theta=1,2,3$, let $Y$ be the number of letters and $j=3(n_++n_-)+2\Theta$. The deformation preserves $n_\pm,\Theta$ and $c=\theta_2+2\theta_3$ mod 3. Restriction to diagonal matrices commutes with the charge. There all commutators vanish. In the two eigencoordinates $u,v$ of the cyclic permutation one is left with
$$
 \delta\psi_{u,i}=h_{ijk}\phi_{v,j}\phi_{v,k},\qquad \delta\psi_{v,i}=h_{ijk}\phi_{u,j}\phi_{u,k},\qquad \delta(\partial c)=\delta\phi=\delta f=0 .
$$
At the sum of cubes this is six copies of the jets on $\mathbb C^2$ of the single relation $\delta\psi=\phi^2$, times free photons, with the permutation group imposed at the end. The rank of $\delta$ at fixed charge can only drop at a special point or modulo a prime. Thus the dimension $D_\pm$ computed there, with $\pm$ the fermion parity, bounds the number of classes visible on diagonal fields at the generic point as well as at the sum of cubes. For the exact index $W=\operatorname{Tr}(-1)^F$ at fixed $(n_+,n_-,\Theta)$ this gives
$$
 \boxed{\quad
 \#\{\text{classical classes vanishing on diagonal fields}\}\ \ge\ |W|-D_{\operatorname{sign}W}.
 \quad}
$$
The right side needs matrices of size at most $10^4$ for the single field with up to twelve derivatives. [coulomb.py](coulomb.py) combines them. The bound is positive in **338** charge sectors through level 72. Examples:

| $(n_+,n_-,\Theta)$ | $j$ | $W=\operatorname{Tr}(-1)^F$ up to sign | Diagonal classes of that parity at most | Vanishing classes at least |
|---|---:|---:|---:|---:|
| (0,0,12) | 24 | 48 | 13 | 35 |
| (1,1,15) | 36 | 2,938 | 914 | 2,024 |
| (2,2,18) | 48 | 192,893 | 47,290 | 145,603 |
| (3,3,20) | 58 | 6,985,734 | 1,432,368 | 5,553,366 |
| (4,3,24) | 69 | 90,160,531 | 8,256,927 | **81,903,604** |
| (4,4,23) | 70 | 271,496,457 | 35,008,551 | **236,487,906** |

At fixed derivative number the ratio grows with $\Theta$. It is already 35 at $(1,1,32)$. The complete list is [coulomb-bound.csv](data/coulomb-bound.csv).

**Why the crossing moves.** Let $\nu$ scale all charges. A sector with $Z\simeq G/(\omega_1\omega_2)$ has entropy $3(G\,n_+n_-)^{1/3}$ at large charge. In units of $\sum_k k^{-3}$-type sums the diagonal words at the $\mathcal N=4$ point have $G=8.41(N-1)$. The index has $|G|$ effectively $3.09(N^2-1)$. The single relation reduces the first number to about $5.39(N-1)$ at three colours, if the jet cohomology has the same growth as its Euler number. The computed dimensions support this. With six derivatives of each type the complex has 31,200 words, its cohomology has 1,732, and the absolute Euler numbers sum to 1,296.

Vanishing on diagonal fields and fortuity are different properties. The [literature](https://arxiv.org/abs/2611.24160) and the [calculation here](../quantum_fortuity_20261224/CARTAN.md) contain fortuitous classes visible on diagonal fields, and [gravitons which vanish there](https://arxiv.org/abs/2610.20340). The next section makes the comparison directly.

## Classical cohomology at the generic point

At fixed $(n_+,n_-)$ and growing $\Theta$ the full classical cohomology can be computed from the diagonal image $M$ of the $\mathcal N=4$ cohomology. The deformation acts on $M$ and its homology is the second page of the spectral sequence in $h$. **Monotone** means in the image of classes of the universal trace complex with its colour parameter set to $N$. The rest is **fortuitous**.

| $SU(3)$: total derivatives, $\Theta$ | Level | Monotone | Fortuitous |
|---|---:|---:|---:|
| 0, 12 | 24 | 1 | 66 |
| 1, 9 | 21 | 20 | 218 |
| 2, 7 | 20 | 306 | 261 |
| 2, 8 | 22 | 201 | 978 |
| 2, 9 | 24 | 177 | 1,318 |
| 3, 7 | 23 | 1,656 | 1,338 |
| (3,0), 8 | 25 | 324 | 1,164 |
| (4,0), 7 | 26 | 1,290 | 534 |

For $SU(4)$ the ratio alternates. At zero derivatives it is 3 against 164 at $\Theta=9$, 186 against 138 at 10 and 6 against 351 at 11. The reason is a vacuum moduli space, $\phi_i=x_i\operatorname{diag}(1,1,-1,-1)$, present for every $h$ at even $N$. Its scalar functions have even degree.

The same states of the index are therefore gravitons at one point of the conformal manifold and fortuitous at another. The $M$ classes above come from multi-gravitons of the $\mathcal N=4$ theory. Under the deformation the ancestors at larger rank disappear and finite-rank identities protect the rest. Most of them restrict to **zero** on diagonal fields, since their primitive exists there but does not extend to the matrices. At $(1,0,8)$, for instance, 19 classes with $Y=7$ contain 2 monotone ones, and one combination is visible on diagonal fields. The classical index counts them with the growth of the black hole. It does not decide which description is appropriate at strong coupling.

## One left spin per charge

At fixed $(n_+,n_-,\Theta)$ the remaining charge is $2J_L=n_++n_-+\Theta-Y$. After dividing by translations nearly all classes have **one** value of $Y$:

| $SU(3)$ $(n_+,n_-,\Theta)$ | Primaries by $Y$ |
|---|---|
| (0,0,9) | 7: 20 |
| (0,0,12) | 8: 58, 9: 9 |
| (0,0,15) | 9: 2, 10: 51, 11: 1 |
| (0,0,17) | 11: 105, 12: 3 |
| (1,0,12) | 8: 1, 9: 177 |
| (1,0,14) | 9: 6, 10: 369 |
| (1,1,11) | 8: 36, 9: 1086, 10: 3 |
| (2,0,11) | 8: 18, 9: 513 |
| (0,0,18), (1,1,9) | 11: 28, 12: 27 and 6: 2, 7: 117, 8: 298, 9: 16 |

The last row shows what happens between two such charges. The preferred value moves by about $0.6$ per unit of $\Theta$. Halfway between integers two neighbours share a **smaller** total.

The exact index predicts this value. Fit $W$ at fixed $n_\pm$ by a smooth envelope times $\cos\pi Y_*(\Theta)$, using only the index through level 72 ([phase_fit.py](phase_fit.py)). In all 14 available sectors with one or two derivatives $Y_*$ agrees with the mean $Y$ of the classical classes within $0.25$. For instance the fit gives $7.73,8.29,8.83$ at $(1,1)$ and $\Theta=9,10,11$, and the means are $7.76,8.08,8.97$. A single allowed charge and a degeneracy proportional to the cosine of its distance from a continuous value are the BPS spectrum of the [$\mathcal N=2$ Schwarzian theory](https://arxiv.org/abs/1703.04612). There the degeneracy vanishes halfway. Here part of it remains in two neighbours.

Along the direction $n_\pm\to n_\pm+1$, $\Theta\to\Theta-3$ the index charges are fixed. The exact index then has the same sign on stretches of three or four steps, for example `+----++++-+-+` at $n_+=n_-$, $\Theta+3n_+=36$ ([signs.py](signs.py)). The large-charge saddle of the five-charge index gives a stretch of 3.8 at $n_\pm=30$ and tends to 8 ([phase.py](phase.py)). The alternating tail on the right belongs to the ordinary gas.

## What can still lift

A term of loop order $r$ in the charge changes $(n_\pm,\Theta,Y)$ by $(r,-3r,1-r)$. For any $r$ it lowers $2J_L$ by one. **States at fixed index charges and equal left spin cannot pair**, at any order in the coupling. Counting the largest pairing compatible with this and with $r\ge1$ on the full generic classical cohomology ([chains.py](chains.py)):

| Group, $n_+-n_-$, level | Classical | Four-charge index | Protected at least |
|---|---:|---:|---:|
| $SU(3)$, 0, 20 | 1,380 | 462 | **924** |
| $SU(3)$, 2, 20 | 978 | 330 | **690** |
| $SU(3)$, 0, 22 | 2,886 | 984 | **1,338** |
| $SU(4)$, 1, 19 | 2,601 | 69 | **1,863** |
| $SU(4)$, 0, 20 | 4,311 | 39 | **2,475** |

If the pairs are to reduce the five-charge count to the four-charge index, the opposite signs on neighbouring stretches must meet. The required number of steps between them is a lower bound on the loop order. This is why two-loop pairings remove so little.

## The N=4 point

| Level | $\ln\lvert a_j\rvert$ of the $SU(3)$ index | $\ln$ of all invariant diagonal words | Difference |
|---:|---:|---:|---:|
| 1,000 | 206.70 | 225.10 | −18.40 |
| 3,000 | 467.32 | 476.04 | −8.72 |
| 4,700 | 644.89 | 644.81 | 0.08 |
| 6,000 | 767.60 | 760.20 | 7.41 |
| 10,000 | 1100.42 | 1071.87 | **28.55** |

At level ten thousand the classes which vanish on commuting matrices outnumber all others by more than $e^{28}$, with no assumption about their form. [large_level.py](large_level.py) evaluates the exact colour integral numerically. The result is stable under changes of radius and grid.

## Checks and limits

* Restriction and the bound use characteristic zero semicontinuity. The matrices are over $p=134217689$, which can only enlarge the upper bound. The index is a contour integral in extended precision with rounding error at most $2\cdot10^{-4}$.
* The diagonal cohomology agrees with an independent calculation on all invariant words in 25 sectors ([restriction.cpp](restriction.cpp)).
* The tables of classical classes are the second page at one random cubic. An independent matrix calculation of the full complex agrees in nine sectors, where the sequence stops ([direct.cpp](direct.cpp)). In all 114 sectors at three colours the Euler number agrees with the exact index after adding the $\mathcal N=4$ classes outside $M$, listed in [cartan_kernel.csv](data/cartan_kernel.csv). Those classes are not divided into monotone and fortuitous.
* These are statements on the holomorphic complex. Anomalous dimensions and level statistics at one loop are in the [note on near-BPS levels](../near_bps_spectrum_20261230/README.md).
* The counts supplement the [finite-coupling index bounds at level 18](../quantum_fortuity_20261224/INDEX.md) and the [formal four-colour census](../quantum_fortuity_20261224/CENSUS.md).

Related work: [five-charge index of the classical theory](https://arxiv.org/abs/2606.27955), [deformations and fortuity](https://arxiv.org/abs/2611.24160), [Cartan restriction](https://arxiv.org/abs/2610.22332).

## Replay

```
python3 -I verify.py --rebuild     # tables, index identity, translations, small sectors
python3 -I coulomb.py              # the bound
python3 -I signs.py; python3 -I chains.py; python3 -I phase.py; python3 -I large_level.py
g++ -O3 -march=native -fopenmp -o jets jets.cpp && ./jets 6 6
```
`sector.cpp` computes one $(n_+,n_-)$, `universal.cpp` also the monotone image, `index.cpp` the exact index. Both cohomology programs take the numbers of $\mathcal N=4$ diagonal classes from the [three-colour](../su3_window_20261221/level36/README.md) and [four-colour](../su4_window_20261221/level31/README.md) windows. `collect.py` converts their output to the tables in `data`.
