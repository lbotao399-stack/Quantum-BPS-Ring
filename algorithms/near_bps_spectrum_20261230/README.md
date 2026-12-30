# One-loop levels next to the BPS states at a generic Leigh–Strassler point

[Setup](#the-operator) · [Levels](#which-charges-have-low-levels) · [Statistics](#random-in-the-bulk-but-not-at-the-edge) · [Origin of the gap](GAP.md) · [Projected operators](#operators-between-bps-states) · [Checks](receipt.txt) · [Replay](verify.py)

The [counts at a generic Leigh–Strassler point](../black_hole_window_20261229/README.md) leave few gravitons and put nearly all BPS states at one left spin per charge. That is how BPS black holes behave in the $\mathcal N=2$ Schwarzian theory. The same theory predicts a gap above them and random levels. Here the one-loop anomalous dimensions are computed for $SU(3)$, at couplings drawn at random on the conformal manifold.

| Prediction for a black hole | Found in these charge sectors |
|---|---|
| BPS states at few charges, not everywhere | Yes. Few values of $Y$, the same at every coupling |
| The lowest level comes down next to them | Yes. $\sqrt E$ is four to twelve times smaller than at the $\mathcal N=4$ point |
| Levels repel as in a random Hermitian matrix | Yes in the bulk, **no for the lowest forty or so levels** |
| Gap set by the number of BPS states | **No**, tested up to 22 adjacent BPS states |

The states counted in the first note are therefore numerous and, at one loop, surrounded by chaotic levels. The levels closest to them are not chaotic at these charges. **[They measure the distance to couplings where a vacuum moduli space opens](GAP.md).** That accounts for the gap.

## The operator

The letters are $\phi_i,\psi_i,f$ with $\Theta=1,2,3$, with up to three derivatives $\partial_+$ acting on the letters including $\partial c$. The length is $Y$. At one loop the dilatation operator is $\{Q,Q^\dagger\}$, where
$$
Q\psi_i=\kappa\,[\phi_{i+1},\phi_{i+2}]+h_1\bigl(\phi_i^2\bigr)'+h_0\bigl(\{\phi_{i+1},\phi_{i+2}\}\bigr)',\qquad Qf=\sum_i[\phi_i,\psi_i],
$$
the prime removes the trace, and $\partial_+$ acts covariantly. The adjoint uses the norm of the free radial theory. There a letter with $n$ derivatives and $s$ scalar flavour slots, $s=1,2,3$ for $\phi,\psi,f$, has norm squared $n!\,(n+s-1)!$. All trace words in a charge sector are expanded in components, so every finite-colour relation is kept. An independent set is selected and its Gram matrix is factored.

Couplings satisfy the one-loop conformality condition
$$
|\kappa|^2+\tfrac5{18}\bigl(|h_1|^2+2|h_0|^2\bigr)=1 .
$$
They are drawn uniformly on this sphere, complex or real. In these units the Konishi multiplet has the same energy at every coupling. It is used as the unit below. Blocks are labelled by the discrete flavour symmetry left at generic $h$ and, where it exists, by the reflection $\phi_1\leftrightarrow\phi_2$ combined with transposition.

## Which charges have low levels

$Q$ pairs a state with $Y$ letters and one with $Y+1$. The figure shows the mean of $\sqrt{E}$ for the lowest pair.

![Lowest level of each pair against the number of letters, at generic couplings and at the N=4 point](gap.svg)

At the $\mathcal N=4$ point BPS states occur at many $Y$ and the lowest level hardly depends on $Y$. At a generic coupling they remain at few values, one or two in most blocks, and the lowest level has its minimum in an adjacent pair. The zero modes are separated from all other levels by more than ten orders of magnitude, including at a coupling with $|\kappa|\simeq10^{-4}$.

| Derivatives, $\Theta$ | BPS states by $Y$, computed blocks | Same blocks at the $\mathcal N=4$ point |
|---|---|---|
| 0, 4 | 4: 3 | 2: 1, 3: 5, 4: 7 |
| 0, 5 | 5: 1 | 3: 2, 4: 16, 5: 15 |
| 0, 6 | 4: 1, 6: 3 | 4: 11, 5: 27, 6: 20 |
| 0, 7 | 5: 5 | 4: 8, 5: 47, 6: 76, 7: 42 |
| 0, 8 | 6: 4 | 5: 26, 6: 98, 7: 146, 8: 76 |
| 0, 9 | 7: 6 | 5: 4, 6: 55, 7: 154, 8: 173, 9: 76 |
| 0, 10 | 7: 3 | 6: 45, 7: 227, 8: 423 |
| 0, 11 | 7: 2, 8: 1 | 7: 151, 8: 454 |
| 1, 4 | 4: 8, 5: 2 | 2: 1, 3: 6, 4: 26, 5: 15 |
| 1, 5 | 4: 2, 5: 5, 6: 2 | 3: 2, 4: 45, 5: 71, 6: 27 |
| 1, 6 | 4: 1, 5: 6, 6: 3, 7: 1 | 4: 26, 5: 90, 6: 95, 7: 34 |
| 1, 7 | 5: 5, 6: 10 | 4: 17, 5: 129, 6: 325, 7: 298, 8: 90 |
| 1, 8 | 6: 6, 7: 19 | 5: 62, 6: 407, 7: 764 |
| 1, 9 | 7: 12 | 6: 103, 7: 375 |
| 2, 4 | 4: 16, 5: 10, 6: 1 | 2: 1, 3: 6, 4: 50, 5: 43, 6: 5 |
| 2, 5 | 4: 4, 5: 10, 6: 12 | 3: 2, 4: 75, 5: 153, 6: 101, 7: 15 |
| 2, 6 | 5: 1, 6: 8 | 4: 20, 5: 84, 6: 140, 7: 77, 8: 8 |
| 2, 7 | 5: 5, 6: 19, 7: 25 | 4: 26, 5: 219, 6: 820, 7: 1027 |
| 3, 4 | 4: 22, 5: 18, 6: 13 | 2: 1, 3: 6, 4: 71, 5: 79, 6: 30 |
| 3, 5 | 4: 6, 5: 15, 6: 45, 7: 2 | 3: 2, 4: 105, 5: 243, 6: 254, 7: 80 |

Flavour partners of a block have the same levels and are not repeated. The first column of numbers equals the classical cohomology of the [previous note](../black_hole_window_20261229/README.md), found there modulo a prime by a different method.

**The Schwarzian density does not fit well.** For $Q$-pairs of mid charge $m=Y+\tfrac12-Y_*$ it reads
$$
E_0=a^2m^2,\qquad \rho_m(E)=\frac{e^{S_0}}{2\pi E}\sinh\!\Bigl(\frac{\pi}{a}\sqrt{E-E_0}\Bigr),\qquad n_{\rm BPS}(Y)=e^{S_0}\cos\pi(Y-Y_*).
$$
Three parameters per block are fitted to the number of levels below several energies ([schwarzian.py](schwarzian.py)). The BPS numbers are then predictions.

| Block | Levels used | $a$ | $e^{S_0}$ | $Y_*$ | Predicted BPS | Actual |
|---|---|---:|---:|---:|---|---|
| 0, 8, odd | $E<0.15$ | 0.178 | 0.39 | 6.30 | 6: 0.2 | 6: 4 |
| 0, 8, even | $E<0.15$ | 0.278 | 3.43 | 7.23 | 7: 2.5 | 0 |
| 0, 9, odd, $c=0$ | $E<0.15$ | 0.278 | 2.15 | 6.84 | 7: 1.9 | 7: 4 |
| 0, 9, $c=1$ | $E<0.15$ | 0.164 | 0.25 | 7.14 | 7: 0.2 | 7: 2 |
| 0, 10, odd | $E<0.15$ | 0.247 | 4.70 | 7.72 | 8: 3.0 | 7: 1 |
| 0, 10, odd | $E<0.30$ | 0.287 | 5.15 | 7.71 | 8: 3.1 | 7: 1 |
| 0, 10, even | $E<0.15$ | 0.159 | 0.33 | 7.47 | 7: 0.0 | 7: 2 |
| 0, 10, even | $E<0.30$ | 0.220 | 0.90 | 7.54 | 8: 0.1 | 7: 2 |
| 0, 11, odd | $E<0.15$ | 0.270 | 8.43 | 8.20 | 8: 6.8 | 8: 1 |
| 0, 11, odd | $E<0.30$ | 0.343 | 14.78 | 8.17 | 8: 12.6 | 8: 1 |
| 0, 11, even | $E<0.15$ | 0.264 | 6.79 | 7.91 | 8: 6.5 | 7: 2 |
| 0, 11, even | $E<0.30$ | 0.319 | 9.61 | 7.96 | 8: 9.5 | 7: 2 |
| 1, 7, odd | $E<0.15$ | 0.161 | 0.61 | 6.46 | 6: 0.1 | 6: 2 |
| 1, 7, odd | $E<0.30$ | 0.227 | 1.46 | 6.41 | 6: 0.4 | 6: 2 |
| 1, 7, even | $E<0.15$ | 0.218 | 3.56 | 6.33 | 6: 1.8 | 6: 8 |
| 1, 7, even | $E<0.30$ | 0.277 | 4.87 | 6.31 | 6: 2.7 | 6: 8 |
| 1, 8, odd | $E<0.15$ | 0.213 | 4.72 | 6.79 | 7: 3.7 | 6: 2, 7: 6 |
| 1, 8, odd | $E<0.30$ | 0.277 | 8.13 | 6.84 | 7: 7.1 | 6: 2, 7: 6 |
| 1, 8, even | $E<0.15$ | 0.237 | 9.00 | 6.90 | 7: 8.6 | 7: 13 |
| 1, 8, even | $E<0.30$ | 0.299 | 13.30 | 6.90 | 7: 12.7 | 7: 13 |
| 1, 9, $c=1$ | $E<0.15$ | 0.266 | 13.07 | 7.28 | 7: 8.4 | 7: 10 |
| 1, 9, $c=1$ | $E<0.30$ | 0.372 | 31.55 | 7.22 | 7: 24.0 | 7: 10 |

With one derivative and $\Theta=8,9$ the fitted $Y_*$ lies within 0.35 of the BPS states and their number has the right order of magnitude. Without derivatives it fails, by 0.5 to 0.9 in $Y_*$ in three of the four blocks at $\Theta=10,11$. The parameters also move with the energy cut. This is not evidence for the Schwarzian theory.

## Random in the bulk, but not at the edge

Let $r$ be the ratio of the smaller to the larger of two consecutive spacings. Its mean is 0.5996 for complex Hermitian random matrices, 0.5307 for real ones and 0.386 for independent levels. Translation descendants are removed first. Their levels coincide with those of the sector without derivative to $10^{-12}$.

| Block | Largest space | Couplings | Complex | Real |
|---|---:|---:|---:|---:|
| 1, 5, odd | 127 | 40 + 30 | 0.5600 ± 0.0065 | 0.4983 ± 0.0080 |
| 2, 4, even | 130 | 40 + 30 | 0.5384 ± 0.0076 | 0.4796 ± 0.0084 |
| 1, 5, even | 133 | 40 + 30 | 0.5686 ± 0.0067 | 0.4971 ± 0.0083 |
| 1, 6, odd, $c=0$ | 137 | 40 + 30 | 0.5721 ± 0.0063 | 0.5013 ± 0.0071 |
| 2, 4, odd | 139 | 40 + 30 | 0.5459 ± 0.0080 | 0.4830 ± 0.0102 |
| 0, 7, odd | 148 | 40 + 30 | 0.5694 ± 0.0063 | 0.4935 ± 0.0075 |
| 1, 6, even, $c=0$ | 158 | 40 + 30 | 0.5610 ± 0.0066 | 0.5070 ± 0.0074 |
| 0, 7, even | 164 | 40 + 30 | 0.5616 ± 0.0069 | 0.4965 ± 0.0106 |
| 1, 6, $c=1$ | 272 | 40 + 30 | 0.5852 ± 0.0041 | 0.5092 ± 0.0056 |
| 0, 9, even, $c=0$ | 371 | 40 + 30 | 0.5848 ± 0.0040 | 0.5083 ± 0.0054 |
| 0, 8, even | 427 | 40 + 30 | 0.5820 ± 0.0037 | 0.5097 ± 0.0063 |
| 3, 4, even | 433 | 40 + 30 | 0.5611 ± 0.0060 | 0.4937 ± 0.0067 |
| 0, 8, odd | 455 | 40 + 30 | 0.5840 ± 0.0041 | 0.5087 ± 0.0058 |
| 0, 9, odd, $c=0$ | 481 | 40 + 30 | 0.5860 ± 0.0033 | 0.5068 ± 0.0050 |
| 3, 4, odd | 488 | 40 + 30 | 0.5601 ± 0.0051 | 0.4998 ± 0.0066 |
| 2, 5, odd | 566 | 40 + 30 | 0.5787 ± 0.0041 | 0.5060 ± 0.0061 |
| 2, 5, even | 587 | 40 + 30 | 0.5745 ± 0.0040 | 0.5023 ± 0.0055 |
| 0, 9, $c=1$ | 855 | 40 + 30 | 0.5950 ± 0.0016 | 0.5167 ± 0.0040 |
| 1, 7, odd | 1,442 | 40 + 30 | 0.5904 ± 0.0026 | 0.5157 ± 0.0045 |
| 1, 7, even | 1,522 | 40 + 30 | 0.5899 ± 0.0025 | 0.5157 ± 0.0042 |
| 2, 6, $c=1$ | 1,552 | 40 + 20 | 0.5921 ± 0.0017 | 0.5163 ± 0.0058 |
| 3, 5, even | 2,043 | 23 + 6 | 0.5848 ± 0.0036 | 0.5239 ± 0.0045 |
| 3, 5, odd | 2,153 | 23 + 6 | 0.5864 ± 0.0032 | 0.5243 ± 0.0052 |
| 0, 10, even | 3,367 | 14 + 6 | 0.5975 ± 0.0018 | 0.5287 ± 0.0030 |
| 0, 10, odd | 3,601 | 17 + 6 | 0.5963 ± 0.0017 | 0.5268 ± 0.0024 |
| 1, 8, odd | 4,732 | 38 + 14 | 0.5956 ± 0.0011 | 0.5261 ± 0.0037 |
| 1, 8, even | 4,905 | 39 + 14 | 0.5958 ± 0.0011 | 0.5262 ± 0.0040 |
| 2, 7, odd | 8,153 | 17 + 6 | 0.5982 ± 0.0008 | 0.5286 ± 0.0021 |
| 2, 7, even | 8,254 | 17 + 6 | 0.5976 ± 0.0013 | 0.5288 ± 0.0020 |
| 0, 11, even | 8,662 | 4 | 0.5985 ± 0.0010 | – |
| 0, 11, odd | 9,016 | 4 | 0.6004 ± 0.0017 | – |
| 1, 9, $c=1$ | 9,386 | 20 + 5 | 0.5983 ± 0.0007 | 0.5328 ± 0.0015 |

The approach to the random value is with the size of the block. Complex and real couplings tend to different values, as time reversal requires. The small blocks with two and three derivatives are the furthest from random.

The mean conceals the lowest levels. By position above zero, in the blocks with more than a thousand states:

| Levels | Complex | Real |
|---|---:|---:|
| 1–4 | 0.457 ± 0.006 | 0.410 ± 0.008 |
| 3–7 | 0.505 ± 0.005 | 0.446 ± 0.007 |
| 6–12 | 0.541 ± 0.004 | 0.486 ± 0.005 |
| 11–22 | 0.557 ± 0.003 | 0.498 ± 0.004 |
| 21–42 | 0.581 ± 0.002 | 0.512 ± 0.003 |
| 41–82 | 0.592 ± 0.002 | 0.520 ± 0.003 |
| 81–162 | 0.597 ± 0.001 | 0.524 ± 0.002 |

This is not an effect of the edge itself. Random Hermitian matrices give 0.594 for the first four levels at a soft edge, 0.558 at a hard one, and 0.59 to 0.60 from the third level on.

There is a sharper test. If at most one of the two spaces of a pair contains BPS states, $Q$ is a matrix of shape $R\times(R+\nu)$ with $\nu$ their number. For a random matrix of this shape the ratios of the lowest eigenvalues are universal and depend on $\nu$ only. No scale and no parameter is fitted ([hardedge.py](hardedge.py), [all pairs](data/hard-edge.csv)).

| $\nu$ | Pairs × couplings | $E_1/E_2$ | Random matrix | $E_1/E_5$ | Random matrix |
|---:|---:|---:|---:|---:|---:|
| 0 | 973 | 0.581 ± 0.008 | 0.177 | 0.317 ± 0.007 | 0.020 |
| 1 | 257 | 0.657 ± 0.018 | 0.276 | 0.282 ± 0.014 | 0.043 |
| 2 | 249 | 0.593 ± 0.017 | 0.345 | 0.324 ± 0.014 | 0.068 |
| 3 | 51 | 0.786 ± 0.012 | 0.405 | 0.280 ± 0.034 | 0.094 |
| 4 | 200 | 0.584 ± 0.015 | 0.446 | 0.295 ± 0.010 | 0.116 |
| 5 | 40 | 0.348 ± 0.019 | 0.486 | 0.066 ± 0.005 | 0.139 |
| 6 | 52 | 0.687 ± 0.022 | 0.514 | 0.440 ± 0.027 | 0.160 |
| 7 | 40 | 0.282 ± 0.029 | 0.536 | 0.165 ± 0.015 | 0.179 |
| 8 | 200 | 0.673 ± 0.020 | 0.557 | 0.359 ± 0.019 | 0.197 |
| 10 | 20 | 0.565 ± 0.042 | 0.599 | 0.340 ± 0.030 | 0.233 |
| 13 | 78 | 0.683 ± 0.017 | 0.637 | 0.389 ± 0.016 | 0.277 |
| 22 | 23 | 0.358 ± 0.039 | 0.715 | 0.149 ± 0.016 | 0.373 |

With no adjacent BPS state a random $Q$ has levels arbitrarily close to zero. The actual ones stay away. The ratios do not grow with $\nu$. They differ from one pair to the next even at equal $\nu$: at $\nu=8$ the five pairs give $E_1/E_2$ between 0.33 and 0.95, against 0.557. At $\nu=13$, in the sector (1,0,8) where fortuitous states dominate, $E_1/E_2$ is near the random value and $E_1/E_5$ is seven standard errors away. So the gap is not repulsion from the BPS states. It belongs to particular states, which are [identified here](GAP.md).

## Operators between BPS states

Another criterion for chaos in a degenerate space is the spectrum of a [simple operator projected to it](https://arxiv.org/abs/2407.19387). The operators here count the letters $f$, $\phi_3$, $\psi_3$, or the differentiated letters.

| BPS states | Couplings | $f$ | $\phi_3$ | $\psi_3$ | Differentiated | Random matrix |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 19 | 0.431 ± 0.020 | 0.509 ± 0.036 | 0.604 ± 0.033 | 0.471 ± 0.024 | 0.598 |
| 8 | 40 | 0.495 ± 0.016 | 0.500 ± 0.019 | 0.485 ± 0.018 | 0.501 ± 0.020 | 0.596 |
| 13 | 17 | 0.523 ± 0.018 | 0.559 ± 0.024 | 0.623 ± 0.019 | 0.574 ± 0.019 | 0.597 |

Eight states are below the random value for all four operators. Thirteen are closer to it. Larger spaces are needed to decide.

## Limits

* One loop, $SU(3)$, at most three derivatives, all of one kind. No statement at strong coupling or about a gravity dual follows.
* The large blocks have fewer couplings. Errors are the scatter between couplings, which are independent. Different pairs at one coupling are not.
* At the $\mathcal N=4$ point the blocks still contain several $SU(3)$ flavour representations. Its level statistics are therefore not quoted.

Earlier work: [near-BPS spectrum of $\mathcal N=4$ Yang–Mills at one loop](https://arxiv.org/abs/2306.04673), [level statistics of $\mathcal N=4$ theory and deformations at finite rank](https://arxiv.org/abs/2011.04633), [gap of nearly BPS black holes](https://arxiv.org/abs/2203.01331). New here are the generic cubic couplings, the comparison with the BPS location, the test at the edge, and the relation of the gap to vacua.

## Replay

```
python3 -I verify.py 8          # dimensions, BPS numbers, small blocks rebuilt from the letters
g++ -O3 -march=native -fopenmp -o radial radial.cpp
python3 -I build.py ./radial out 1 7 2 -1 1 3 8          # derivatives Theta c s parity Y0 Y1
python3 -I spectrum.py out/n1T7c2p 3 8 0 20 out/n1T7c2p_a.npz
python3 -I analyse.py out; python3 -I hardedge.py out; python3 -I onset.py out; python3 -I schwarzian.py out
OPS=1 python3 -I build.py ./radial ops 1 7 2 -1 1 6 6    # then projected.py, projected_stats.py
```
`numpy` and `scipy` are required. The lowest forty levels of every pair at every coupling are in [levels.csv.gz](data/levels.csv.gz), the projected operators' eigenvalues in [projected.csv](data/projected.csv). The scripts for the origin of the gap are `loci.py`, `gap_from_loci.py`, `bound.py` and `vacua.py`.
