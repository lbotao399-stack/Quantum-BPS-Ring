# BPS states as a vector bundle over the conformal manifold

[Bundle](#the-bundle) · [Sum rule](#sum-rule) · [Large charge](#large-charge) · [Monotone and fortuitous](#monotone-and-fortuitous-states) · [Berry curvature](#berry-curvature) · [Checks](receipt.txt)

At one loop the supercharge of the $SU(3)$ theory is linear and holomorphic in the Leigh–Strassler couplings. The BPS states therefore form a holomorphic vector bundle over the conformal manifold $\mathbb{CP}^2$. This gives two handles on charges where fortuitous states dominate.

* **Topology.** The first Chern number of the bundle follows from the index with one more fugacity, at any charge and without enumeration. The difference counts the couplings where [light states become BPS](../near_bps_spectrum_20261230/GAP.md).
* **Geometry.** The [Berry curvature of BPS states](https://arxiv.org/abs/2604.23287) has been proposed as a test of black-hole chaos. Here it is computed for 1/16-BPS states, separately for monotone and fortuitous ones.

## The bundle

Let $v=(\kappa,\sqrt{5/18}\,h_1,\sqrt{5/9}\,h_0)$, $|v|=1$, and $Q=\sum_t v_tQ_t+Q_{\rm gauge}$ as in the [spectrum note](../near_bps_spectrum_20261230/README.md). The operator
$$
G=-(N_\psi+N_f),\qquad [G,Q_t]=Q_t,\qquad [G,Q_{\rm gauge}]=0
$$
is not conserved. It turns the complex at fixed charges into a complex of bundles $\bigoplus_g C^{Y,g}\otimes\mathcal O(g)$ over $\mathbb{CP}^2$. Rotating the common phase of the couplings is undone by $G$. With $P$ the projector on BPS states and unit tangent vectors $e,e'\perp v$, the curvature of the induced metric is
$$
F_{e\bar e'}=\langle e',e\rangle\,PGP-u_{e'}^\dagger u_e+w_e^\dagger w_{e'},\qquad u_e=Q^{+}Q_eP,\quad w_e=(Q^{+})^\dagger Q_e^\dagger P,
$$
where $Q_e=\sum_t e_tQ_t$ and $Q^+$ is the pseudoinverse. Both corrections are sums over the non-BPS levels weighted by $1/E$.

## Sum rule

Let $b_Y$ and $d_Y$ be the rank and the degree of the BPS bundle at $Y$ letters. On a line of couplings $\ell\subset\mathbb{CP}^2$ let $\tau_{Y+1}(\ell)$ be the total order of vanishing of the singular values of $Q:Y\to Y+1$. An ordinary extra BPS state, with $E\propto d^2$, has order one. Additivity of the Chern class gives
$$
\boxed{\quad\sum_Y(-1)^Y\Bigl(d_Y+\sum_\ell\tau_Y(\ell)\Bigr)=c_1\equiv\operatorname{Tr}\,(-1)^Y G ,\quad}
$$
with the trace over all words. The sum over $\ell$ runs over all lines where the rank drops. A curve of higher degree would count with its degree.

The left side is computed numerically. $d_Y$ is the curvature integrated over a random $\mathbb{CP}^1$. $\tau$ comes from the singular values near each line. The lines are the [thirteen with a vacuum moduli space](../near_bps_spectrum_20261230/GAP.md) and four more described below. The right side is an integer known from characters.

| Derivatives, $\Theta$, block | Ranks $b_Y$ | Degrees $d_Y$ | Orders $\tau_Y$ | Sum | $c_1$ |
|---|---|---|---|---:|---:|
| 0, 4, even | 4: 3 | 4: 5 | 4: 1 | 6 | 6 |
| 0, 5, odd | – | – | 4: 1, 5: 4 | -3 | -3 |
| 0, 6, odd, $c=0$ | 4: 1 | 4: -5 | 5: 4 | -9 | -9 |
| 0, 6, even, $c=0$ | 6: 3 | 6: 16 | 6: 5 | 21 | 21 |
| 0, 6, $c=1$ | – | – | 6: 7 | 7 | 7 |
| 0, 7, odd | 5: 4 | 5: -16 | 6: 2, 7: 4 | 14 | 14 |
| 0, 7, even | 5: 1 | 5: -5 | 6: 1, 7: 22 | -16 | -16 |
| 0, 8, odd | 6: 4 | 6: -8 | 7: 5, 8: 5 | -8 | -8 |
| 0, 8, even | – | – | 6: 4, 8: 40 | 44 | 44 |
| 0, 9, odd, $c=0$ | 7: 4 | 7: -4 | 7: 1, 8: 5, 9: 4 | 4 | 4 |
| 0, 9, even, $c=0$ | – | – | 9: 30 | -30 | -30 |
| 0, 9, $c=1$ | 7: 2 | 7: -2 | 7: 2, 8: 5, 9: 7 | -2 | -2 |
| 1, 4, odd | 4: 3, 5: 2 | 4: 0, 5: 6 | 5: 5 | -11 | -11 |
| 1, 4, even | 4: 5 | 4: 5 | 4: 1, 5: 4 | 2 | 2 |
| 1, 5, odd | 6: 2 | 6: 11 | 4: 1, 5: 12, 6: 4 | 4 | 4 |
| 1, 5, even | 4: 2, 5: 5 | 4: -2, 5: 8 | 5: 16, 6: 4 | -22 | -22 |
| 1, 6, odd, $c=0$ | 4: 1, 7: 1 | 4: -5, 7: 10 | 5: 4, 6: 4, 7: 5 | -20 | -20 |
| 1, 6, even, $c=0$ | 5: 5, 6: 3 | 5: -18, 6: 16 | 5: 4, 6: 6 | 36 | 36 |
| 1, 6, $c=1$ | 5: 1 | 5: -12 | 5: 2, 6: 12, 7: 12 | 10 | 10 |
| 1, 7, odd | 5: 4, 6: 2 | 5: -16, 6: -8 | 6: 6, 7: 26, 8: 30 | 18 | 18 |
| 1, 7, even | 5: 1, 6: 8 | 5: -5, 6: -31 | 6: 4, 7: 54, 8: 8 | -68 | -68 |
| 2, 4, odd | 4: 5, 5: 8, 6: 1 | 4: -1, 5: 11, 6: 2 | 5: 9 | -19 | -19 |
| 2, 4, even | 4: 11, 5: 2 | 4: 5, 5: 2 | 4: 1, 5: 8 | -4 | -4 |
| 2, 5, odd | 5: 1, 6: 9 | 5: 0, 6: 30 | 4: 1, 5: 20, 6: 14, 7: 4 | 21 | 21 |
| 2, 5, even | 4: 4, 5: 9, 6: 3 | 4: -4, 5: 10, 6: 9 | 5: 24, 6: 13, 7: 8 | -24 | -24 |
| 3, 4, odd | 4: 9, 5: 14, 6: 5 | 4: -2, 5: 16, 6: 6 | 5: 13 | -25 | -25 |
| 3, 4, even | 4: 13, 5: 4, 6: 8 | 4: 5, 5: 4, 6: 9 | 4: 1, 5: 12 | -1 | -1 |

The degrees come out as integers to the accuracy shown in the [data](data/sum-rule.csv), $10^{-14}$ at best. Consequences:

* **The rule found new lines.** With the thirteen known lines it failed by one in the block (1,0,6), $c=1$. A search which assumes nothing about the position solves the matrix pencil of $Q$ on a random $\mathbb{CP}^1$ ([pencil.py](pencil.py)). It found one more coupling there. Eight random lines put it on $h_1=h_0$ to $10^{-13}$. This is where the cubic $h$ is again a sum of three cubes, with $\kappa$ arbitrary. The discrete flavour group gives four such lines, $h_0=0$ and $h_1=\omega^jh_0$. There is **no vacuum moduli space** there. Minimizing F- and D-terms over all traceless matrices of unit norm gives 0.07 and 0.10 on two of these lines, 0.18 at a generic coupling, and $10^{-14}$ on one line of each of the three older kinds ([novacuum.py](novacuum.py)). The state becomes BPS by another mechanism, at a point of enhanced discrete symmetry.
* **Seventeen lines suffice in these blocks.** The pencil finds no other rank drop in the 28 blocks searched, and the rule closes. The new lines contribute only for $c=1$, in (1,0,6) and (2,0,6).
* **Double zeros.** The rule fails by one in the block (0,6), $c=1$ if every extra state is counted once. One singular value there vanishes to second order, so the level behaves as $E\propto d^4$. The block (0,8) even has four.
* **Light states without BPS states.** In blocks with no BPS state at a generic coupling the rule reads $\sum(-1)^Y\tau_Y=c_1$. The index then forces couplings with extra BPS states, and light levels near them.

## Large charge

The generating function of $c_1$ is the derivative at $u=1$ of the index with $\psi\to\psi/u$, $f\to f/u$. In the colour integral this inserts
$$
\sum_{k\ge1}\frac{3t^{2k}-t^{3k}}{(1-p^k)(1-q^k)}\,\chi_{\rm adj}(U^k),
$$
where $t$ counts $\Theta$ (signs for the grading by $(-1)^Y$ are in [c1.cpp](c1.cpp)). The result agrees with the sum over blocks in every complete sector and is an integer to $10^{-4}$ in all 2,197 sectors through level 72 ([table](data/chern-su3-72.csv.gz)).

| $(n_+,n_-,\Theta)$ | Level | Index $W$ | $c_1$ | $c_1/W$ |
|---|---:|---:|---:|---:|
| (1,0,8) | 19 | -39 | 60 | -1.5 |
| (1,0,9) | 21 | -105 | 653 | -6.2 |
| (2,0,8) | 22 | -186 | 879 | -4.7 |
| (1,1,11) | 28 | -891 | 3,432 | -3.9 |
| (2,2,18) | 48 | -192,893 | 2,241,172 | -11.6 |
| (3,3,15) | 48 | 13,943 | -4,346,452 | -311.7 |
| (3,3,16) | 50 | -1,495,272 | 11,076,336 | -7.4 |
| (4,4,22) | 68 | -27,835,062 | -649,246,101 | 23.3 |
| (4,4,23) | 70 | -271,496,457 | 2,995,463,805 | -11.0 |
| (4,4,24) | 72 | -44,812,787 | 2,358,735,182 | -52.6 |

Where the index is small by cancellation, $c_1$ is not. The saddle explains this. With $W\simeq\operatorname{Re}Ae^{i\varphi}$ one has $c_1\simeq\operatorname{Re}\langle G\rangle Ae^{i\varphi}$ and the saddle value $\langle G\rangle$ is complex. Its size grows like $j^{2/3}$:

| Level | $\langle G\rangle/j^{2/3}$ at the saddle | $\ln\lvert W\rvert/j^{2/3}$, leading exponent |
|---:|---:|---:|
| $10^4$ | −0.598 − 0.380 i | 2.386 |
| $10^5$ | −0.660 − 0.383 i | 2.508 |
| $10^6$ | −0.697 − 0.389 i | 2.566 |
| $10^7$ | −0.718 − 0.391 i | 2.593 |
| $\infty$ | −0.746 − 0.402 i | 2.616 |

The limit follows from the expansion of the integrand at a cube root of unity, with $\omega=e^{2\pi i/3}$ and $c=32\pi^3/243$:
$$
\langle G\rangle\to\frac89\Bigl(3\operatorname{Li}_2(\omega)-\frac{\pi^2}6\Bigr)\frac{e^{i\pi/3}}{(2c)^{2/3}}\,j^{2/3}=-(0.746+0.402\,i)\,j^{2/3},\qquad \ln|W|\to2.616\,j^{2/3}.
$$
The table is the saddle of the exact colour integral ([asymptotics.py](asymptotics.py)).

The real part is the mean of $G$. The imaginary part is a phase. It says that the preferred number of letters $Y_*$ moves with the new fugacity. Near a zero of the index the bundles at two neighbouring $Y$ have nearly equal ranks but different first Chern classes, or many light states exist, or both. At $(3,3,15)$ the index is 13,943 and $c_1$ is $-4{,}346{,}452$.

## Monotone and fortuitous states

The universal complex of multi-traces, with the colour number set to three only in the trace parts, is built explicitly ([formal.py](formal.py)). Its cocycles are evaluated on matrices and projected to the BPS space ([mix.py](mix.py)). Their span is the monotone subspace. The rest is taken orthogonal to it.

| Block, $Y$ | Monotone | Fortuitous | Singular values, last kept and first dropped |
|---|---:|---:|---:|
| 1, 7, even, 6 | 4 | 4 | 6 / 2e-09 |
| 1, 8, even, 7 | 2 | 11 | 10 / 2e-09 |
| 1, 8, odd, 7 | 0 | 6 | – / 3e-09 |
| 2, 7, even, 7 | 10 | 5 | 30 / 2e-09 |
| 2, 7, odd, 7 | 4 | 6 | 25 / 3e-09 |

The dimensions agree with the [universal count](../black_hole_window_20261229/README.md).

**A simple operator recognizes them.** Project $N=N_\psi+N_f$ to the BPS states. It is not fixed by the charges, since $N_\psi+2N_f-N_{\partial c}=\Theta-Y$. In the sector (2,0,7) with $Y=7$ its 25 eigenvalues form two groups, near 0 and near 1, at every coupling.

| Block | Eigenvalues of $N$ at the first coupling | Weight in the monotone subspace |
|---|---|---|
| 2, 7, even, 7 | 0.07, 0.14, 0.18, 0.21, 0.26, 0.31, 0.35, 0.37, 0.43, 0.49, 0.99, 1.01, 1.02, 1.06, 1.15 | 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 0.00, 0.00, 0.00, 0.00, 0.00 |
| 2, 7, odd, 7 | 0.13, 0.23, 0.97, 0.99, 1.02, 1.05, 1.09, 1.14, 1.16, 1.29 | 1.00, 1.00, 0.35, 0.62, 0.31, 0.18, 0.05, 0.09, 0.13, 0.26 |

All fortuitous states lie in the upper group. In the even block the separation is exact to the digits shown. The [bootstrap of BPS states](https://arxiv.org/abs/2611.13097) asks for an operator of this kind. The spread between couplings is a few percent. The two groups are separated by the charge $G$ of the leading term. The upper group contains monotone states too, so the value of $N$ alone is not a criterion.

## Berry curvature

Medians over 20 to 40 couplings, averaged over two tangent directions. *Off-diagonal* is the root mean square matrix element of $F_{e\bar e}$ between two different states in orthonormal bases adapted to the two subspaces.

| Block, $Y$ | Couplings | Monotone–monotone | Fortuitous–fortuitous | Between |
|---|---:|---:|---:|---:|
| 1, 7, even, 6 | 40 | 0.45 | 1.84 | 0.61 |
| 1, 8, even, 7 | 20 | 0.13 | 1.10 | 0.47 |
| 1, 8, odd, 7 | 40 | – | 1.13 | – |
| 2, 7, even, 7 | 20 | 0.70 | 1.16 | 0.30 |
| 2, 7, odd, 7 | 20 | 0.39 | 1.56 | 0.19 |

* The two kinds **do mix** under transport around the conformal manifold.
* The off-diagonal curvature is largest within the fortuitous block.
* **The sign of the curvature separates them.** The table gives the median over couplings of the mean curvature in each block, averaged over directions. In 99 of 100 couplings where both kinds are present the fortuitous mean is below the monotone one. The most negative eigenvalues of $F$ belong to fortuitous states and the most positive ones to monotone states. Blocks of one kind follow the same rule: the median is −3.8 for the ten fortuitous primaries of (1,0,9), $c=1$, and +0.6 for the primaries of (3,0,5) odd with $Y=6$, which are monotone up to one state in 45.

| Block, $Y$ | Mean curvature, monotone | Mean curvature, fortuitous |
|---|---:|---:|
| 1, 7, even, 6 | -0.49 | -6.86 |
| 1, 8, even, 7 | 1.36 | -2.00 |
| 1, 8, odd, 7 | – | -2.76 |
| 2, 7, even, 7 | 3.07 | -3.31 |
| 2, 7, odd, 7 | 3.27 | -5.42 |

The reason is visible in the formula for $F$. The term $-u^\dagger u$ measures how much a state must be corrected to stay closed when the coupling changes. In the block (1,0,7) its median is 6.9 for fortuitous and 1.1 for monotone states, in (1,0,8) 4.2 and 1.8. The term $w^\dagger w$ is similar for both. Monotone states are closed by formal identities for traces. Fortuitous states are closed only by relations at finite $N$, and these must be used differently at every coupling.

Ratio of consecutive spacings (random Hermitian 0.60, independent levels 0.386):

| Block, $Y$ | States | Curvature | Projected $N$ |
|---|---|---:|---:|
| 1, 7, even, 6 | 4 monotone | 0.38 ± 0.02 | 0.37 ± 0.02 |
| 2, 7, odd, 7 | 4 monotone | 0.37 ± 0.02 | 0.08 ± 0.01 |
| 2, 7, even, 7 | 10 monotone | 0.51 ± 0.01 | 0.55 ± 0.03 |
| 3, 5, odd, 6 | 22 monotone | 0.48 ± 0.01 | 0.48 ± 0.01 |
| 1, 7, even, 6 | 4 fortuitous | 0.51 ± 0.02 | 0.51 ± 0.03 |
| 2, 7, even, 7 | 5 fortuitous | 0.54 ± 0.02 | 0.48 ± 0.03 |
| 1, 8, odd, 7 | 6 fortuitous | 0.49 ± 0.02 | 0.51 ± 0.02 |
| 2, 7, odd, 7 | 6 fortuitous | 0.55 ± 0.02 | 0.61 ± 0.02 |
| 1, 9, $c=1$, 7 | 10 fortuitous | 0.53 ± 0.02 | 0.52 ± 0.02 |
| 1, 8, even, 7 | 11 fortuitous | 0.53 ± 0.02 | 0.58 ± 0.02 |

The fortuitous levels repel, but less than those of a random matrix, for the curvature and for the projected number operator. The monotone ones are nearer to independent levels, or to a regular sequence where symmetric. The spaces are small. This is evidence for a difference between the kinds, not for strong chaos.

## Limits

* The BPS states have small energy denominators near the special lines. The degrees of (2,0,6), $c=1$ did not converge and are not listed.
* One loop, $SU(3)$, derivatives of one kind. The metric is that of the free radial theory. The curvature is that of the one-loop problem on the space of couplings divided by phases, not the full conformal perturbation theory.
* Completeness of the seventeen lines is shown for the blocks in the table, not for all charges.
* Level ratios of small spaces fluctuate. Couplings are independent, the two directions at one coupling are not. Errors count couplings only.

## Replay

```
g++ -O3 -march=native -fopenmp -o radial radial.cpp
python3 -I ../near_bps_spectrum_20261230/build.py ./radial out 0 7 2 -1 1 3 7            # derivatives Theta c s parity Y0 Y1
python3 -I degree.py out/n0T7c2p 3 7 24 30                 # sum rule; pencil.py finds all lines
python3 -I formal.py 1 7 2 6 f17.pkl                       # universal complex
g++ -O3 -march=native -fopenmp -o c1 c1.cpp && ./c1 72 256 0.40 0.545   # index and Chern number
python3 -I verify.py                                       # one minute
```
