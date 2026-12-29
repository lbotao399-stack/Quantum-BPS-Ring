# Supersymmetry breaking as exactness of the unit

[Main result](README.md) · [Confinement](CONFINEMENT.md) · [Algebra](unit.py)

A supersymmetric vacuum gives a nonzero functional on the cohomology of the supercharge with $\langle1\rangle=1$. If $1=\{Q,\Lambda\}$ for a gauge-invariant local operator, there is **no supersymmetric vacuum**, and the whole cohomology is zero. It is the strongest possible lift. The order at which it occurs separates known mechanisms.

| Theory | Primitive of the unit | Order |
|---|---|---|
| O'Raifeartaigh, $W=fX+m\phi_1\phi_2+\tfrac h2X\phi_1^2$ | $1=\tfrac1f\big(F_X-\tfrac{h\phi_1}{2m}F_{\phi_2}\big)$ | tree |
| [$SU(2)$](https://arxiv.org/abs/hep-th/9602180) with [four doublets and six singlets](https://arxiv.org/abs/hep-th/9603158), $W=\lambda S^{ij}M_{ij}$ | $\Lambda^4=\operatorname{Pf}M-(\operatorname{Pf}M-\Lambda^4)$ | tree for the first term, one instanton for the second |
| $SU(5)$ with $\bar5+10$ | $S=\{Q,\cdot\}$ from the Konishi relation, then $S^2\Phi=c\Lambda^{13}$ | one loop and one instanton, **if** $c\ne0$ |

Here $F_\phi=\partial W/\partial\phi$ is exact. In the second row neither term is the unit alone. The two differentials act on different operators, and their combination is the unit. In the last row $\Phi$ is the invariant $10^3\,\bar5\,W_\alpha W^\alpha$ of dimension seven, and the dimension of $S^2\Phi$ matches $\Lambda^{13}$. A correlator of this type was calculated by [Meurice and Veneziano](https://doi.org/10.1016/0370-2693(84)90561-6). The table uses its nonzero value as an input and does not check it.

[unit.py](unit.py) verifies the first two identities, and as a control finds a proper ideal for massive $SU(2)$ with four doublets, with $S^2=\Lambda^4\mu_1\mu_2$ and two vacua.

An exact unit does not distinguish a vacuum with broken supersymmetry from a runaway. Massless $SU(N)$ theories with fewer flavours than colours have an exact unit and no vacuum. A second criterion for the potential at large fields is needed there.
