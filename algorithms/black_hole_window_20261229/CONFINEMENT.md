# What the index says about lifting by confinement

[Main result](README.md) · [Exact units](UNIT.md) · [Calculation](theta.py) · [Lattice programme](https://github.com/lbotao399-stack/AI-attempts-on-constructing-SUSY-gauge-theory/pull/1573)

In pure $\mathcal N=1$ $SU(N)$ gauge theory the chiral ring of the confined theory has the $N$ classes $1,S,\ldots,S^{N-1}$. The perturbative holomorphic cohomology is infinite. Instantons must remove the rest. The index fixes part of the bookkeeping.

## All states seen by the index are bosons

With $x=pq$ and coroot lattice $Q^\vee$,
$$
 I_N=\sum_{\beta\in Q^\vee}x^{\,N|\beta|^2/2+(\rho,\beta)} .
$$
This is a [known formula](https://arxiv.org/abs/2511.08468). For two colours it is [(146) of Budzik, Gaiotto, Kulp, Williams, Wu and Yu](https://arxiv.org/abs/2306.01039). [theta.py](theta.py) compares it with a direct projection to singlets, for $SU(2)$ through $p^7q^7$ and for $SU(3)$ through $p^4q^4$. Every coefficient is nonnegative, and $x^k$ with $k<N$ appears as many times as there are partitions of $k$. For $SU(3)$ it starts $1+x+2x^2+2x^4+x^5+2x^6+\cdots$.

A $k$-instanton term lowers both derivative weights by $Nk$ in the one-loop-exact anomaly and preserves the weight only modulo $N$. The index per residue class then diverges and gives no contradiction with $N$ surviving classes. Since a differential changes statistics, two states counted by $I_N$ **cannot pair with each other**. Each unwanted one needs a partner of odd fermion number in a hidden pair of the perturbative cohomology, at a weight differing by a multiple of $N$.

## Two colours

The unwanted classes start with $x^3$. Its partner has to be a hidden fermion at $x^{5},x^7,\ldots$, since below that there is none. [Budzik et al.](https://arxiv.org/abs/2306.01039) found the first hidden pair at $x^5$ on the one-loop page. The [complete perturbative charge](https://github.com/lbotao399-stack/AI-attempts-on-constructing-SUSY-gauge-theory/blob/main/n1/research/overlap_quantum_supercharge_rigidity_20261229/cohomology.md) leaves exactly that pair, a boson with two ghosts and a fermion with five. A one-instanton map from this fermion to the class at $x^3$ has the required quantum numbers. The boson at $x^5$ is then left and needs a further hidden fermion. Thus instantons can remove everything only through an **infinite chain of hidden pairs**. This is a consequence of statistics and assumes the expected final answer. The coefficient of the one-instanton map has not been calculated.

## Three colours

At $x^2$ one of the two bosons is odd under charge conjugation, $d_{abc}$ contracted with the antifield and two differentiated ghosts. Its partner must be an odd fermion at $x^{2+3k}$. The derivative-only part of the $SU(3)$ tree cohomology has one candidate with seven letters at $x^5$. Survival under the loop terms of the pure theory is open.
