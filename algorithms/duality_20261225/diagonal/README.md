# Two-loop lifts from level 64 in three colours

[Formal setting](../README.md) · [Levels 62 to 66](EARLIER.md) · [Level 68](SHORT.md) · [Regular scalar slice](REGULAR.md) · [Both signs](ORDINARY.md) · [Scalar origin](ORIGIN.md) · [Least scalar power](RESIDUE.md) · [The fifteen-plet](FIFTEEN.md) · [Cartan test](THRESHOLD.md) · [Replay](#replay)

In the [ordered relative complex](../../su3_window_20261221/RANKS.md#formal-differentials) of four-dimensional $\mathcal N=4$ $SU(3)$ Yang–Mills the following second differentials have rank one. The three flavour counts are followed by the two dotted orders, the subscript counts letters and $C$ acts by minus transpose. The level is $j=2(E+J_L)$ in [physical charges](../../../guide/duality.md).

| $j$ | $C$ | Undotted source | Second target | Source dimensions, both signs unless marked |
|---:|:---:|:---:|:---:|:---:|
| [64](EARLIER.md) | $+$ | $(16,8,8;0,0)_{19}$ | $(14,6,6;2,2)_{18}$ | $113\to79\to78$ in $+$ |
| [66](EARLIER.md) | $-$ | $(17,8,8;0,0)_{20}$ | $(15,6,6;2,2)_{19}$ | $121\to87\to86$ in $-$ |
| [68](SHORT.md) | $+$ | $(18,8,8;0,0)_{21}$ | $(16,6,6;2,2)_{20}$ | $716\to682\to681$ |
| [70](DESCENT.md) | $-$ | $(19,8,8;0,0)_{22}$ | $(17,6,6;2,2)_{21}$ | $844\to810\to809$ |

The first two rows require [several threshold additions](EARLIER.md#three-adjacent-sources-and-the-exclusion-at-60). At 62 the corresponding negative-sign count is $97\to63\to63$. No lower first-closed input in this family has the specified excited block coefficient. At 64 an [odd translation](EARLIER.md#translating-the-first-obstruction) puts the possible first obstruction in a cochain degree where polynomial comparison is injective.

At 68 the [scalar-origin calculation](ORIGIN.md) gives $124$ classical inputs in the positive sign. Of these, 34 pair at first order and one at second order. The [level-38 fifteen-plet](FIFTEEN.md) supplies the last of 89 polynomial threshold survivors. The crucial homogeneous correction [extends from the diagonal](REGULAR.md) but lies outside translated quadratic products. At 70 the negative-sign dimensions are $125\to91\to90$. All [90 threshold products](PRODUCTS.md) survive to every order. The [ordinary signs](ORDINARY.md) give 592 and 719 additional survivors respectively. With the [earlier tail calculation](../../quantum_fortuity_20261224/PAIR.md) this gives rank one at the specified pair in the indicated sign at every even level starting at 64.

## Pure block restriction at 70

Choose a positive excitation $m$ of the [two-colour primary](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/README.md#the-primary) $O_m$, and put $b=6+2m$, $k=2b-7$. In the two-colour block with free centre let $t$ be the first scalar along $\operatorname{diag}(1,1,-2)$ and $w=(w_2)^1$ the first simple graviton. By [polynomial extension](../../su3_edge_20261224/EXTENSION.md) at first count $3b-5$, there is a polynomial classical cycle $U$ with
$$
 \rho_0[U]=t^k w^2 O_m,\qquad C=(-1)^k.
$$
Here $\rho_0$ is ordinary restriction in classical cohomology. The simple length $11+2m$ is odd, so the diagonal vanishes. Choose the source flavour highest by equivariant splitting on the finite undotted charge spaces.

For $Q_i$ the coefficient at order $i$ in the ordered supercharge, the first equation is $Q_0X=-Q_1 U$. Its restriction to the block is solvable by the [two-graviton theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/dressing.md). An obstruction could still come from the preceding diagonal quotient in the [polynomial comparison](../../su3_collision_20261224/POLYNOMIAL.md). We compute it by the following steps.

1. The [first-order descent identity](DESCENT.md#the-class-in-the-preceding-diagonal) expresses the entire remaining obstruction in terms of the **corrected Cartan value of the block solution**. It is independent of the polynomial extension.
2. For the last odd translate of $w^2O_m$, two independent polynomials of 74 terms [cancel exactly](BLOCK.md#the-cancellation). Undoing the translations proves zero corrected value modulo classical restrictions for $m\ge2$.
3. At $m=1$ the remaining terms come from the threshold $O_0$. Its own [corrected diagonal is nonzero](THRESHOLD.md). At the required weight all 90 threshold contributions have [zero image in the comparison](DESCENT.md#the-90-threshold-inputs). This proves the first equation also at $m=1$.

The [second-differential detector](../../collision_multiplets_20261224/PRODUCT.md#direct-contribution-and-numerical-detector) on the pure $t^k$ coefficient of the filtered restriction now applies. On the second page this restriction acts by the map induced from $\rho_0$. The two-colour coefficient has nonzero $d_2$ modulo **all** first images by the [block theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md). At $m=1$ the detector in the fundamental trace convention gives $1\,981\,808\,640$ for coefficient one. This proves
$$
 \begin{aligned}
 [Q_1U]&=0,\qquad [Q_2U+Q_1X]\ne0\text{ on }E_2,\\
 (k+b+2,b,b;0,0)_{k+b+5}
 &\longrightarrow (k+b,b-2,b-2;2,2)_{k+b+4},\\
 j&=40+12m+2k=50+20m .
 \end{aligned}
$$
The [shorter extension](SHORT.md) with a threshold adjustment gives $48+20m$. The [exact residue formula](RESIDUE.md) gives the adjustment at every excitation and proves that the pure restriction needs the additional scalar. For the pure restrictions here the levels are $70,90,110,\ldots$. No minimum over all operators is inferred. The [direct cubic at 72](../../su3_edge_20261224/CUBIC.md) tests the additional assertion $Q_0Q_2U\ne0$ on specified factored representatives. The argument here detects the sum of the direct and iterated terms.

## Polarization

The [earlier adjusted sources](EARLIER.md#every-positive-excitation) start at 64 for the first excitation and $42+20m$ at $m\ge2$. Polarizing the two gravitons together with the scalar spectators gives the following [independent images](EARLIER.md#flavour-counts) before odd translations.

| $m=1$ | $k$ | Independent second images |
|---:|---:|---:|
| 64 | 6 | 45 |
| 66 | 7 | 55 |
| 68 | 8 | 270 |
| 70 | 9 | 330 |
| 72 | 10 | 396 |
| 74 | 11 | 468 |
| 76 | 12 | 546 |

Each row gives further factors $3,3,1$ at level increments $2,4,6$. The [separate direct test at 76](../finite/TWO.md) still applies to its specified products.

## Replay

Run with Python 3.11 or later, NumPy, python-flint and assertions enabled from this directory.

~~~sh
python3 -Bu check.py
python3 -Bu cone.py
set -eo pipefail
python3 -Bu regular.py | diff -u regular.txt -
for name in comparison earlier
do
    echo "$name.py"
    python3 -Bu "$name.py"
done | diff -u earlier.txt -
for name in insertion graphs residue
do
    echo "$name.py"
    python3 -Bu "$name.py"
done | diff -u residues.txt -
for name in origin products fifteen
do
    echo "$name.py"
    python3 -Bu "$name.py"
done | diff -u endpoint.txt -
~~~

[check.py](check.py) uses only the standard library and [the component rules](components.py). [cone.py](cone.py) regenerates the three-colour matrices. [checks.txt](checks.txt) gives their deterministic output. The [additional output](endpoint.txt) checks both source dimensions, the products and the discriminant. The optional [readback](extract.py) compares the supplied diagonal polynomial with the pinned diagram calculation using that repository's dependencies. The second differential and the existence of the block primitive use the linked tower theorems.
