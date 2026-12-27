# A simple zero of a mixed product in three colours

[Question](RESTRICTION_TEST.md) · [Independent counts](compact.py) · [Cartan line](LINE.md) · [Full multiplication](README.md)

In four-dimensional $\mathcal N=4$ super Yang–Mills with $SU(3)$ take negative charge conjugation, right spin zero and $2J_L=5$. Use $j=2(E+J_L)$ with radial energy $E$. The three entries in the table are the highest weights of $R_i+J_L$ with $R_i$ the internal charges. Mark the quadratic and cubic scalar traces, their short descendants and their products.

| $j$ | Weight | Flavour Dynkin labels | All copies | Marked copies | Marked Cartan rank |
|---:|---|---|---:|---:|---:|
| 30 | $(7,4,4)$ | $(3,0)$ | 560 | 559 | 559 |
| 34 | $(8,5,4)$ | $(3,1)$ | 3,149 | 3,148 | 3,148 |

Multiply by the six quadratic scalars and project to the indicated output. The compact tensor product contains this representation once. **On multiplicities the rank goes from 559 at tree level to 560 after one division.** The $(3,1)$ representation has dimension $4\cdot2\cdot6/2=24$. On components the image grows from $13\,416$ to $13\,440$. The extra direction lies inside the marked algebra. The cohomology dimensions do not change.

This holds for the ordered product. The last section gives the finite-coupling version under the specified weak and chiral inputs.

## The complete source

[Branching](../../su3_primary_20261220/census.py) takes the dotted singlet by subtracting the adjacent weight after two vertical strips. Independently [compact.py](compact.py) alternates the six flavour shifts by the Weyl vector $(2,1,0)$ on the [native weights](../../su3_window_20261221/level35/data/su3-35.csv.gz) and subtracts the dotted weight one. With the letter count $Y$ as a subscript the two answers are
$$
 \begin{aligned}
 560&=327_{7}+232_{9}+1_{10},\\
 3\,149&=2\,606_{9}+1_{10}+542_{11}.
 \end{aligned}
$$
The ten-letter contribution on each row comes from $GDD_{10}$, using $A=1,B=2,\ldots$ in the transposed Taylor diagrams. The source is the [known level-30 class R-007](../../../nonperturbative-lift/contributions/dot-r007-exact-input/README.md), in a sign opposite to the trace sign at that length. It has no tree Cartan value. The other source copies have independent diagonal polynomials. The tree product of the ten-letter class in this channel is zero because $HED_{12}$ has no negative class. This includes the possibility that the product cochain is a nonzero split boundary.

## Multiplication after compact projection

Write $L_{11}=\operatorname{Tr}x_1^2/2$ and $L_{12}=\operatorname{Tr}(x_1x_2)/2$ for the corresponding components of the polarized quadratic. Let $E_{21}$ replace one flavour 1 by flavour 2 on all slots, including those on higher jets. On a highest vector $f$ of flavour $(3,0)$ the projection is represented by
$$
 3L_{12}f-L_{11}E_{21}f .
$$
Indeed $E_{12}L_{12}=L_{11}$ and $E_{12}E_{21}f=3f$. The other simple raising kills both terms.

This map is injective on polynomial Cartan values. In two Cartan directions the two factors of the binary quadratic $L_{11}$ are distinct, and neither divides $L_{12}$ by nondegeneracy of the bilinear form. The jet algebra is free over the even scalar polynomials, including for each exterior word. If the projection vanishes and $f=L_{11}^d h$ then
$$
 (3-2d)L_{12}h=L_{11}E_{21}h .
$$
For every integer $d\ge0$ the first coefficient is nonzero. Hence $L_{11}$ divides $h$. Starting at zero gives divisibility by every power and $f=0$. This proves the 559 independent tree columns. It also tests arbitrary marked changes at the complete compact source, with no restriction to lowest centralizer primaries.

## The missing column

Use a regular ordered lift of R-007. The [state calculation](../../su3_window_20261221/level35/PARTNERS.md) and the lower windows leave the two state spaces free, with their full tree reductions. Use the [corrected Cartan homomorphism](../../centralizer_20261222/RANK.md#products-and-divisibility). Its value on the lift starts at positive order. The first coefficient at nine letters is outside the Cartan image of the entire tree source.

To see this, keep the coefficient of $t^3$ on the double-eigenvalue block $\operatorname{diag}(t,t,-2t)$. The undotted simple part is a nonzero multiple of the simple threshold class $O_0$. Its [tree dual pairing](../../quantum_fortuity_20261224/BRANE.md#survival-and-the-obstruction-to-stable-rank) is $31\,104\,\mathrm i$. If the coefficient of $O_0$ is $a$, in the [tilded block coordinates](../diagonal/THRESHOLD.md) the functional $\lambda$ on the first diagonal correction gives
$$
 \lambda(\delta_0 X+\delta_1 aO_0)
       =-5120a-5120a=-10\,240a\ne0 .
$$
Here $\delta_0,\delta_1$ are the tree and first restriction, and $X$ is the corresponding solution of the first charge equation. The transpose identity on 422 possible inputs kills the freedom in $X$. The same functional kills the nine-letter tree values after extracting this central monomial. The [transitivity argument](../diagonal/THRESHOLD.md#reading-a-collision-coefficient-on-the-full-diagonal) works on cohomology, including changes of representatives. The number in the equation uses the block convention. No equality of an absolute operator normalization between ranks is needed.

In the projected product remove the tree boundary by the **full** charge on a primitive. The resulting class is divisible by $\hbar$. The diagonal of its first divided reduction is exactly the compact projection of the quadratic times the first diagonal value of the input. This follows by multiplicativity, since the leading input restriction vanishes. If this reduction belonged to the old 559-dimensional image, take a tree preimage. By the polynomial injectivity just proved, its nine-letter diagonal would have to be the first corrected input diagonal. The functional forbids that equality. Thus the elementary divisors of the projected map have orders
$$
 \underbrace{0,\ldots,0}_{559},\quad 1 .
$$
Only the order-one comparison was needed. Multiplication by the quadratic without compact projection also has tree components in other channels.

## Physical inference

Use the [weak state and product assumptions](../../quantum_fortuity_20261224/CUSP.md#physical-inputs) and the [current](../connection/README.md) and [separated maximal-loss comparison](../connection/TREES.md) through first order. More explicitly take the divided charge $(4\pi/g)Q$ with $g=g_{\rm YM}$ to be the split $Q_0$ plus $g$ times the prescribed nonzero multiple of $Q_1$ with remainder $o(g)$. Require the separated product through the same order with matching coefficient in the length-loss-one projection. Here $o(g)/g$ tends to zero in the finite graph norm. Use the same homogeneous weak frames for the cochains. This argument requires no perturbative identification of a physical Cartan map.

Contract the split pairs by fixed unit minors. The remaining charge on the split cohomology vanishes because the state dimensions have not fallen. In these frames differentiate the product using **both** input inclusions and the output projection. On the ten-letter input and the quadratic the output of length eleven gets exactly the first ordered correction times the same nonzero multiplier. Indeed the two corrections to the inclusions solve the first charge equation, and the projection correction subtracts that charge on the preimage of the leading boundary. The direct product correction loses one letter. A homogeneous first-order source change adds an old column. The scalar at its chosen flavour is unique, and an output frame change on the zero tree column contributes zero. This proves a nonzero first coefficient of a 560-row minor. The rank is 560 for sufficiently small nonzero coupling on the weak ray.

For generic coupling use the [chiral cluster and product assumptions](../interior/CHIRAL.md#products), with the rotations and charge conjugation respected. Apply the minor argument to the **entire compact map**. The common scalar on the quadratic is irrelevant to rank. No variation law for an orthogonal primary representative is needed. The new component is marked because a lowest source times the scalar in this channel has only marked lowest outputs by the [character calculation](LINE.md), and all other inputs differ by marked additions.
