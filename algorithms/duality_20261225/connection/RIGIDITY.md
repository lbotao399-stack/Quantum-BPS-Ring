# How many loop orders can a marked product require?

[Prediction](FOREST_TEST.md) · [Last term and its split](SHARP.md) · [Coplanar products](PLANE.md) · [Exact checks](LAST_CHECKS.md) · [Binary kernels](BINARY.md)

Use the ordered relative $\mathcal N=4$ theory, its odd field $C$ and the [single-graviton representatives](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L4266-L4298). Use the given product $\star$ and loop variable $\hbar$, before passing to cohomology. For any binary bracketing of $m\ge2$ such representatives,
$$
 \deg_{\hbar}\big(G_1\star\cdots\star G_m\big)\le 2m-3 .
$$
If their polarized flavour directions lie in a common plane, the bound is $m-1$. It refers to the differentiated direction in each trace. Translations transverse to that plane are allowed. Neither bound depends on colour, lengths of the traces or dotted derivatives.

Both bounds are **sharp** even at [fixed colour](FIXED.md), for instance at $SU(3),SO(7)$ and $Sp(3)$. In [the three-direction family](SHARP.md) and [the planar family](PLANE.md) the top coefficient has nonzero classical split. Consequently, with the preceding coefficients held fixed, a correction of that order is necessary even to close the cochain. The product of protected inputs has a full closed representative by the two-input identity. The result concerns the order of a chosen lift of a product. It supplies no nonzero induced differential on that product.

## Counting odd factors in a component

At every binary node use the [disjoint trees](MOMENTS.md#a-tree-with-fixed-potentials-at-the-ends). Unfold the contractions, retaining the original trace vertices and the cubic interaction vertices. Erase all auxiliary edges. A later contraction with a survivor from an earlier vertex ends at that vertex. Indeed one can keep the earlier Berezin integration to the end. The later contraction acts on the remaining field, inserting the odd delta function at its argument. Coefficient extraction on that field followed by contraction gives exactly the same result by Taylor expansion of the delta function. The same substitution for even displacements inserts the corresponding spoke current on any previously differentiated slot. This describes the graph before setting any of the odd coordinates equal.

Consider a connected component containing some edges. Let $s$ count its original traces, $n$ its cubic vertices, $h$ the number of these of final valence three. Each individual tree added at a binary multiplication is connected, so all its edges belong to the same final component. It contributes twice its number of cubic vertices in physical edges. Thus the component has $2n$ edges. Each cubic has final valence two or three. If $d_i$ are the incidence counts at the original traces, then
$$
 \sum_{\substack{i\\\text{original traces in the component}}}d_i
   =4n-2n-h=2n-h .
$$
Both sides at a binary node must participate in any tree there. Its incoming legs trace back to original inputs on those two sides. Thus $s\ge2$, including when a leg uses a previously created survivor.

Write $Z_i=(z_i,\theta_i)$ for the argument of a trace with two commuting and three odd coordinates. Generate the differentiated slots from $C(Z_i+\xi_{i,e}v_i)$, taking the coefficient of one independent odd parameter $\xi_{i,e}$ per slot $e$. The common odd direction $v_i$ has three commuting flavour coefficients and two anticommuting dotted coefficients. This generates the whole hook by polarization and common translations. Only displacements on incident slots can occur in the odd edge differences.

There are three exterior linear factors per edge. In the flavour arguments absorb the displacement on one incident slot into $\theta_i$ at each original vertex and take differences of the remaining displacements with this one. All the factors together use at most three variables per vertex minus three common translations, plus $d_i-1$ relative displacements per trace. A nonzero product therefore requires
$$
 6n\le 3(s+n-1)+2n-h-s,
 \qquad n+h\le 2s-3 .
$$
The count can be imposed at generic commuting flavour coefficients. The odd dotted coefficients can multiply the exterior factors but do not occur inside them. Polynomiality then gives the same vanishing at special polarizations and after all translations and derivative extractions.

Add the bounds over the components with edges. Equality at order $2m-3$ requires one connected component containing all traces, and $h=0$. In that case there are **only triangles**, each with one cubic vertex and one spoke to each of two original traces. An internal edge of any larger tree would leave a trivalent vertex, as would a later contraction on any cubic survivor.

For coplanar flavour directions take the unused odd coordinate as in [the two-trace proof](../contour/ORDERED.md#why-cycles-disappear). In this coordinate the oriented differences sum to zero on any cycle, so the physical graph must be a forest. Now $2n\le s+n-1$ in each connected component. This proves the second bound.

## The surviving exterior factor is a rigidity determinant

At the highest possible order $2m-3$ contract each valence-two cubic to an edge $ij$ on the original traces. Integrate out its three odd coordinates by the first delta function. The second delta has arguments
$$
 \theta_i-\theta_j+\xi_{i,e}v_i-\xi_{j,e}v_j
$$
in the three flavour components. In the rest of this section $v_i$ denotes that flavour part. At independent endpoint directions two of the three rows eliminate the private displacements of the edge. The third is, up to a nonzero factor, the volume determinant
$$
 \det(v_i,v_j,\theta_i-\theta_j).
$$
This also follows by taking the coefficient of both displacements. A nonsingular change of flavour basis and individual rescalings put generic directions in the form $v_i=(p_i^1,p_i^2,1)$. Each remaining row is unchanged by adding a multiple of $v_i$ to $\theta_i$. Set its third coordinate to zero in the quotient and write $u_i=(-\theta_i^2,\theta_i^1)$. The row becomes
$$
 (p_i^1-p_j^1)(u_i^1-u_j^1)+(p_i^2-p_j^2)(u_i^2-u_j^2).
$$
These are the ordinary two-dimensional rigidity matrix rows at the points $p_i$. Equivalently the rank of all original odd differences is five times the number of edges of the contracted graph plus this row rank. Here three pivots came from a cubic coordinate triple and two from its spoke displacements.

By [Laman's theorem](https://doi.org/10.1007/BF01534980) the generic exterior factor on $2m-3$ edges is nonzero exactly when every set of $s\ge2$ vertices contains at most $2s-3$ edges. Repeated edges fail the two-vertex test. This theorem concerns the **contracted graph on the input traces**. The separate Laman condition at each original marked integral does not enforce it. At nongeneric directions use the actual rows or the original incidence system. A nonzero exterior factor can still disappear on a specified Taylor extraction, signed sum, colour contraction or current integral.
