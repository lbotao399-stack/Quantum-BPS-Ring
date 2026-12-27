# All marked trees from their two leaf distributions

[Separated test](SEPARATION_TEST.md) · [Marked kernels](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L3765-L4058)

Root the binary tree at its sole survivor. Its leaves lie at $A$ or $B$. Test this conjecture on arbitrary shapes with arbitrary powers of the displaced spoke currents. With the auxiliary resistance fixed to one, use the leaf fractions of a unit source at the root, normalized separately over leaves of type $A,B$. At every internal vertex $v$ the two conditional fractions in its left branch should have independent beta measures in the reference simplex integral. The oriented Jacobian should insert their **difference**, once at each vertex. The remaining variables should be independent positive increments, one per internal vertex, with sum equal to the conductance. Keep orientation throughout. No absolute value is allowed in the final kernel.

In particular, for a single $n$-vertex tree, $A_v,B_v$ the numbers of leaves of each type below $v$ and $L$ denoting the left child, predict the absolute coefficient with zero displaced derivatives, after removing the common bracket and determinant factors, to be
$$
 \frac{1}{n!(n+1)!}
 \left|\prod_{\substack{v\\\mathrm{internal}}}
 \left(\frac{B_L}{B_v}-\frac{A_L}{A_v}\right)\right|.
$$
For a forest use a common angular factor and separate tree simplex factors. A balanced split should force zero without derivatives. Test the least number and distribution of derivatives that can restore a balanced tree, including trees with several such vertices. Check for the stronger possibility that the full tree kernel is governed by a signed polynomial of the two conditional leaf measures. Compare the low orders with the published reductions and verify against independent differentiated Kirchhoff solutions. Test whether this gives a general exact product algorithm without topology-specific graph moves.
