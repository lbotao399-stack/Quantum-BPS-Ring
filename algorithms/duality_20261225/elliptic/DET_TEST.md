# A determinant on the odd columns

[Moving height](HEIGHT_TEST.md) · [Two columns](PIERI.md) · [Rank bound](WRAPPING.md)

Let $X$ consist of the contents at the bottoms of all odd columns of an even partition. Set $r=q/t$. For each splitting $X=I\sqcup J$ into equal halves, put
$$
 Z(I,J)=\frac{\prod_{x\in I,y\in J}(x-ty)(x-qy)}{\Delta(I)\Delta(J)}
 \det\left[\frac1{(x-ty)(x-qy)}\right]_{x\in I,y\in J},\qquad
 \Delta(I)=\prod_{i<j}(x_i-x_j).
$$
The order of each half cancels between the Vandermonde and the determinant. The proposed weight is
$$
 W(I,J)=Z(I,J)
 \prod_{\substack{\{x,y\}\ \mathrm{in\ the\ same\ half}}}(x-ty)(y-tx)
 \prod_{x\in I,y\in J}\frac{(y-rx)(y-tx)}{y-x}.
$$
Test whether the rank dependence left after removing complete pairs is
$$
 \frac{\sum_{I,J} W(I,J)\prod_{x\in I}(1-zx)\prod_{y\in J}(1-r z y)}
 {\sum_{I,J}W(I,J)\prod_{x\in X}(1-r z x)},\qquad z=T^2.
$$
Interpret $Z$ by polynomial continuation where needed. At two columns this specializes to the two weights already proposed. At four columns the degrees and vanishing at geometric triples suggested the displayed partition function. The general rank dependence and higher numbers of columns remain to be tested. Check the derivative against a free first-column height and the entire function against a separate finite-rank calculation. A nonzero counterexample also resolves the test.
