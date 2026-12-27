# Checks of the two-derivative calculation and of the twined trace

[Two-derivative test](SECOND_JET_TEST.md) · [Parity test](PARITY_TEST.md) · [Generation](SECOND.md) · [All-degree trace](PARITY.md)

Use $i,j$ for scalar degrees and $t$ for derivative degree with $p$ counted once. The corresponding Taylor tuple is $(i,j,0;t,0)$. Write $S$ for $SU(3)$, $B$ for $SO(7)$, $C$ for $USp(6)$ and $T$ for the twined $SU(3)$ character. The groups in the signed pair have the same Cartan product calculation, so [the product file](towers.txt) gives their common rows once as $B$.

## The signed slot

[relative.py](relative.py) builds the Hamiltonian difference from the two derivatives of a monomial with $F=xy$, multiplies by the allowed monomials in the distinguished variables and adds the two-column determinants from the ghost rotation. The comparison is to the kernel of substituting the two coordinates of one label for those of the other, on odd polynomials in each. All entries are integers. At total degree fourteen the source has dimension 336, substitution has rank 15, and Hamiltonians alone reach 308. The two-column operations supply the missing 13, giving rank 321. The [seven rational ranks](relative.txt) verify the deficit $d-1$ for each even degree $2\le d\le14$. Formula (5) of [the proof](SECOND.md#signed-planes) handles every degree.

## The actual finite-colour differential

[jetmatrix.py](jetmatrix.py) uses the divided letters $X_m,Y_m,b_m,c_{m+1}$ and all multisets at the requested degrees. For each multiset take every product of traces up to graded rotation, graded reversal where applicable, and graded exchange of the traces. Project onto the required matrix spaces, removing the trace in the unitary calculation. Sample the traces on matrices, alternating every repeated odd species and also including the permutation which first groups the distinct odd species. A trial omitting the latter sign failed the square-zero test. The corrected calculation checks the square on every pair of adjacent arrows.

The [Weyl calculation](characters.py) gives a cochain dimension for each multiset separately. The sampled matrix reaches this dimension, so a row reduction gives coordinates for every trace in an actual finite-colour basis over the prime field. Replace each letter by its [two-letter split](HODGE.md#two-splits) and express the image in the output basis. The resulting rank is a lower bound over the rationals. Equivalently the columns used are actual trace polynomials and their images have that rank under the output evaluations. No assertion about lifting modular null vectors is needed.

At $(i,j,t)=(4,4,2)$ ghost numbers run from $-4$ through $2$. Both calculations give
$$
\begin{array}{c|rrrrrrr}
 &-4&-3&-2&-1&0&1&2\\ \hline
 \dim C^\bullet_{B_3}&2&69&447&1416&2426&1526&379\\
 \dim C^\bullet_{C_3}&2&69&447&1416&2425&1525&379\\
 \operatorname{rank} q_{B_3}\ \text{out}&2&67&361&1055&1172&354&0\\
 \operatorname{rank} q_{C_3}\ \text{out}&2&67&361&1055&1171&354&0\\
 \dim H^\bullet\ \text{each}&0&0&19&0&199&0&25
\end{array}
$$
This mismatch is already repaired by the **split**. At $(3,3,2)$ the three-colour calculation gives 42 even and 38 odd states. The ordinary and twined coefficients are 4 and 80. [Full matrix transcript](jetmatrix.txt).

## Cartan products and character tests

[towers.py](towers.py) takes all products of translations of the basic short multiplets. Up to nonzero multiples the single-label polynomials for degree $d$ are
$$
 x^a y^l,\qquad b x^a y^l,\qquad p x^a y^l,\qquad
 \big(x\partial y-y\partial x-d b p\big)x^a y^l ,
$$
where $a+l$ in the four entries is $d,d-1,d-1,d-2$, respectively. These are the restricted zero modes and their flavour strings, with the relative last coefficient from (2.10) of [He](https://arxiv.org/abs/2610.24594v1). The series for $p$ uses the divided derivatives of $p$ itself. Take the sum over the labels of each generator before forming products. In type $A$ eliminate the third eigenvalue for **each** species and jet. Sample only the scalar jets. The exterior algebra on the Cartan components is evaluated exactly using the signed product of masks. The resulting ranks are lower bounds in rational cohomology because these generator products are cycles and the Cartan differential vanishes.

For each block of [the direct matrices](jetmatrix.txt) the difference of cochain dimensions and the adjacent rank lower bounds coincides with the Cartan lower bounds separately at every ghost degree. This certifies all those ranks and dimensions, independently of (3) of [the twined calculation](PARITY.md#the-integral).

For the larger tests [characters.py](characters.py) computes the [ordinary and twined Euler coefficients](characters.txt) by the Weyl numerator, expanding each single letter and derivative as a symmetric or exterior power. In [the tower transcript](towers.txt) the additional Cartan lower bounds attain the **total** dimension given by (3), so those different ghost degrees too are determined. For example at $(3,3,4)$ the three-colour counts, starting at ghost number $-2$, are
$$
 (5,33,115,123,50,4,0),\qquad 170-160=10,\qquad 170+160=330.
$$
For the two signed groups at that weight the count is $5+144+99=248$. These are finite checks of ordinary Cartan injectivity at the displayed weights. The all-degree proof of (3) compares dimensions summed over ghost number and does not require that injectivity.

## Replay

Use Python 3.13.2 and python-flint 0.9.0 from this directory.

~~~sh
set -e
out=$(mktemp)
trap 'rm -f "$out"' EXIT
for name in relative characters towers jetmatrix
do
  python3 -B "$name.py" > "$out"
  cmp "$name.txt" "$out"
done
sed -n '/^[0-9a-f]\{64\}  /p' SECOND_CHECKS.md | shasum -a 256 -c -
~~~

~~~text
d234b42f1d5bcdc65645740c9e9a4a2c17acce27166554e3ae8503418c7540bc  hall.py
34163585360ea2fa3661e68a76a7e6c1d00d642200f6824beb01abb118e92e91  characters.py
692a83c74b7e4292c0247eca539eeb3454517b318ed177a5eea3c23740b0713c  characters.txt
efdff350ab5e3ca17b6c4eb69eeee40350d69f409f4560563b7514db813e7eed  towers.py
f54ab32ec48d6687da926c8b29674d662eb8bb042e55054f035d24603dea9d47  towers.txt
84566fe7b41d762b63f7c77a00742cb338c9462c82ffdfd53a09f6f79665696c  jetmatrix.py
be9e43ba8b08611d155dcb568ec53aff489f001a669b45a41d3302c4d1147b6f  jetmatrix.txt
fdf07205131ba57e69d99b2f1e43cea9569c9e275a23a4421207763f2fe552dc  relative.py
19f566b1fb1192462a715d0cb16232a2e7b1c0bf6a424aba0e268f31eaf86695  relative.txt
~~~
