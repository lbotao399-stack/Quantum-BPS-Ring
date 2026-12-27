# Checks with one derivative and with two separated fields

[Predictions](RELATION_TEST.md) · [Pfaffian identity](LIFT.md) · [Open matrix](ADJOINT.md) · [Dimensions](FILTRATION.md) · [Edge check](HALL_CHECKS.md)

## Independent Pfaffian contractions

[pfaffian.py](pfaffian.py) uses integer skew matrices of sizes seven, nine and eleven. Take $X(z)$ through order four, $Y(0)$ constant and $c(z)$ of orders one through six. Every test is linear in the ghost, so its component evaluations need only ordinary integer coefficients. The program compares entire polynomials in $z$.

* Compute the minors' sum from trace powers of $XY$ using Newton recursion with the half trace and the sign of $1-aXY$. Compute the split from matrix multiplication by $-[c(z),X(z)]$ in the variation of those powers.
* Independently compute every Pfaffian by signed pairing. For every choice of a removed pair in each of the two minors, compute the trace of the bracket of the **dual** skew matrices against $c(z)$. The calculation keeps both matrix orientations, clears four from the two trace duals and lowers the Taylor degree by one. No common-index or remaining-size coefficient is inserted.
* Compare the minor polynomials, the complete [split and pair identity](LIFT.md#the-mixed-quadratic), and the cancellation of the two operations on the constant coefficient (2). For example, at size eleven and $k=5$ the leading value $-5\,486\,362$ is corrected to $-7\,839\,284$. The pair coefficient at separation degree zero is $8\,428\,980/4=2\,107\,245$, equal to the split coefficient at separation degree one for $k=4$. At $k=8$ the successive weights begin $1,2,2,0$. Every nonzero weight still multiplies a vanishing minor at this size.

[Transcript](pfaffian.txt). The polynomial continuation in the empty-loop size is a separate part of the proof. Evaluating only at a size where a relation vanishes would not check that part.

## One free output

[adjoint.py](adjoint.py) inserts an extra unrestricted matrix of the indicated Lie algebra in [the full trace calculation](HALL_CHECKS.md). It applies the Weyl alternant to the character including this adjoint, and evaluates the columns and their differentials on actual matrix entries with two independent reductions. In full matrix type no reversal relation is used. The test of Cartan rank is separate. Substitute the distinguished index into every ordinary or exterior slot of the symmetric and alternating basis, with its multiplicity and exterior sign. Compute the resulting matrix rank. Compare both calculations to the coefficient of [the series (1)](FILTRATION.md#dimension-formula), computed by monomial enumeration without diagonal substitutions.

In each row the columns within a list run from zero exterior letters up, except that the ranks begin with one exterior letter mapping to zero. The units of the last column are **adjoint covariants**, before the four shifts.

| Algebra | Bidegree | Cochain dimensions | Differential ranks | Homology |
|---|---|---|---|---|
| $\mathfrak{gl}_3$ | (3,3) | 109,143,48,3 | 57,39,3 | 52,47,6,0 |
| $\mathfrak{gl}_3$ | (4,3) | 185,283,126,15 | 107,96,15 | 78,80,15,0 |
| $B_3,C_3$ each | (4,4) | 75,198,112,18,1 | 75,95,17,1 | 0,28,0,0,0 |
| $B_3,C_3$ each | (5,4) | 226,356,249,74,5 | 183,173,69,5 | 43,0,7,0,0 |
| $B_3$ | (5,5) | 308,921,739,226,33,2 | 308,544,195,31,2 | 0,69,0,0,0,0 |
| $C_3$ | (5,5) | 309,921,738,226,33,2 | 309,543,195,31,2 | 0,69,0,0,0,0 |

The last two arrows into exterior degree one have different ranks. The independent substitution matrix in this degree has 86 input columns and reaches rank 69, in agreement with a kernel of dimension 17. The matrix ranks modulo either prime are lower bounds over the rationals, both for the differential and for the Cartan image of explicit closed classes. The cochain dimensions minus the two neighbouring lower bounds equal the Cartan lower bound in each degree. Hence both bounds are attained over the rationals. [Full transcript](adjoint.txt).

## Replay

Use Python 3.13.2 and python-flint 0.9.0. From this directory run

~~~sh
set -e
out=$(mktemp)
trap 'rm -f "$out"' EXIT
for name in hall pfaffian adjoint
do
  python3 -B "$name.py" > "$out"
  cmp "$name.txt" "$out"
done
sed -n '/^[0-9a-f]\{64\}  /p' JET_CHECKS.md | shasum -a 256 -c -
~~~

~~~text
d234b42f1d5bcdc65645740c9e9a4a2c17acce27166554e3ae8503418c7540bc  hall.py
73e8d7625ff78c47ba0022099f85bdd39557f8cf5e4375754c067c8d9a3dff07  hall.txt
95b7588441ea4ceac68c57ee6b4dcc7955040c722d7d816753e42a9f71358a5d  adjoint.py
435ca481d688305c8e66c8121cb317810940ff85daadabcb4a0210183b688098  adjoint.txt
2caca187a79edde5a38993aaccf70fbea3ff46f6f7ec05f0b187dda9c64699fe  pfaffian.py
5399cf363bd60b6fbbc38881025b8c86b7d16717f894af0e1aac8264e585eda2  pfaffian.txt
~~~
