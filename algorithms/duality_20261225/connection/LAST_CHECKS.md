# Checking the sharp bounds

[Upper bound](RIGIDITY.md) · [Varying rank](SHARP.md) · [Coplanar case](PLANE.md) · [Fixed colour](FIXED.md) · [Every positive order](STAR.md) · [Transcript](last.txt)

The [archive](https://github.com/lbotao399-stack/quantum-lifts-results/tree/fc55425720cc660d8a1101b9d28763970dec2f0b/algorithms/duality_20261225/connection) was replayed using Python 3.13 and python-flint 0.9.0 with assertions. Run in this directory.

~~~sh
set -eo pipefail
for file in rigidity.py assignments.py last.py fixed.py
do
    python3 -B "$file"
done | diff -u last.txt -
~~~

Combined standard output has SHA-256 `07d9cc6dff099aa924e3254fb6fb3880815f800e9fe024367de62e995f1eeca0`.

* [rigidity.py](rigidity.py) builds the **whole** integer exterior matrix for each of the 5,133 labelled simple graphs of size $2m-3$ on two through six vertices. It compares its exact rank with that of the projected rigidity matrix and tests the subset counts independently. At six vertices the 5,005 cases give 3,355 nonzero determinants, 1,590 deficiencies of one and 60 of two. A further 92 tests include repeated edges, collinear points and repeated directions on non-neighbours.
* [assignments.py](assignments.py) takes the actual slot determinants including common translations on the two families, sums the signed assignments and also tests the cubic label exchange. At five inputs their signed sums are 4,608 and 24. It checks 144 long-trace colour polarizations by expansion of a matrix power without restricting the order of entries.
* [last.py](last.py) composes the spectator momenta with each new contracted current in chronological order, integrates by the simplex monomials and evaluates the alternating output and classical split on explicit Lie matrices. The test includes the terms with the additional test ghost as an ordinary survivor. It uses the defining trace for the common colour contraction test, after removing the common cubic, slot, trace and bilinear form conversion factors. The letters $A,B,C,D$ indicate unitary, odd orthogonal, symplectic and even orthogonal cases respectively. In the first set of rows the entries after the family are the alternating colour coefficient, original momentum coefficient, the ghost split, scalar rotation by the test ghost, rotations with a surviving test ghost and the sum of the three split terms. The latter four numbers have the same alternating colour coefficient removed.
* [fixed.py](fixed.py) compares the repeated-colour derivative assignments with the determinant integrals, through four inputs with three directions and five with two. The columns after the list of retained monomial counts are the original coefficient, scalar rotation by the test ghost, ghost split, rotation with a surviving test ghost and the sum. For single triangles a second calculation integrates the old spoke before expanding the old momentum. Of $i+k$ current factors, taking $l$ powers from the angle-weighted root term leaves $i+k-l$ old injections. Apart from the binomial choices and sign the moment is $l!(i+k-l)!/(i+k+2)!$. All common coefficient entries are compared through four planar inputs. The final rows headed `formula` give the two pairs of numbers from the proofs, three directions first. These larger rows evaluate the formulas alone.

The truncations in the direct polynomials project to the tested Taylor coefficients. Every previously created cubic output survives in the graph at the last order, so its dot degree can only increase. The fixed-rank split uses at most one plus derivative on a ghost or a spectator outside the first trace. In the planar case no later step acts on an earlier quadratic's spectator. In the three-direction calculation both base momenta are retained through the substitution at the last step, **before** imposing the unused second plus momentum and zero plus on the base ghost. No reduction of the permissible lower charge corrections enters this computation.

These tests establish identities and nonzero coefficients at specified orders and finite colour. They do not compute the ranks of an induced state map or establish a physical product prescription.
