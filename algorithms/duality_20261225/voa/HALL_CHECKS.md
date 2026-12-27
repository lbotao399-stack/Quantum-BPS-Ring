# A direct rank check of the Hall–Littlewood complex

[Prediction](HALL_TEST.md) · [Proof](HALL.md) · [Program](hall.py) · [Transcript](hall.txt)

For bidegree $(i,j)$ use all invariant tensors with $i-k$ copies of $X$, $j-k$ copies of $Y$ and $k$ copies of $b$. The differential replaces one $b$ by $XY-YX$ with the exterior sign. Columns in each list run from $k=0$ upwards, except for the list of ranks, which begins with the arrow from $k=1$ to $k=0$.

| Algebra | Bidegree | Invariant cochains | Ranks | Homology |
|---|---|---|---|---|
| $B_3,C_3$ each | (4,4) | 30,20,11,5,0 | 17,3,5,0 | 13,0,3,0,0 |
| $B_3,C_3$ each | (5,4) | 6,64,42,6,1 | 6,37,5,1 | 0,21,0,0,0 |
| $B_3,C_3$ each | (5,5) | 69,75,80,46,5,0 | 47,28,41,5,0 | 22,0,11,0,0,0 |
| $D_4$ | (3,3) | 14,4,2,1 | 4,0,1 | 10,0,1,0 |
| $D_4$ | (4,3) | 2,26,9,0 | 2,9,0 | 0,15,0,0 |

The following bounds certify the ranks over characteristic zero without relying on modular vanishing.

1. Compute each cochain dimension by the finite Weyl integral of two symmetric and one exterior powers of the adjoint. Use all roots and the zero weight with multiplicity the rank. Apply the single Weyl denominator to the **whole** product. A trial that folded the weights of only two factors before applying the alternating sum overcounted the integral, since this denominator is not invariant.
2. Enumerate invariant columns by traces modulo graded reversal and rotation. Include four skew paths contracted with the volume in $D_4$. Evaluate on independent matrices with integer entries reduced modulo the stated prime. The exterior slots use the alternating sum over independent matrices. The sampled rank reaches the character dimension even when there are trace relations. Evaluate the differential on these same columns in the lower chain space, without eliminating identities on the input. Each modular rank gives a lower bound in characteristic zero. The word substitutions square to zero before applying colour identities.
3. Count Weyl orbits of Cartan monomials directly. Exclude repetitions of an odd monomial. In $D_4$ allow all planes odd in word length as well as all even. Each orbit has a lift to cycles, independently of injectivity. For the trace part use polarized $\operatorname{Tr}(X+tY)^s$ and $\operatorname{Tr}(b(X+tY)^s)$. For the volume part one can instead use the positive identity (1) in [the proof](HALL.md). Indeed the norm test identifies homology with the invariant super-commuting quotient, which surjects onto these orbits by volume paths. For the direct dual argument project a Cartan evaluation functional to invariants. Choose the two scalars and the alternating test vectors of the odd entries all in the Cartan. Every component of the commutator ideal then vanishes, giving a functional in its orthogonal complement; its associated vector is harmonic. Independence follows by evaluation on arbitrary invariant polynomials with the prescribed restrictions.
4. The cochain dimensions minus the two neighbouring rank lower bounds equal these Cartan counts term by term. Thus there is no room for a larger rational rank.

Run with Python 3.13.2 and python-flint 0.9.0.

~~~sh
set -e
out=$(mktemp)
trap 'rm -f "$out"' EXIT
python3 -B hall.py > "$out"
cmp hall.txt "$out"
sed -n '/^[0-9a-f]\{64\}  /p' HALL_CHECKS.md | shasum -a 256 -c -
~~~

~~~text
d234b42f1d5bcdc65645740c9e9a4a2c17acce27166554e3ae8503418c7540bc  hall.py
73e8d7625ff78c47ba0022099f85bdd39557f8cf5e4375754c067c8d9a3dff07  hall.txt
~~~
