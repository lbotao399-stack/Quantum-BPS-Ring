# Reproducing the matter tests

[Main statements](README.md) · [Weight two](WEIGHT_TWO.md) · [Inverse gauging](INVERSE.md) · [Four-dimensional scope](FIXTURE.md)

Run from this directory with Python 3.13.2 and python-flint 0.9.0. These tests use exact rational or integer calculations.

~~~sh
set -e
work=$(mktemp -d)
for name in norms gauging lifts characters
do
    python3 -B "$name.py" > "$work/$name.txt"
    cmp "$name.txt" "$work/$name.txt"
done
sed -n '/^[0-9a-f]\{64\}  /p' CHECKS.md | shasum -a 256 -c -
~~~

## First two comparisons

[The projected norm test](norms.py) expands the determinant of a square matrix of independent variables raised to the colour power. For each entry multiply the square of the monomial coefficient by the Gaussian factorial moments, then evaluate its propagator series to total bidegree $(ab,ab)$. The [transcript](norms.txt) gives $N,a,b$, unprojected magnitude, projected magnitude and projected divided by the constant $C_{a,b}$ of [the pairing calculation](PAIRING.md). The computation uses the auxiliary Gaussian representation but neither the singular-value integral nor the final Laplace expansion. It verifies the [proposed coefficient](NORM_TEST.md) including the two new six-point-list tests. Cases of list length below six use two different directions for the divided functional.

[The two gauge projections](gauging.py) multiply hyper oscillators and the two exterior ghost species, extracting the Weyl constant term with a single finite positive-root denominator. [The transcript](gauging.txt) labels entries by twice the weight, ghost number and trace charge. [The exceptional input](exceptional.py) generates 72 roots by reflection and uses an integral lattice cocycle. It checks antisymmetry, the Jacobi identity and invariance of the form, and obtains the quotient character by full rational ranks at grade two. All the affine mode tests are in [the weight-two proof](WEIGHT_TWO.md). [A separate calculation](lifts.py) expands the electric projection on the actual matter letters and the exceptional current identities on the root generators. It uses the two levels of the independent tensor factors for the cross terms of the magnetic minor. [Outputs](lifts.txt). The initial allocation of all four magnetic incoming states to charge zero failed. The corrected calculation includes the two charged complexes and preserves the original [forecast of the totals](WEIGHT_TWO_TEST.md).

## Reconstructing the fixture

In [characters.py](characters.py) the variable $x$ counts twice the weight. Let $E_n$ be the electric series at charge $Nn$ and $R$ the unshifted matter series. Removing a trace Fock space from $E_n$ multiplies by $x^{n^2/2}\prod_{s\ge1}(1-x^{2s})$. Subtract the corresponding expression at $n+2$ to leave the flavour-current multiplicity space for spin $n/2$. Its gauge module multiplies this by $(n+1)x^{-n(n+2)/2}\prod_{s\ge1}(1-x^{2s})^{-3}$. Thus [the inverse calculation](INVERSE.md) predicts
$$
 R(x)=\prod_{s\ge1}(1-x^{2s})^{-2}
 \left[E_0(x)+
 \sum_{\substack{n\ge1\\\text{number sectors}}}
 ((n+1)x^{-n}-(n-1)x^n)E_n(x)\right].
$$
We test this by three independent series constructions.

1. **Electric integral.** Multiply the Haar measure by the two ghost products as a pair of opposite affine Weyl denominators. With $\rho$ the finite half sum of positive roots and $u=2\rho+2N\mu$ for an integer tuple $\mu$ of sum zero, the twice-weight of its term is $(\|u\|^2-\|2\rho\|^2)/(4N)$. Use all finite permutations with their signs. Permutation symmetry of the hyper product cancels one orbit with the Weyl-group order. If $d$ is the difference of the permuted tuples divided by two, extract hyper exponents $n-d_i$ for all colour entries. Each entry has $2N$ positive and $2N$ negative bosons at each positive odd degree. Charge conjugation gives the same coefficient at opposite exponent. For an output cutoff $L$ take all $n\le M=\lfloor L/(N-1)\rfloor$, with input degrees through $L+n$. A safe preliminary bound on the sum of absolute differences is the remaining degree plus $NM$ by the triangle inequality. The earlier bound omitting this last term failed at five colours, charge ten, input degree twelve. The code uses the safe bound followed by the exact shifted bound.
2. **Three punctures.** Use [Beem et al., (2.29), (2.35)–(2.41)](https://arxiv.org/abs/1408.6522), with two full punctures and one of type $[N-2,1,1]$. For a partition use the sorted powers $1-r,3-r,\ldots,r-1$ of $x$ for each row of size $r$. Write $y,u$ for the partial and principal lists. For each highest partition $\lambda$ with last part zero the series starts at $\lambda\cdot(y-u)$. The prefix sums of $y-u$ are positive up to the last entry, giving exact bounds in Dynkin labels. Multiply the ratio of the partial to principal characters by the squared finite dimension. The partial specialization uses the Weyl alternant with the Vandermonde of coincident entries removed in each block. The principal specialization uses its product formula. For every spin $j$ in the restricted adjoint, multiply by the inverse factors at powers $2j+2,2j+4,\ldots$, reversing this for the principal denominator.
3. **Exceptional vacuum.** At $N=3$ independently use the order-two modular equation [Beem and Rastelli, (4.15)](https://arxiv.org/abs/1707.07679). Removing the vacuum power $q^{13/12}$ with $q=x^2$ gives for the coefficients $v_d$, with $v_0=1$ and $\sigma_s(i)$ the sum of $s$th powers of the divisors of $i$,
$$
 3d(d+2)v_d=
 \sum_{\substack{1\le i\le d\\\text{Eisenstein coefficients}}}
 \big(715\sigma_3(i)-(12(d-i)+13)\sigma_1(i)\big)v_{d-i}.
$$

[Complete series](characters.txt). The second construction uses no electric coefficients and the third uses only the differential equation.

| $N$ | Last weight | Finite highest weights summed | Last coefficient |
|---:|---:|---:|---:|
| 3 | 30 | 496 | 40,623,672,743,094,563,281,939 |
| 4 | 15 | 546 | 57,140,615,481,461,912 |
| 5 | 10 | 336 | 164,527,838,354,025 |
| 6 | 8 | 242 | 6,499,036,936,630 |
| 7 | 5 | 66 | 2,780,870,928 |

The series are consistency tests. The absence of cancellations in the spectrum follows from the algebraic arguments. These finite coefficients alone would not exclude extra pairs.

## SHA-256

~~~text
a01d500c34f15fcda2bc021d4dfcb9daae58c2ee1625a6a435cbebe25d991453  characters.py
ef62e139d5ce0a3c1f2318afe5535f10808b73cc833d18c2155296849abdcf16  exceptional.py
8992f3fcfbcfe244f077c46288db2a1ef9a86fc4ff865191c532aee3f0becbfa  gauging.py
c3731ae5221cfc3a65a5c073f52833fb53932f02556cf604def18bae92408958  lifts.py
3fa2b32d9aee3801f46b36b2fe86f7e753e6927b371e50bf3676ee37d9affe80  norms.py
55be6cccef6565227e7928839038355e08df8893ca86f48813562dba4ba57548  characters.txt
9823a8c28782d36297e90cd19031c56db17a4ab6ec51011dd565fbc1f75ec367  gauging.txt
06f4679d069cce475dfaf3ae247924fed8dbbb1d95d24fb6d59744331131ac72  lifts.txt
8af5be6d6a49294ed2ad5b4d563075d68bee8c71d893956db58d7f77e4470ea0  norms.txt
~~~
