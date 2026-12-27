# Replaying the winding comparison

[Periods](README.md) · [Polynomial reduction](CURVE.md) · [Haar coefficients](HAAR.md) · [Transcript](verified.txt)

The [source archive](https://github.com/lbotao399-stack/quantum-lifts-results/tree/7d6826fe95e6d875cfe65a5d6df9e0aa354be5cb/algorithms/duality_20261225/schur/winding) passed with Python 3.13.2 and python-flint 0.9.0. The independent character computation also uses [the line integrator](../lines.py) and [the root generator](../../../root_collision_20261224/roots.py). The combined replay used 247.15 user CPU seconds with 635,551,744 bytes maximum resident memory on the test machine.

~~~sh
set -e
out=$(mktemp)
trap 'rm -f "$out"' EXIT
python3 -B verify.py > "$out"
cmp verified.txt "$out"
sed -n '/^[0-9a-f]\{64\}  /p' CHECKS.md | shasum -a 256 -c -
~~~

Give the script the argument 3 or 4 to run one rank. Python assertions must be enabled. The finite Haar checks always run.

## What is checked

* [periods.py](periods.py) computes the two root orbits separately. The points and terms printed for each group are cumulative counts of candidate pole locations and residue terms on distinct recursive inputs. The digest covers the sorted coefficients including the winding exponents and every remaining Laurent coefficient before substituting any curve identities.
* [curve.py](curve.py) and [verify.py](verify.py) compare the resulting functions of the two fugacities. Each row of the rational span is reduced to an integer polynomial. The largest individual row at four planes has 637 terms before the factorization step. The test of the complete polynomial is what proves the identity for arbitrary winding.
* [series.py](series.py) substitutes the infinite theta products directly in the separate period expressions, bypassing the curve arithmetic. It uses $u=w^6,p=w^{22},v=w^{16}$ and keeps every coefficient through $w^{72}$ for $1\le n\le12$. For each root it substitutes the original theta ratio in place of $R$, including a temporary factor $w^6$. After shifting a theta argument into the half annulus the ratio has order at least $-6$. The program works through $72+6\cdot16$ and checks divisibility and precision before removing the extra power. The Cartan term is restored by comparing with the full character minus $r$ vacuum copies. A separate computation multiplies adjoint characters at the cycle powers, uses Weyl projection in Dynkin coordinates and sums with the plethystic coefficients. These two calculations agree on **each** group. For example at $w^{72}$ the winding-two coefficients of the full insertion are $-199$ at three planes and $-196$ at four.
* The product controls use the character method with two insertions at each pair of windings through four. The displayed triples give the pair, the first differing degree and the difference. For the [all-rank Haar formulas](HAAR.md) the separate matrix character calculation checks the individual first and second moments from $n=1$ through $2r+2$ at every rank from three through twelve.

~~~text
5048d1218cd356579d846130930d0a04c686498e672eba05091da836cd064def  curve.py
1beed97ad1a28662500bc91333e901506030a42ec025a766f243bf827278ac99  periods.py
387584d9c0ed0740582483ed9105f5639e9e7f964a76b94cc584041dbb22292a  series.py
8ed95f64813363035750e0c959fb8d9201d5e7d5e6a29b2c39ff19d49a29d729  verify.py
e9765cd0cbb9d10d5855bfd44a5d9b405e11c02da3ac96eec85e59fb816c4a09  ../lines.py
97b4c7af22645aad3521012434072a6b198973ef867c3c790ba3cfdcf126094b  ../../../root_collision_20261224/roots.py
0854b2eecbc1e433215c47abeab394e0563f961d26a62a79bd66df507b6d7fd4  verified.txt
~~~
