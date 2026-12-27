# Replaying the unitary comparison

[Result](README.md) · [Mixed column](ZERO.md) · [Line](LINE.md) · [Kernels](MARKED.md) · [Output](receipt.txt)

From this folder in the full calculation checkout use Python 3.13, NumPy, python-flint, a C++20 compiler, patch, and Accelerate or OpenBLAS. Keep assertions enabled. From a clean archive of `5689fd0466ff12d53997b85ecfe8038f3715874a` the following run returned zero.

~~~sh
python3 -Bu replay.py > /tmp/quantum-unitary.txt
diff -u receipt.txt /tmp/quantum-unitary.txt
shasum -a 256 /tmp/quantum-unitary.txt
~~~

The SHA-256 is `b7b0efebe9d6ac51ee37a5069f180e7f705539f78e4a403ad3dc775fe3aeab79`. The [driver](replay.py) checks subprocess exit codes and omits CPU and memory measurements before computing the transcript digests.

* [compact.py](compact.py) compares the signed compact dimensions obtained by branching and the alternating sums on all native weights, including off-centre dotted weights. [The earlier threshold check](../diagonal/check.py) replays the two terms of the detector and the transpose identity. The conversion of the projected multiplication to a new rank uses the [polynomial divisibility proof](ZERO.md#the-missing-column).
* [products.py](products.py) removes the exterior translates, reconstructs the two characters and compares the remaining mixed inputs using both a Pieri expansion and a direct lattice-word count. It checks the proper-product dimensions on the seven occupied outputs and the independent positive-sign copy.
* [projected.py](projected.py) builds [the Cartan matrices](projected.cpp) and [the contraction](lowering.hpp) twice. It compares the characteristic polynomial with the vertical-strip prediction, checks the entire marked subspace in the joint kernel and tests the last two projections individually.
* [four.py](four.py) calculates 4,352 maps on 499 positions, including the subdiagrams of the four-plane collision. Both runs include the independent quartic generator. The degree-four basis can differ by a quadratic square, which changes the coordinates of every recipe by the same invertible triangular transformation. The diagonal minors certify the bound for the higher positions without a prior state count.
* [three.py](three.py) calculates 5,397 maps on 808 positions. It extends the previous operation engine through the fourth and fifth iterated commutators. The [receipt](receipt.txt) records the final ranks for both groups with opposite elimination orders at the two primes.

The proof uses the published finite state and product tables and their rational rank arguments. These commands check the new projections and relations. They do not recompute every earlier state matrix or establish the field-theoretic assumptions.
