# Do the quadratic products determine the Cartan value?

[First test](../CASCADE_TEST.md) · [Lift changes](../mixed/RIGID.md) · [Restriction](CARTAN.md)

Take the physical rank-four primitive multiplet at level 30. The lowest components at $FCCB_{12}$ have 122 Cartan multiplicities, of which 65 are marked. The projected quadratic product in $FECB_{14}$ lands in the marked algebra, of Cartan rank 189. Test all 122 possibilities for the primitive together with all 189 for the product. Predict that the joint rank will reach $189+122-65=246$, the largest possible. If it falls short, keep the full kernel and test additional Cartan restriction conditions before using a zero-Cartan lift.

Separately, take the representation of rows $(3,2)$ in the tensor product of the flavour cubic and the quadratic. Determine the kernel of multiplication of a second quadratic, symmetrizing the two quadratic factors. A nonzero kernel gives a consistency test using only associativity and multiplication in the marked algebra at level 38. Expect that this kernel is zero, and that multiple further quadratics or other marked factors may be needed. A free-polynomial test is only a lower bound for a finite-colour kernel.

The [earlier two-scalar test](../MIXED_LINE_TEST.md) already exhibits a kernel with highest weight $(3,3,1)$. This corrects the initial expectation above before the new dimension calculation. The rational symmetric-square test will measure the entire kernel independently.

The quadratic rank turned out to be 244. Test the remaining two Cartan possibilities with the scalar contours of the quadratic and the quartic. On excess two these remove a vertical pair and insert one or three symmetric slots. At excess one, all targets in the level range are marked. Retain the trace-free polarizations. Expect at most two further independent tests on the quadratic kernel. In case of a remaining ambiguity, also use the three-plane condition from [support](../support/README.md).
