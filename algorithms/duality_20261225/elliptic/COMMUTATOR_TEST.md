# Can the weighted one-box identity be eliminated?

[Two odd columns](../COLUMN_TEST.md) · [Reduction](PIERI.md) · [First wrapping](WRAPPING.md)

For a partition $\lambda$ write $J_\lambda=[T^2] B_\lambda(T)/(q/t-1)$ using the odd orthogonal virtual integral. Use the Macdonald one-box coefficients $U,D$ and contents $b,z$ of the [reduction](PIERI.md).

Test the prediction that for **every** odd size $\sigma$,
$$
 \sum_{\substack{b\ {\rm addable}\\\text{to }\sigma}}
 U_{\sigma+b,\sigma}\big((1-q)J_{\sigma+b}+q b B_{\sigma+b}\big)
 =
 \sum_{\substack{z\ {\rm removable}\\\text{from }\sigma}}
 D_{\sigma-z,\sigma}\big((1-q)J_{\sigma-z}+t z B_{\sigma-z}\big).
$$
The prediction comes from cancelling the disconnected pair by Gaussian integration by parts and interpreting the two connected residues as the first off-diagonal modes of the type A difference operator. It would imply (II) from (I). Check the commutator also on shapes with more than one odd column using moments computed without the wrapping formula.
