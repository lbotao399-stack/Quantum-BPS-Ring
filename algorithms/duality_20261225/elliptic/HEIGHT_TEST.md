# Moving a column without a height cutoff

[First experiment](MOVING_COLUMN_TEST.md) · [Extra pairs](MORE_COLUMNS_TEST.md) · [Rank derivative](WRAPPING.md)

For a tail partition $\sigma$ of size $d$ and an initial column of height $m\ge\ell(\sigma)$ write $v=t^m$ in this test. Require $m$ and $d$ of the same parity. The first checks of the stable moment suggest testing the following stronger predictions with **independent** $q,t,v$.

1. At even $m$, after subtracting the upper contents of all complete pairs from the normalized derivative of [the first experiment on extra columns](MORE_COLUMNS_TEST.md), the answer is independent of $v$. Test this even if there are four or more odd columns.
2. At odd $m$ and one odd column of the tail, the two-column response holds identically and the stable moment has the factor $a+b$ in the two unmatched contents.
3. At odd $m$ and at least three odd columns of the tail, reduce the quotient as a rational function of the moving content. Test whether its denominator degree equals the number of odd columns of the tail and whether its coefficients depend on the completed pairs.

Use an elementary symmetric function with generating variable $z$. The first wrapping suggests that after division by the stable column series, multiplying by $1-z^2/t$ leaves a polynomial of degree at most $d+2$. Verify the moving-column calculation independently at fixed heights by the finite-rank equations. The test treats an unbounded size at each fixed tail. No implication for an arbitrary tail is assumed.
