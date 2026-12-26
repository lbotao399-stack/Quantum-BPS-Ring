# How each wrapping coefficient becomes a group integral

[Theorem](README.md) · [Four moments](MOMENTS.md) · [Length formula](LENGTH.md)

Use (7) with $m$ variables. Write $c_n=1-t^n$, $d_n=1-s^n$ and set $y_i=\sqrt s\,z_i$. The positive and negative power sums are $Y_n^+=s^{n/2}Z_n$ and $Y_n^-=s^{-n/2}V_n$, with $Y_n=Y_n^++Y_n^-$. For external eigenvalues listed in the next table write $L_n$ for the sum of their $n$th powers and $U_n=Y_n+L_n$.

| Expectation in (6) | $m$ | External eigenvalues | Group or component obtained |
|---|---:|---|---|
| $E_+$ | $k$ | none | $Sp(k)$ |
| $E_-$ | $k$ | none | $SO(2k)$ |
| $E'_-$ | $k-1$ | $1,-1$ | negative component of $O(2k)$ |
| $E_{\det}$ | $k$ | $-1$ | $O(2k+1)$ |

In the last row the integrand is invariant under multiplication of all eigenvalues by $-1$, so either component has the same answer. In the third row take $k\ge1$. In all four rows the mean of $p_n$ differs from the ordinary $E_\epsilon$ mean by $-s^{n/2}L_n$.

## Gaussian contraction

In (7) divide the expectation of the last two factors by $E_\epsilon F_\epsilon$, using the ordinary expectation in the denominator in **every** row. Put $K_s(z)=(1-z)/(1-sz)$. The result is
$$
 \begin{aligned}
 &\prod_{i<j}K_s(y_i y_j)
 \prod_i K_s(y_i^2)^{(1+\epsilon)/2}
 \prod_i\prod_{\lambda\ {\rm external}}K_s(\lambda y_i)\\
 &\qquad\cdot
 \exp\left(-\sum_{\substack{n\ge1\\\text{plethystic powers}}}
  \frac{d_n}{2n}
    \big[(R_n-1)U_n^2+\epsilon(\widehat R_n-1)U_{2n}\big]\right).
 \tag{8}
 \end{aligned}
$$
The last line is exactly the perturbation of the transformed scalar measure (2). To verify (8), first take $L_n=0$. Tilting by $F_\epsilon$ changes the Gaussian variance to $nR_n/c_n$, the odd means stay zero and the even means become $-\epsilon c_n\widehat R_n/c_{2n}$ at mode $2n$. This follows by completing the square. Translation of $F_\epsilon$ gives a linear term $(d_n Z_n-c_n g_n V_n)p_n/n$ and the shift constant $c_n(g_n V_n^2-\epsilon\widehat g_n V_{2n})/(2n)$. The quadratic part in $Z_n,V_n$ of the resulting logarithm, multiplied by $2n$, is
$$
 c_n g_n V_n^2+\frac{R_n}{c_n}(d_n Z_n-c_n g_n V_n)^2
 =-d_n[(R_n-1)Y_n^2+(Y_n^+)^2].
$$
The linear part, indexed by $2n$ and multiplied by $2n$, is
$$
 -\epsilon c_n\left[
 \widehat g_n V_{2n}+
 \frac{\widehat R_n}{c_{2n}}
 (d_{2n} Z_{2n}-c_{2n}g_{2n} V_{2n})\right]
 =-\epsilon d_n[(\widehat R_n-1)Y_{2n}+Y_{2n}^+].
$$
The terms involving only positive powers give the first two products in (8).

For either modified mean the change after tilting is $-s^{n/2}L_n R_n$. Its pairing with the linear term contributes
$$
 -\frac{d_n}{n}L_n[(R_n-1)Y_n+Y_n^+].
$$
The change of the Gaussian normalization adds
$$
 -\sum_{\substack{n\ge1\\\text{Gaussian modes}}}
 \frac{d_n}{2n}
 \big[(R_n-1)L_n^2+\epsilon(\widehat R_n-1)L_{2n}\big].
$$
For example the quadratic term uses $c_ns^n=-d_n$. The linear term follows at even modes from
$$
 -(R_{2n}-1)+\widehat g_n R_{2n}=1-\widehat R_n.
$$
Thus the perturbation uses the **full** power sum $U_n$, and the extra positive powers give the external factors in (8). In particular replacing the negative fixed eigenvalue by a negative multiplicity would give an incorrect result already at mode two.

## Symmetrizing the scalar factors

Multiply the first line of (8) by the ratio product in (7). All other factors of the integrand are invariant under signed permutations of the $y_i$. Average over that group. For the first row the resulting scalar density, up to its integral, is
$$
 \prod_{i<j}K_s(y_i^{\pm1}y_j^{\pm1})
 \prod_i K_s(y_i^{\pm2}) .
$$
Here and below the signs mean the product over the distinct choices. The second row omits the final factors. The third row has $K_{s^2}(y_i^{\pm2})$ in their place because $K_s(y_i)K_s(-y_i)=K_{s^2}(y_i^2)$. The fourth row has $K_s(-y_i^{\pm1})$ there. These are exactly the four scalar densities. For the negative component the two fixed eigenvalues pair with each variable to give $\pm y_i^{\pm1}$. This explains why the denominator there has $s^2$.

To see that the proportionality is a scalar, divide the unsymmetrized product by the displayed density for its row. This leaves the inverses of the missing negative factors. The signed average has no poles. Along $y_i y_j=1$ or $y_i/y_j=1$ pair terms by the corresponding reflection. For factors on $y_i^2=1$ or $y_i=-1$ use inversion in that coordinate. Every possible divisor is simple and the two residues cancel at its generic point. The average is a Laurent polynomial bounded at zero and infinity separately in every variable, hence constant. The same argument works for one or zero variables. Initially take $0<s<1$ and expand positive products about zero, moving the common radius of the $y_i$ from $\sqrt s$ to one. The ratio factors are unchanged, and no positive denominator vanishes. After this operation each fixed-order identity continues rationally.

Normalize by evaluating the scalar averages at vanishing perturbation. Equation (7) on the constant function gives one. The corresponding integrals in the four rows have vacuum factors
$$
 \frac{1}{\phi_k(s^2)},\qquad
 \frac{1+s^k}{\phi_k(s^2)},\qquad
 \frac{1-s^k}{\phi_k(s^2)},\qquad
 \frac1{\phi_k(s^2)}.
$$
For the two even orthogonal components these are the sum and difference of the two even orthogonal vacuum moments. Equivalently, in $SO(2k)$ the Pfaffian has degree $k$ and changes sign on reversing orientation. Therefore each expected $H^m F_\epsilon$ divided by $E_\epsilon F_\epsilon$ equals the transformed group integral divided by its own displayed vacuum factor.

In the two middle rows of (6) this gives respectively the half sum and $s^{-k}$ times the half difference of the transformed component integrals. Since $\xi^k s^{-k}=t^{(2N+1)k}$, the latter is exactly the odd orthogonal sum. The last row reinstates $t^N$ and gives $t^{(2k+1)N}$. This proves all of (3).
