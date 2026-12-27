# Quantum restriction to a regular scalar

[Question](../SCHUR_ALGEBRA_TEST.md) · [The global algebra](README.md) · [Removing the localization](GLOBAL.md) · [Currents](CURRENTS.md)

Use the [relative BRST complex](HODGE.md#conventions) of an adjoint hypermultiplet and a vector multiplet for a complex simple Lie algebra $\mathfrak g$ with its specified invariant form $\kappa$. Let $G$ be the connected adjoint group, $\mathfrak h$ a Cartan, $W$ its Weyl group and $\Phi$ the roots. Write $x$ for the ordered Cartan value of the symplectic boson $X$. Invert the discriminant of $X$, whose restriction is
$$
 D(x)=\prod_{\alpha\in\Phi}\alpha(x).
$$
In particular no square root of the discriminant has been chosen. On this open set take the finite étale cover ordering the Cartan value, with coordinates $(gT,x)\in G/T\times\mathfrak h_{\rm reg}$ and $X=\operatorname{Ad}_g x$, where $T$ is the Cartan torus.

We compute the cohomology on this cover first. Functions of the undifferentiated $X$ have regular products with one another. A contraction with a momentum differentiates the function, by the chain rule with the indicated OPE sign. This defines the localized algebra, including étale functions. More explicitly, use simultaneous Wick expressions with coefficients in the coordinate ring on the cover. The coordinate derivations in $X$ extend uniquely and commute there. At fixed mode only finitely many Taylor derivatives and momentum contractions enter. The identities follow from the ordinary free-field identities, also by expanding each coefficient in its Taylor series in an étale coordinate patch. All terms descend on taking $W$ invariants. No commuting condition on the original momentum $Y$ is imposed.

## Classical calculation on the cover

For a field of conformal weight $h$ and flavour weight $m_f$ use the nonnegative degree $h-m_f$. The Cartan current of the flavour $\mathfrak{sl}_2$, namely $-\kappa(X,Y)$, has zero mode $2m_f$, giving $+1,-1,0,0$ on $X,Y,b,p$. The four degrees are $0,1,1,1$ and translation costs one. Rational functions of $X$ have degree zero. Filter by the number of $Y,b$ letters, counting their derivatives once each. This is bounded by the degree even after localization. The top differential is the [split](HODGE.md#two-splits). The double contractions lower the filtration by one. This follows from the same pair table, including Taylor differentiation of the rational functions.

First take the Koszul differential sending $b$ to $[X,Y]$ on Taylor series. Keep coefficients up to the degree in question. After conjugation by a Taylor series of group elements we may put $X$ in the Cartan at every order. At order zero use $gT$. At each positive order the root component of the required conjugation is solved by inverting $\operatorname{ad}_x$ on the root spaces. In these coordinates each noncentral component of $Y$ and its matching component of $b$ form a contractible pair. Indeed multiplication by the root series $\alpha(x(z))$ is triangular with invertible diagonal on every jet truncation. The remaining variables are the Cartan series of $X,Y,b$, the orbit coordinates and the positive ghost modes. Taking constant gauge invariants commutes with this calculation by reductivity, including on the localized rational representations (each element belongs to a finite-dimensional subrepresentation).

For the residual gauge differential first use constant invariance to evaluate at $gT=T$, retaining invariance under the stabilizer $T$. Write the positive orbit jet as the exponential of a series in the root spaces with zero constant. These coordinates exist by the same triangular recursion, using a right torus series to remove Cartan components. At each positive order replace the root ghost coordinates by the differential of the orbit coordinates. The linear coefficient on the new ghost of that order is invertible by the infinitesimal orbit action. For the other ghost variables take the Cartan components of $p(z)=\partial c(z)$ in the moving frame. This change of odd coordinates is triangular and invertible, since the coefficient of $c_m$ in the corresponding derivative is $m$ for $m>0$. These Cartan projections are closed. The derivative of $qc=-[c,c]/2$ is $-[c,p]$, exactly the gauge action, and the torus acts trivially on the Cartan. The same argument applies to the remaining Cartan momentum and antighost. The orbit coordinates and their differentials now contract by the ordinary polynomial de Rham homotopy, equivariantly for $T$.

Equivalently these are the first two calculations in the filtration by positive ghosts. No further differential occurs for the split. Each remaining generator lifts to an actual closed expression by taking the corresponding Cartan component in the frame of $X(z)$. For the antighost use orthogonality to $[X,Y]$. Taylor coefficients give all derivatives. Thus the associated commutative superalgebra is free in these jets over the regular Cartan functions. The following quantum lifts prove the same vector-space assertion for the residue, and determine its vertex products.

## The momentum correction

Use constant Cartan test vectors $u,v$ with the restricted form. Let $h_u(X)$ be the gradient in $X$ of $\kappa(u,x)$, so $h_u=\operatorname{Ad}_g u$. Write $D_X h_u$ for the ordinary differential of this function. In the moving frame it vanishes on Cartan directions and acts on the $\alpha$ root space by $\alpha(u)/\alpha(x)$. This follows by differentiating along $[\xi,X]$ for an infinitesimal conjugation $\xi$. Hence it is symmetric for $\kappa$. Define the two Cartan functions
$$
 A_u=\operatorname{Tr}_{\mathfrak g}(D_X h_u)
     =\sum_{\substack{\alpha\in\Phi\\\text{roots}}}\frac{\alpha(u)}{\alpha(x)},
 \qquad
 M_{uv}=\operatorname{Tr}_{\mathfrak g}((D_X h_u)(D_X h_v))
     =\sum_{\substack{\alpha\in\Phi\\\text{roots}}}
         \frac{\alpha(u)\alpha(v)}{\alpha(x)^2}.
$$
Thus $A_u=D_u\log D$ and $D_v A_u=-M_{uv}$ for Cartan directional derivatives. Only the rational logarithmic derivative is used.

Take the following simultaneous Wick symbols, with $\partial$ denoting the worldsheet translation,
$$
 x_u=\kappa(u,x),\qquad B_u=\kappa(h_u,b),\qquad
 C_u=\kappa(h_u,p),\qquad P_u=\kappa(h_u,Y),\qquad
 y_u=P_u+\tfrac12\partial A_u .
$$
They are closed. Single contractions give the gauge action and $\kappa(h_u,[X,Y])=0$. In $P_u$ the double contraction with the matter current traces a skew adjoint action against $D_Xh_u$, which is symmetric. In $B_u$ a possible double contraction of $c,Y$ gives the same symmetric contraction against two alternating bracket slots, with the remaining $X$ evaluated at the moving point. There is no other possible residue. In particular no correction to the two fermions is required.

The $P_u(z)P_v(w)$ double contraction is
$$
 -\frac{\operatorname{Tr}_{\mathfrak g}
    ((D_X h_u)(X(z))(D_X h_v)(X(w)))}{(z-w)^2}
$$
in simultaneous ordering. The single contractions give the Lie bracket of the two commuting frame vector fields and vanish in the pole. Differentiating the first factor of the trace gives $\partial M_{uv}/2$. Indeed the varying frame contributes a commutator against commuting matrices and the diagonal eigenvalue derivatives give half the derivative. Consequently the double and simple coefficients are $-M_{uv},-\partial M_{uv}/2$. The two cross products with $\partial A/2$ contribute $M_{uv},\partial M_{uv}/2$ together. For instance $P_u(z)A_v(w)$ has simple coefficient $M_{uv}$, and the reversed order has the opposite sign.

There are no mixed poles of $P$ with $B,C$ since $D_{h_u}h_v=0$. The possible simple coefficient of $B_u(z)C_v(w)$ is $\kappa(\partial h_u,h_v)=0$. The complete nonzero products in the frame are therefore
$$
\begin{aligned}
 x_u(z)y_v(w)\big|_{\rm sing}&=\frac{\kappa(u,v)}{z-w},
 & y_u(z)x_v(w)\big|_{\rm sing}&=-\frac{\kappa(u,v)}{z-w},\\
 B_u(z)C_v(w)\big|_{\rm sing}&=\frac{\kappa(u,v)}{(z-w)^2},
 & C_u(z)B_v(w)\big|_{\rm sing}&=-\frac{\kappa(u,v)}{(z-w)^2}.
\end{aligned}
$$
The filtered leading symbols are exactly the free generators just computed. Taking normally ordered lifts spans by downward induction in the bounded filtration. Independence follows by taking a highest symbol. This gives the full localized relative cohomology on the cover, in all ghost numbers. On the base it is the $W$-invariant part by finite averaging. In particular the unit survives. There is already no degree-zero relative preimage of the unit.
