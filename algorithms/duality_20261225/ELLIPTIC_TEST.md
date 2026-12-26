# Moving off the three-variable locus

[Question](GIANT_TEST.md) · [Three independent weights](macdonald/README.md) · [Full elliptic comparison](https://arxiv.org/abs/1005.4196)

In the notation of the [scalar expansion](giant/README.md) put $p=tuv/q$, holding $q,t,u$ fixed. The term independent of $v$ agrees in every rank. At first order the only new insertion is the adjoint character times
$$
 \frac{(1-t)(1-u)(1-tu/q)}{1-q}.
$$
Test whether the adjoint insertion alone has equal integrals on this locus. At higher orders retain all powers of the group element and all terms induced by balancing. A power of $v$ is a grading by charges, unrelated to loop order.

Seek a proof of the full equality or an exact counterexample. Two possible tests follow.

* At $t=q^k$ for an arbitrary positive integer $k$ the interaction of opposite roots of monomial $Z$ becomes
  $$
  \prod_{j=0}^{k-1}\frac{\theta_p(q^j Z)\theta_p(q^j/Z)}
  {\theta_p(u q^j Z)\theta_p(u q^j/Z)},\qquad
  p=q^{k-1}uv,\quad \theta_p(x)=(x;p)_\infty(p/x;p)_\infty .
  $$
  This follows by shifting the elliptic gamma functions, reflecting the $v$ factors. For fixed $q,u,v$ of modulus less than one the letter expansion with $p=tuv/q$ gives analyticity at $t=0$. Agreement for infinitely many $k$ suffices by the accumulation point.
* At independent $q,t$ retain virtual rank $T$ and isolate all rational poles in the coefficient of $u^a v^b$. Determine whether the [orthogonal moment argument](macdonald/POLES.md) constrains the unpaired contributions. Use a second method independent of virtual-rank specializations to check any new identities.

No signed test gives the number of quantum lifts or the instanton action on local operators.
