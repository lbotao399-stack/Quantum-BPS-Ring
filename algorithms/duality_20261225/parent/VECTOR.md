# A Pfaffian vector transported through arbitrary links

[All Schur insertions](JACK.md) · [The endpoints](ENDPOINTS.md) · [Fixed-charge lifts](BARYON.md)

Let $m=2s+1$. For the odd alternating matrix $A$ write $v$ for its signed vector of maximal Pfaffians. Use the volume form to make it a vector of the **dual** space, so $Av=0$. The vector components themselves carry open colour. Take one such insertion at each ket and one dual insertion at each bra. Scalar contractions are $1/(u_i-u_j)$ from ket $i$ to bra $j$, with distinct point coordinates $u_i$. All entries of an alternating matrix above the diagonal have the same elementary scale. Keep that scale throughout a Wick calculation.

**Replacing $v$ by the image of a size-$(m-2)$ Pfaffian vector under a fresh rectangular Gaussian link into dimension $m$ preserves the entire meromorphic tensor of correlations**, after matching the two-point scale. This holds for any number of points, including any coalescence of points of one polarity and derivatives at them. One can iterate down to a size-three Pfaffian vector, which is linear. No gauge invariance is imposed on the open indices in this assertion.

## The equation on one vector

Take $s_i=1$ at a ket and $s_i=-1$ at a bra. Act on the value of the vector at a ket by the defining representation $\rho_i$ of $\mathfrak{gl}_m$ and at a bra by the dual representation. Write $E_{kl}$ for matrix units and
$$
 \Omega_{ij}=\sum_{\substack{k,l=1,\ldots,m\\\text{matrix units}}}
 \rho_i(E_{kl})\rho_j(E_{lk}).
$$
The tensor of Wick contractions $F$ obeys
$$
 2\partial_{u_i}F=
 \sum_{\substack{j\ne i\\\text{insertions}}}
 \frac{\Omega_{ij}-s_i s_j}{u_i-u_j}F .
 \tag{1}
$$
This is a Knizhnik–Zamolodchikov equation with the trace term displayed. There is no assertion about the physical gauge current of a single ungauged tensor.

Here is a free-field derivation. Use the ket coordinate $A$ and its canonically dual momentum, with [opposite simple-pole signs](../voa/HODGE.md#conventions). For a linear action $R_T$ on the ket the current is minus the momentum evaluated on $R_T A$, divided by the elementary contraction scale. Its pole on a ket is $R_T A$, on a bra the dual action. Take
$$
 R_T A=-T^{\mathsf t}A-AT,\qquad Dv_A(R_T A)=(T-\operatorname{Tr}(T))v .
$$
The second formula follows by differentiating the volume tensor. Here $Dv_A(H)$ means the directional derivative along a second alternating matrix $H$.

Insert this current at a moving point, take its regular coefficient at $u_i$ and apply $\rho_i(E_{lk})$ to the output for the current of $E_{kl}$, summing over matrix units. On all other points the simple poles give the right side of (1). Indeed the current has no same-point normal contraction, decays at infinity, and has one momentum. In a ket insertion the uncontracted term of the regular coefficient vanishes since
$$
 \sum_{\substack{k,l\\\text{matrix units}}} E_{lk} v\otimes R_{E_{kl}}A=0
$$
by $Av=0$. The Taylor term of the pole gives
$$
 \sum_{\substack{k,l\\\text{matrix units}}}
 E_{lk}\,Dv_A(R_{E_{kl}}H)=2Dv_A(H),\qquad H=\partial A.
$$
Indeed the tensor of $Dv_A$ is alternating in its output and both input positions, by the Pfaffian volume formula. Each of the two terms of $R_{E_{kl}}H$ exchanges the output with one of those slots, canceling its minus sign. At a bra the dual matrix and the dual infinitesimal action reverse the signs together. This proves (1).

## A link changes the rank by two

Write $d=m-2$ and use $X$ for a fresh map from dimension $d$ to $m$. In the field conventions of the chain this is the map on the propagated covector. Its entries have a common simple-pole scale. Let $W$ be the Wick tensor of the link entries at the same points, viewed as a map on the open slots. For the two matrix actions on $X$ use $TX$ and $-XT$. With a dimension superscript indicating which matrix units are used,
$$
 2\partial_{u_i}W=
 \sum_{\substack{j\ne i\\\text{insertions}}}
 \frac{\Omega_{ij}^{m}W-W\Omega_{ij}^{d}}{u_i-u_j}.
 \tag{2}
$$
To check the regular coefficient as above, denote the dual matrix by $\widetilde X$. Apart from the same inverse scale the uncontracted terms for left and right are $-(X\widetilde X)X$ and $-X(\widetilde X X)$. They cancel on subtraction. The Taylor terms give $m\partial X$ and $d\partial X$, by the matrix-unit Casimirs. The difference is $2\partial X$. The dual link has the same difference. This proves (2). Consequently $W F_d$ solves (1) in dimension $m$.

## Uniqueness

At a ket–bra collision $\Omega_{ij}$ is minus the contraction times the identity tensor. Its eigenvalues are $-m,0$ on the singlet and traceless matrices. In a meromorphic solution of (1) the first nonzero Laurent power at that collision must therefore be
$$
 \frac{1-m}{2}\quad\text{or}\quad\frac12.
$$
Only the first is integral. Its coefficient in Wick contractions is the complete two-point pairing times the correlator on the remaining points. Both the transported and untransported vector have $s$ letters at each point. A normalized difference has zero leading coefficient by induction on the number of pairs, so it vanishes. This is a tensor identity before any final contraction. The absolute two-point scale for unit independent entries is $(m-2)!!$ on either side, since a specified Pfaffian component has that many matchings and one link multiplies the preceding component norm by $m-2$.

## Two copies at each point

Now use the symmetric square of the vector at each ket and its dual at each bra, writing $F$ for this new tensor and $\rho_i$ for the corresponding symmetric square action. In (1) add the equations of the two coalescing points. Their mutual terms cancel and there is no same-side pole. Each remaining pair contributes its full tensor Casimir and trace term $4s_i s_j$. Thus
$$
 H=\prod_{i<j}(u_i-u_j)^{2s_i s_j}F,\qquad
 \partial_{u_i}H=\sum_{\substack{j\ne i\\\text{insertions}}}
 \frac{t_{ij}}{u_i-u_j}H,\qquad t_{ij}=\tfrac12\Omega_{ij}.
 \tag{3}
$$
The shifts by two in the link dimension and in the exponent of (3) enter independently. The [endpoint calculation](ENDPOINTS.md) turns (3) into a scalar differential identity.
