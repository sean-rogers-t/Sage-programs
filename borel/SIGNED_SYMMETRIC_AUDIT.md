# Audit of the unrestricted signed symmetric powers

I checked the [all-rank proof](SIGNED_ALL_SYMMETRIC_POWERS.md) for \(n\ge3,\ k\ge2\) and found no outstanding gap. The indicated one or two vector folds over a general branch value give the stated branch degrees and permutation groups. This note records the delicate local points, an independent return argument and direct computations of full critical intersections with lines in characteristic zero.

## Joining the determinant components

The compactification is used on the **vector** lattice. Every boundary face carries a complete polynomial in the signed active coordinates, with all derivatives unable to vanish on its torus by the summation and descent identities. The corresponding ample linear system gives finiteness even over exceptional directions since it is base-point free everywhere. Projection and scaling therefore use the actual degree \(N=(2k)^n\).

I checked the [angular lemma](A_SYMMETRIC_POWER_MONODROMY.md), including the binary base and the need for nonzero sum of a generic kernel vector on **each** component. In its notation
\[
 \sum_j \partial_j G_i
    =\partial_i h_k+x_i\partial_i\sum_j\partial_j h_k
    =h_{k-1}+(q+k)D_i h_{k-1}.
\]
Consequently \(C\) pairs nontrivially with the general kernel on each component of \(W_q=0\), since \(h_{k-1}\) is coprime to \(W_q\). On \(h_{k-1}=0\), where the matrix \(H\) is invertible, the same identity gives the claimed \(C^tH^{-1}C\). These two checks are needed for different local intersections.

In the homogenized determinant the leading section is reduced. Its angular factors restrict to every coordinate hyperplane in their full positive degrees, and the product restriction is \(h_{k-1} W_{n-1}\) there. It has no coordinate factor for \(n-1\ge2\). Thus on a general component of each such intersection one really can choose local square roots for the remaining coordinates. The two terms in the exact block expansion have the following effects.

* Along \(h_{k-1}=0\) the first term supplies the product of the omitted coordinate \(u\) with a nonzero tangential differential. Along \(W_{n-1}=0\) it supplies the analogous product with the determinant differential.
* In both cases the coefficient multiplying \(u^2-4s^2\) is a unit by the angular checks. Thus the quadratic initial form has rank at least three. A nontrivial analytic factorization would factor it into linear forms and have rank at most two.

Distinct coordinate components are joined by the second block computation. The corrections defining its two new parameters from \(X_i,X_j\) have no independent linear term in \(s\), since every such correction has a factor \(X_i\) or \(X_i^2-4s^2\), and similarly for \(j\). This matters for the weight-four initial equation. The off-diagonal unit is genuinely nonzero generically. At the positive diagonal the comparison reduces to
\[
 \frac{(k-1)^2 h_{k-1}^2}{k^2 h_k h_{k-2}}
 =\frac{(k-1)(q+k-2)}{k(q+k-1)}<1
\]
for the \(q=n-2\) remaining entries, including \(q=1\). Give the tangential variations weight one as well. The initial form \(\alpha\beta-c s^4\), \(c\ne0\), is irreducible by primitivity as a linear polynomial in \(\alpha\). Thus this test proves local irreducibility also in the full neighborhood. The resulting incidences join all factors at infinity. A nonconstant homogeneous factor cannot disappear there since the leading section is nonzero. This proves global irreducibility.

For the return to the torus the two endpoint tests can be made on the smooth part of the determinant. With the other \(n-2\) entries large, the normalized leading equation in the two finite coordinates is a unit times \(x_i x_j\). At \(x_i=\pm2,\ x_j=0\) it solves for \(x_j\) with \(x_i\) still a coordinate. Paths on the connected smooth open let one compare all endpoint meridians. Since the label changes are abelian square-root changes, moving their base points does not alter the generators. The two endpoints change the same vector label and differ in their action on \(\sqrt{\prod(x_i+2)}\). This is the extra Spin square root on the open in question, because it equals \(\prod(1+t_i)/U\) with \(U^2=\prod t_i\). Thus ordering these signs introduces no splitting. Finiteness and flatness of the torus-coordinate coverings rule out components supported only over a smaller locus.

## The contact and the sign comparison

On the \(q=n-1\) active coordinates the hyperplane-contact test uses the reciprocal of \(h=h_{k-1}=0\). Differentiating \(h(1/z)\) in reciprocal coordinates on this torus gives the projective vector \([G]\), up to sign, since \(G_i=x_i h+x_i^2\partial_i h\). Clearing a denominator affects only the common scale on the zero locus. Because \([G]\) is finite, the image has hypersurface dimension. Biduality gives generic recovery of the contact point. Equivalently, differentiate the incidence identity along the image. Its tangent space has a unique projective annihilator, the original reciprocal point. In the binary case distinct points correspond to distinct dual points on the projective line, so this step remains valid component by component.

On a general such image point no coordinate vanishes. At a torus point of \(h=0\), a derivative is generically nonzero on each component by smoothness and symmetry in higher dimension (or by coprimality with the lower-degree derivative), and by simplicity and homogeneity on binary points. No angular preimage on a coordinate hyperplane can supply that target. Thus there is precisely one inverse with \(L=h^k/G_1^{k-1}=0\), étale for the angular map by the determinant lemma. Under a small target perturbation there is just one small \(L\)-value by properness. On the general fiber every equality class of \(L\) has the same size, by transitivity. This proves separation.

If a signed change carries one general \(L\)-value to another up to a fixed sign, it carries the entire set of values accordingly by conjugacy. Thus the zero images agree under that change, by finiteness over the \(G_1\ne0\) chart. Duality forces the signed change to preserve the reciprocal hypersurface and hence the original one on its torus. The reduced homogeneous form, without coordinate factors, must go to a scalar multiple of itself. Its consecutive monomials force a common sign.

There is a final subtlety. A common change of target signs leaves the *projective* target unchanged. Initially a comparison of two \(h\)-values up to sign can still give \(L'=-L\). This would make the whole general set of \(L\)-values invariant under negation. The unique small value near the contact just used can be taken nonzero. Its negative would be a second small value, impossible. Therefore \(L'=L\), and the projective points agree. Their affine scale ratio \(\zeta\) satisfies \(\zeta^k,\zeta^{k-1}\in\{1,-1\}\), so \(\zeta=\pm1\). This verifies the claimed exhaustive list before entering the deformation.

## Capturing and separating actual folds

The generic direction with one target coordinate zero has no other zeros. Thus the centers in the vector compactification can occur on facets or on the indicated ridges. At a facet-interior point the angular equation is \(h_{k-1}\) on a repeated alphabet. The derivative in the repeated variable is twice either corresponding ordinary derivative, so a singular zero there would be singular before repetition. Hence the pullback of the angular hyperplane is reduced. Combined with finiteness and generic separability on each component this gives angular étaleness. A radial power times a unit can be made a pure power by changing the normal parameter. The angular derivative remains invertible near that point, excluding competing folds off infinity there.

At a ridge, ratios of the signed large coordinates stay bounded above and below relative to one another. This follows even from their \(k\)-th powers by using ratios of vertex monomials. The omitted coordinate and its inverse are of lower order. The nonvanishing initial moment therefore sets the common magnitude to order \(s^{-1}\) in the proof's scaling. The general active inverse set has \(h\ne0\). Now the derivative in the omitted \(x_i\) has leading term \(s^{1-k} h\), so bounded scaled \(F_i\) excludes both zero and infinity in its torus coordinate. This accounts also for approaches at rates intermediate between those suggested by particular charts. Working directly with the large signed coordinates \(a_j/s\) lists the affine scale choices even if the toric compactification is singular along the ridge.

The active equations have invertible Jacobian there. Solving them at fixed small coordinate \(t\), the order-one logarithmic displacement is \(-(x+e)H^{-1}C\). The direct order-one correction to the omitted derivative is \((2x+e)h_{k-2}\). Combining them and using \(x=0\) at \(t=\pm i_{\mathbb C}\) gives
\[
  \pm2i_{\mathbb C}\big(h+s e(h_{k-2}-C^tH^{-1}C)+O(s^2)\big).
\]
The leading critical points are simple since the second logarithmic derivative of \(t-t^{-1}\) there is nonzero. Their motions cannot alter that first correction. The correction coefficient in B is generically nonzero by the same positive-diagonal computation above, now with \(q=n-1\). When the active vector is negated the two displayed terms have opposite relative parity. Thus any coincident leading values split in B. In C and D the two possibilities are exchanged by an actual deck map, with the omitted critical coordinate transformed consistently. There is no other competing label. Invertibility on the active equations proves these are genuine folds of the full affine inverse.

Finiteness, the exhaustive limit argument and variation of the remaining targets therefore produce an open branch patch with exactly one orbit. Irreducibility gives the generic degree of the critical mapping. The determinant contributes the class of \(n\) target hyperplanes with no boundary component, since each facet has spanning positive log Hessian at the positive point. Projection gives degree \(nN\) with multiplicity, hence \(nN\) in B or \(nN/2\) in C and D for the reduced hypersurface.

## All-rank lifts and return

Here is a second way to handle the central and pairing shifts. It uses only finiteness once the ordinary branch theorem is known. Each simply connected deck group appearing in the theorem is abelian. On a general transverse disk all limiting ramified inverse points have trivial stabilizer, since translations act freely and translated inversion has finite fixed set. Each meridian exchanges two deck orbits by opposite shifts and fixes all other sheets. Connectedness and generation by affine meridians give precisely the sum-zero group by the [matching argument](CONICAL_INERTIA_THEOREM.md).

On the quotient only the total could increase. The following argument checks the upper bounds directly.

* In B lift the product on the vector torus. It is constant by finiteness. Compute each coordinate on its corresponding zero-output wall. The branch is nonlinear irreducible, so this can be done at a regular value of the map. Inverting that coordinate pairs all nonfixed contributions with their reciprocals. On \(t_i=-1\) the remaining map has the same signed simplex faces as before in rank \(n-1\), because pinning one argument changes no top term. Thus the number contributing a minus sign is \((2k)^{n-1}\), even. The product is the identity and its Spin lifts are Weyl-fixed. Hence the spin total stays zero.
* In C and D of even size the effective torus has the root lattice. Its constant product is Weyl-fixed, so the Cartan column test in the [general transfer proof](SIGNED_TRANSFER_AND_ESCAPE.md) makes it the identity. Its lifts are again Weyl-fixed.
* In odd size a quotient reflection permutes the free deck orbits over a general wall point since the whole map is étale there. Contributions on exchanged orbits cancel by squaring. On a fixed orbit a nonzero shift would require \(s t=g t\) for a nontrivial deck operation \(g\). A translated inversion gives a locus of dimension at most one by the eigenvalues of the reflection, insufficient already in rank three. In type D an additional spin translation cannot equal the action of a coordinate swap, since the latter fixes \(U\), and all root reflections are conjugate.

This proves the stated Weyl groups of inverse permutations, meaning the groups after forgetting the marking. Equivariance over regular semisimple targets and geometric integrality of the generic conjugacy orbit transfer these groups to the Lie base.

## Full branch-line computations in characteristic zero

Run the [independent checker](tools/check_signed_symmetric_audit.py) from this directory with assertions enabled.

~~~sh
sage -python tools/check_signed_symmetric_audit.py
~~~

All six tests passed. The optional flag `--quick` skips a redundant direct rational characteristic polynomial calculation in the three quadratic cases. Every critical algebra is still built over the rationals.

Use the line
\[
 h=(1+2s,\ 2-3s,\ 3+5s).
\]
The character is built afresh by enumerating multisets of vector weights, subtracting the trace character where appropriate, and grouping opposite exponents by the recurrence for \(t^j+t^{-j}\). With \(Q_i=\partial_{x_i}\Phi\), impose the equations in \(x_1,x_2,x_3,s\)
\[
 (x_i^2-4)Q_i^2=h_i^2,\qquad
 \det\!\left(\operatorname{diag}(x_i Q_i)
       +\operatorname{diag}(x_i^2-4)(\partial_j Q_i)\right)=0.
\]
The last determinant is the actual torus log Jacobian, moving one diagonal factor through the determinant. At points with all \(h_i\ne0\) these equations give the full critical scheme over the line, since \(y_i=h_i/Q_i\) recovers \(t_i=(x_i+y_i)/2\), also scheme-theoretically.

| Rank-three family | \(k\) | Rational algebra length | Distinct complex line parameters |
|---|---:|---:|---:|
| B | 2 | 192 | 192 |
| C | 2 | 192 | 96 |
| D | 2 | 192 | 96 |
| B | 3 | 648 | 648 |
| C | 3 | 648 | 324 |
| D | 3 | 648 | 324 |

For precision, the following is the transfer argument used by the script. Compute the exact rational Gröbner basis with weights \(1,1,1,k\), and count its standard monomials. The monic basis coefficients are integral at 65537. Division by monic polynomials then makes the same standard basis a free lattice at this prime. Spanning follows by division and independence over the rationals suffices for independence over the localization. In particular reduction computes the reduction of the actual characteristic polynomial of multiplication by \(s\). In the three cases \(k=2\) the full rational characteristic polynomials were also computed and checked against their reductions.

The reduced characteristic polynomial has no root with a zero target coordinate, so neither does the characteristic-zero polynomial. The reduced number of distinct roots, computed by gcd, is a lower bound on the characteristic-zero count. In C and D negating \(x\) pairs all solutions over each line parameter. The checker excludes a solution at the origin exactly. Hence there are at most half as many distinct parameters as the algebra length in those two types. In B the length itself is the upper bound. In every case the reduced lower bound reaches this upper bound. Thus the table gives exact characteristic-zero counts, and the critical scheme on the line is reduced everywhere. This argument does not infer characteristic-zero completeness from an unbounded modular point search.

Finally, a reduced point of the displayed square system has full differential rank. On the torus this implies corank one of the gradient derivative, transversality of the line to its image, and nonvanishing of the derivative of the determinant along the kernel. These are precisely ordinary transverse folds. Thus the tests check the claimed separation on complete branch-line intersections independently of the ridge expansion. They do not by themselves prove all-rank irreducibility.
