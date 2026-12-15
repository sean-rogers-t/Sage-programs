# All symmetric vector tensors in the signed classical groups, without a stable bound

## Theorem

Let \(n\ge3,\ k\ge2\). Take highest weight \(k\epsilon_1\) in type B, C or D, with \(D_3\) interpreted through its vector model. These are the symmetric powers in C and the traceless symmetric tensors in B and D. Use the irreducible representation of the simply connected group and the trace Springer–Cayley map over \(\mathbb C\).

Put \(N=(2k)^n\). The vector torus map is finite of degree \(N\). The effective degree \(m\) is \(N/2\) for even \(k\) in C and D, and \(N\) otherwise. The group degree on the simply connected form is \(N\) in C and \(2N\) on Spin. Write \(E(D,p)\) for the group on \(p\) regular torsors of the abelian group \(D\), allowing all permutations of the torsors together with shifts whose total is zero.

* In B for all \(k\) and in C and D for even \(k\), the effective group is \(S_m\). The full group is \(E(C,m)\), where \(C\) is the spin kernel in B and the entire center otherwise.
* For odd \(k\) in C and D the effective group is \(E(C_2,N/2)\) on pairs interchanged by \(t\mapsto-1/t\). This is the full answer in C. The full D group is \(E(C_2^2,N/2)\), using the spin translation and a central lift of the pairing.

These groups hold on the ordered Cartan, on the simultaneous Weyl quotient and over the Lie algebra. The **whole** reduced ordered branch hypersurface is irreducible, of degree \(nN\) in B and \(nN/2\) in C and D. The critical divisor is irreducible even on the simply connected torus. There is one orbit of ordinary folds over a general branch point under the indicated deck operations.

This removes the stable restriction on this entire family. Rank two has the separate [polygon proof](RANK_TWO_VERTEX_MONODROMY.md), including its own extra sign rules. For \(k=1\) use the [vector calculation](VECTOR_AND_SHORT_ROOT_MONODROMY.md). The tensor character is standard. The map is [Kostant–Michor](https://arxiv.org/abs/math/0109066) in [Rogers coordinates](https://arxiv.org/abs/1701.01538). The inverse and branch assertions are project deductions.

## Compactification

Write \(x_i=t_i+t_i^{-1}, y_i=t_i-t_i^{-1}\). The character is
\[
 \Phi(x)=[z^k]\ B(z)\prod_{i=1}^n(1-x_i z+z^2)^{-1},\qquad
 B(z)=1+z,\ 1,\ 1-z^2
\]
in B, C and D respectively. Let \(h_j\) denote complete homogeneous polynomials, and \(e=1\) in B, zero otherwise. The top two homogeneous terms are \(h_k+e h_{k-1}\). We use the logarithmic gradient \(F_i=y_i\Phi_i\), where subscripts denote partial derivatives in \(x\).

The vector Newton polytope is the crosspolytope with vertices \(\pm k\epsilon_i\). Each proper face carries \(h_k\) in the signed variables on that face. In particular it has no singular torus zero. For completeness
\[
 \sum_i\partial_i h_j=(q+j-1)h_{j-1},\qquad
 \partial_i h_j=h_{j-1}+x_i\partial_i h_{j-1}
\]
in \(q\) variables give this by descent, including every coordinate face. On the normal toric compactification the sections \([1:F]\) thus have no common zero. Pairing with a supporting normal recovers a nonzero multiple of the face character itself and the remaining equations test its tangential derivatives. Ampleness gives finiteness, and normalized volume gives the degree \((2k)^n\). The affine chart pulls back to the torus since zero lies in the interior.

We need an angular input in \(q\) variables. Put \(D_i=x_i\partial_i,\ G_i=D_i h_k,\ H=(D_jG_i)\), \(W_q=\det H/\prod x_i,\ h=h_{k-1}, U=h_{k-2}, C=D h\). The map \([G]\) on projective space is finite by the same no-base-point test. The [angular determinant lemma](A_SYMMETRIC_POWER_MONODROMY.md) proves for \(q\ge2\) that \(W_q\) is squarefree, coprime to \(h\), and a general kernel on each component has nonzero coordinate sum. We use its identity
\[
 H(1/x_i)_i=(q+k)C+h\mathbf1.
\]
In particular on \(h=0\) with \(H\) invertible,
\(C^tH^{-1}C=(q+k-2)U/(q+k)\). On a general point of each \(W_q=0\), \(C\) pairs nontrivially with the kernel. Also \(W_q|_{x_i=0}=h W_{q-1}\) in the remaining variables. In one variable \(W_1=k^2x_1^{k-1}\).

## One irreducible critical equation

The logarithmic determinant
\[
 J=\det\big(\operatorname{diag}(x_i\Phi_i)+
                 \operatorname{diag}(y_i)(\Phi_{ij})\operatorname{diag}(y_i)\big)
\]
is a polynomial in the \(x_i\), since \(y_i^2=x_i^2-4\). Homogenize it with \(s\), writing \(X_i=s x_i,\ Y_i=s y_i\) and replacing \(\Phi\) by \(s^k\Phi(X/s)\) in the displayed matrix. At \(s=0\) the determinant becomes
\((\prod X_i)W_n\), squarefree with no coordinate in \(W_n\). We show all these components at infinity belong to a single global factor.

### A coordinate meets every angular factor

At \(s=0,\ X_i=0\) let \(u=X_i\). The remaining matrix is \(H\) on \(q=n-1\) variables and the off-diagonal column divided by \(Y_i\) specializes to \(C\), using the local choice \(Y_j=X_j\) there. In a neighborhood write \(M\) for the remaining matrix, \(B\) for this divided column, and \(f=s^k\Phi(X/s)\). The exact determinant is
\[
 u f_i\det M+(u^2-4s^2)(f_{ii}\det M-B^t\operatorname{adj}(M)B).
\]
Every homogeneous factor of \(W_n\) meets \(u=0\) in a component of \(hW_q=0\), by restriction in full positive degree. There may be coordinate zeros in dimension one, which is why we use \(q\ge2\). At general projective points of these intersections the remaining coordinates are nonzero.

At \(h=0\), \(M\) is generically invertible and \(f_{ii}-B^t M^{-1} B\) specializes to \(2U-(q+k-2)U/(q+k)\ne0\). Here \(h\) is smooth, and \(U\) does not vanish identically on any component, by smooth projective irreducibility for \(q\ge3\) and consecutive geometric sums for \(q=2\). After division by \(\det M\), the initial quadratic therefore has rank at least three, from \(u\,dh\) and the nonzero \(s^2\) term. At \(W_q=0\), \(f_i=h\ne0\) and \(\det M\) has a simple tangential derivative. The second parenthesis is nonzero by the kernel pairing. Again the quadratic has rank at least three. In both cases the germ is irreducible, joining the coordinate to the angular component.

### Two coordinate components are joined too

At \(s=0,\ X_i=X_j=0\) choose the other \(q=n-2\) coordinates general, so \(H\) is invertible and \(h\ne0\). Eliminate this block. Write \(\alpha,\beta\) for the two remaining diagonal entries after elimination. Their independent linear parts are \(hX_i,hX_j\). The determinant up to a unit is
\[
                \alpha\beta-(X_i^2-4s^2)(X_j^2-4s^2)B^2
\]
where \(B\) specializes to \(U-C^t H^{-1}C\). This is nonzero generically. At all remaining coordinates one,
\[
 C^tH^{-1}C=\frac{(k-1)^2 h^2}{k^2 h_k}<U
\]
by the binomial formula for the complete functions, also valid for \(q=1\). Give \(\alpha,\beta\) weight two and \(s\) weight one, working transversely at a general stratum point. The \(X_i,X_j\) have weight at least two in these regular coordinates. The initial form \(\alpha\beta-16 B(0)^2s^4\) is irreducible. Thus the germ joins both coordinate components. Every nonconstant global factor would meet infinity in full degree. This completes irreducibility of \(J\) in \(x\).

### Restoring the torus coordinates

On this irreducible hypersurface each of \(x_i=2,-2\) has a simple intersection somewhere away from the other endpoints. One way to see this is to keep \(x_i,x_j\) finite and take the other vector coordinates of size \(s^{-1}\) in a general direction. Divide the determinant by the powers contributed by the invertible large block and the common first powers of \(s\) in the two small diagonal entries of the homogenized Schur complement. The leading equation in the finite coordinates is a unit times \(x_i x_j\). For \(x_i\) near either endpoint it can be solved for \(x_j\) near zero, giving smooth points transverse to the prescribed endpoint wall for small nonzero \(s\).

Continuation on the complement in \(J=0\) therefore flips the signs of the \(y_i\) independently. Each endpoint loop flips the corresponding sign and no other. The cover by the vector torus there is connected. The extra Spin choice is labeled by \(P_+^2=\prod_i(x_i+2)\). Only the loop at \(-2\) changes that label. Taking both loops for the same coordinate supplies the spin translation too. Finite flatness of the coordinate covers and generic étaleness now give an irreducible reduced critical divisor on the actual torus. The determinant is the actual one up to a unit or a nonzero constant under étale isogeny.

## Separating ridge inverses by a Gauss map

For \(q=n-1\ge2\) let \(b\) be a general vector of length \(q\). For each sign vector \(\sigma\), use every affine solution \(a\) of
\[
                     G(a)=\sigma b .
\]
We claim that equality up to sign of \(h(a)\) between two labels forces \(\sigma'=\pm\sigma\) and \(a'=\zeta a\), with \(\zeta^k=\pm1\) of the same sign and \(\zeta^{k-1}=\pm1\). All these values are nonzero for general \(b\).

To prove it, first forget common scale. On projective space use the rational function
\[
              L=h^k / G_1^{\,k-1}.
\]
On the angular fiber over a general \([G]\) it separates all inverse points. Indeed the locus \(h=0\) maps generically one-to-one onto its image, with \([G]\) étale there. Étaleness follows from the angular lemma. For uniqueness, substitute reciprocal coordinates on the torus. On \(h=0\) the projective vector \(G_i=x_i^2\partial_i h\) is, up to common sign, the Gauss map of the reciprocal hypersurface. Finiteness gives a hypersurface image, hence biduality in characteristic zero gives generic degree one. In the binary case each distinct point goes to its own distinct dual point. For \(q\ge3\) the smooth projective hypersurface is irreducible. At a general such image point \(G_1\ne0\), since no derivative is identically zero there (or directly by the binary formula). Thus among all angular inverses only one has \(L=0\). This inverse is a separate local sheet. The finite proper map keeps all others away from zero nearby. On a general fiber equality of \(L\) partitions the inverses into equal-sized sets by transitivity. The isolated sheet proves the sets are singletons.

If two differently signed targets gave matching values of \(L\) up to a constant sign on general fibers, their two full sets of values would coincide up to that sign. Indeed these are conjugates over the same target function field, also after applying a sign change to the target. Thus the zero images just used would agree after that sign change, by properness over \(G_1\ne0\). Their projective closures would agree. Duality then makes the reciprocal \(h=0\) invariant under the sign change (also for the finite binary set). On the torus this is equivalent to preserving the original \(h=0\). The reduced homogeneous form has no coordinate factors, and contains every monomial of degree \(k-1\), so only a common sign can preserve it. Once the target signs agree up to a common sign, the projective targets agree. A possible negative proportionality between the \(L\)-values is still excluded. It would preserve their whole set, impossible near the dual hypersurface where exactly one value is small, and is nonzero for a nearby general target. Thus the \(L\)-values agree and the projective labels coincide. Restoring the affine scale gives the claim.

In particular only \(\zeta=1,-1\) survive. For even \(k\) the latter has the same sign vector. For odd \(k\) it has the opposite sign vector.

## The local folds and the coefficient that separates type B

Use a new small scalar \(s\) and prescribe \(F_j=s^{-k} b_j\) for all but coordinate \(i\). Leave \(F_i\) free with \(s^{k-1} F_i\) bounded. The target direction at infinity is general in the hyperplane with coordinate \(i\) zero.

Every possible limiting center lies over this direction on the toric boundary. At a facet-interior point the angular map is unramified over its general point. Indeed the pullback there of the target coordinate equation is \(\partial_i h_k=0\), the complete function \(h_{k-1}\) on the alphabet with coordinate \(i\) repeated. This is reduced. A singular torus zero would give a singular zero before repetition, by symmetry of the two equal partials. Finiteness and separability on each component then imply generic unramifiedness even in the normal direction of the angular map. The full map is unramified off infinity sufficiently near these points. In a primitive radial coordinate the inverse radius is a power times a unit, and after absorbing the unit the angular Jacobian stays invertible. Lower faces other than the ridges omitting \(i\) map into other or smaller coordinate subspaces.

At such a ridge choose signs \(\sigma_j\) on the other coordinates and put \(t_j^{\sigma_j}=a_j/s\). The limiting leading equation is \(G(a)=\sigma b\). Here is a check on possible other scales. Along any approaching arc the \(t_j^{\sigma_j}\) grow comparably with nonzero limiting ratios, and both \(t_i,t_i^{-1}\) are smaller in magnitude than this common scale. These are exactly the strict face conditions from ratios of the vertex monomials. The leading vector never vanishes, so the common scale has order \(s^{-1}\) and the limiting \(a\) exists after a finite base change. Since \(h(a)\ne0\), the leading coefficient of \(\Phi_i\) has exact order \(s^{1-k}\). Bounded \(s^{k-1}F_i\) forces \(t_i\) to stay finite and nonzero. Thus the indicated charts capture all competing folds, by curve selection or properness.

Write \(t=t_i,\ x=t+t^{-1},\ y=t-t^{-1}\). At fixed \(t\), solve the other equations analytically for \(a(s,t)\) starting at \(a\), using the invertible logarithmic matrix \(H(a)\). In the scaled character the first two terms are \(h_k(a)+s(x+e)h(a)\). The logarithmic first correction to \(a\) is therefore \(-(x+e)H^{-1}C\). In the derivative with respect to \(x\), the next term contributed by the small variable and the prefactor is \((2x+e)U\), since \((1-xz+z^2)^{-1}\) starts \(1+xz+(x^2-1)z^2\). Inverse powers from the other large variables cause no first-order change in that derivative. Consequently
\[
 s^{k-1}F_i
 = y\left[h+s\left((2x+e)U-(x+e)C^tH^{-1}C\right)+O(s^2)\right].
\]
At \(s=0\) there are precisely two simple critical points, \(t=\pm\sqrt{-1}\). Both persist as folds. The motions of these points do not affect the first correction to their critical values. Thus those values have expansions
\[
              \pm2\sqrt{-1}\,[\,h+s e(U-C^tH^{-1}C)+O(s^2)\,].
\]
The displayed correction for \(e=1\) is generically nonzero, by the positive evaluation already used. Under \(a\mapsto-a\) the two coefficients in brackets acquire **opposite** relative signs. Indeed they have degrees \(k-1\) and \(k-2\). Thus in B every leading coincidence is separated at the next order. In C and D the only two labels still compatible are exactly related by simultaneous negation for even \(k\) and \(t_j\mapsto-1/t_j\) for odd \(k\), including the corresponding critical choice at \(i\). These are exact symmetries, not just agreements to first order.

There are no additional critical points near the chosen branch by the preceding exhaustion. Varying the remaining target coordinates and the small scalar gives genuine local folds. Equivalently fix one sufficiently small nonzero scalar and vary \(b\) in an open neighborhood, obtaining an open branch patch. Finiteness and irreducibility of the critical divisor show that the generic branch has exactly this multiplicity everywhere in the sense of mapping degree.

## Degree, monodromy and change of base

On the vector compactification the determinant is a section of \(n\) times the polytope bundle. It has no entire facet component, since the leading logarithmic Hessian on each facet is nonsingular at positive facet coordinates by spanning. Projection against \(n-1\) target hyperplanes therefore gives total degree \(nN\) before dividing by the critical mapping degree. This degree is one in B and two in C and D, as just proved.

On full points the indicated central translations and possible lifted pairing act freely at a general branch inverse. Every meridian is a supported matching exchange of two deck orbits. Its total shift is zero. The spanning-tree argument of the [conical theorem](CONICAL_INERTIA_THEOREM.md), using here generation by all affine meridians and connectedness, proves exactly the stated ordered groups.

For rank at least three a general point of a reflection wall is unbranched. The branch is irreducible of degree greater than one, and the finite torus cover is flat between smooth spaces. Weyl return commutes with the deck operations and can only add a total shift. At the general wall fiber a reflection permutes deck orbits. Exchanged orbits cancel in the abelian total. A fixed orbit contributes nothing unless a point \(t\) satisfies \(s_\alpha t=g t\) for a nonidentity deck element \(g\). For central inversion the solution locus has dimension at most one (the negative eigenspace dimension of a reflection), too small. For central translation its label must be in the coroot subtorus. In C and D no nonidentity center element lies there, as the corresponding Cartan column has gcd one. In B we give a direct product argument instead. The product of all vector points is one by finiteness and inversion symmetry, including the odd multiplicity of each two-torsion point over zero, as in the [rank-two argument](RANK_TWO_VERTEX_MONODROMY.md). Choose Spin origins with product one. Weyl return preserves that condition. This proves the unmarked answers. Conjugation over regular semisimple targets with geometrically integral generic orbit gives the Lie answers as in the [adjoint proof](EXCEPTIONAL_ADJOINT_MONODROMY.md).

The two pieces needed for this extension were irreducibility after restoring the signs and separation using the **next** term in B. Simply applying the leading face comparison would leave an extra candidate pairing in odd orthogonal type.
