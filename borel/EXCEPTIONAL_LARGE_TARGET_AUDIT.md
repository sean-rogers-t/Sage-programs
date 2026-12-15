# Checking the effective degrees at a large target

The single-fold arguments for E6 and E7 count local inverse branches and need a global upper bound. The [earlier degree proof](EXCEPTIONAL_DEGREES.md) uses intersection theory including the nonisolated E6 boundary scheme. Here is a second way to obtain the needed bounds. It uses the root faces and their explicit characters, with a smaller local requirement at the E6 corners. It also explains why simply adding contributions from generic facet solutions is legitimate here. That addition alone could miss solutions with leading cancellation.

The [independent root and axis checker](tools/audit_large_target_axes.py) reconstructs the polytopes directly from the Cartan matrices. Run it separately with `sage -python tools/audit_large_target_axes.py`. It verifies both axis identities layer by layer on all 270 relevant E6 ridges, including saturation of the normal planes. It also checks E7 face types, the angular volume and all 729 candidate cubic torsion points.

## A condition excluding faster escape

Let \(M=D\Phi\) be the logarithmic gradient of a Laurent polynomial on a rank \(n\) torus. Assume its full-dimensional Newton polytope contains zero in its interior and the map is dominant. Work in characteristic zero. Use generic right-hand side \(c/\epsilon\) with algebraically independent coordinates of \(c\), and Laurent–Puiseux series in \(\epsilon\) over an algebraic closure of the coefficient field enlarged by \(c\). This field of Puiseux series is algebraically closed. The substitution preserves the generic degree by algebraic independence. Every inverse has a nonzero valuation vector, since the right-hand side has a pole.

Write \(h\) for the greatest pole order of an individual character term, before cancellation. Necessarily \(h\ge1\). The terms attaining it form an exposed face. If \(h>1\), their leading logarithmic moment vector vanishes. Because the face has positive height, this is the singular-zero condition for its face polynomial, with any monomial trivialization. A simplex supported only at its vertices cannot contribute, by linear independence of the vertex columns.

The following two local tests rule out \(h>1\) whenever they cover the other possible initial zeros.

**Facet of primitive height one.** In normal coordinate \(s\) and unit tangential coordinates \(u\), write \(\Phi=f(u)/s+O(1)\), with the remainder regular at the limit. Here \(\operatorname{ord}s=h\). Vanishing of the leading moment requires \(f(u(0))=0\). The tangent equations imply \(\operatorname{ord}D_u f\ge h-1\) componentwise. Along the arc, differentiate \(f(u)\) by \(\epsilon\,d/d\epsilon\). Each logarithmic velocity of a unit has strictly positive order or vanishes identically. Hence this derivative has order strictly greater than \(h-1\). In characteristic zero \(f(u)\) has that same order if nonzero, since its constant term vanishes. The normal component \(-f/s+O(1)\) now has pole order strictly less than one, contradicting the prescribed nonzero normal component of \(c\). No smoothness of the singular set of \(f\) was used.

**Two intersecting height-one facets.** Assume a smooth normal cone, coordinates \(s,t\) tending to zero, unit tangential coordinates \(u\), and \(\Phi=F(s,t,u)/(st)\). Suppose the limiting tangential Hessian is invertible. Let \(u_0(s,t)\) solve \(D_uF=0\) at that limit. Require
\[
 F(s,0,u_0(s,0))=F(0,t,u_0(0,t))=0
\]
as germs. In particular the critical value \(F_0=F(s,t,u_0)\) is divisible by \(st\). Put \(q=st/\epsilon\). Its order is \(h-1>0\). The actual tangent equations are \(D_uF=q c_u\), so \(u=u_0+O(q)\) by formal implicit solution. Taylor expansion gives
\[
 F=F_0+O(q^2),\qquad
 \partial_sF=\partial_s F_0+O(q),
\]
where the left derivative is at fixed \(u\) and the right derivative uses stationarity of \(u_0\). Consequently
\[
 s\partial_s F-F=O(st)+O(sq)+O(q^2)=o(q).
\]
But the normal equation prescribes exactly \(q c_s\) with \(c_s\ne0\). This contradiction is uniform in the relative orders of the two normal coordinates. The axis identities are essential.

## What remains when \(h=1\)

The leading moment is \(c\), so the exposed roots must span the ambient vector space. Thus the face is a facet. In a primitive radial chart of height \(a\), write
\[
 M=s^{-a}(P(u)+O(s)).
\]
Set \(s=\epsilon^{1/a}v\). At the limit \(P(u)=v^a c\). Each inverse of the angular map \([P]\) at a generic direction contributes \(a\) choices of \(v\). A nondominant angular map contributes none. In the dominant case the angular map is generically étale by equal dimension and characteristic zero. The radial derivative is nonzero at each listed unit. The implicit theorem gives precisely one branch per leading choice and excludes further branches with that choice, even over further ramified series extensions. Distinct valuations or distinct leading points separate the branches. Therefore the effective degree is the sum over facets of height times angular degree, provided all faster escape was excluded. Use the actual facet lattice in computing angular degree.

## Application to E6

All 54 facets have height one. The only possible singular lower faces are the 270 four-dimensional crosspolytopes. The [root chart calculations](E6_ADJOINT_NONPROPER_VALUES.md) give the two-axis hypotheses. Concretely the cross character has four opposite pairs. Its singular zeros have four signs, two of each, and diagonal nonsingular tangent Hessian up to a monomial unit and an invertible change of frame. In either incident demicube extend such a point by leaving the fifth coordinate free. In the chart with
\[
 f=\tfrac12\big(\prod(1+x_i)+\prod(1-x_i)\big)
\]
the four fixed signs make both summands and all first derivatives vanish identically. These curves reach the indicated cross torus as the fifth coordinate goes to the face endpoint. In the unimodular two-normal chart each projects nonconstantly along its axis, which suffices for the critical value to vanish identically there by uniqueness of the tangent solve. Thus no higher pole is possible.

For the angular upper bound use the [five quadratic equations](EXCEPTIONAL_DEGENERATION_WORK.md) in \(u_i=(1-x_i)/(1+x_i)\) and \(z=\prod u_i\). Generic targets avoid the images of all excluded proper subvarieties, including coordinate exceptions and \(z=\pm1\). The norm of \(z-\prod u_i\) over the five monic quadratics has degree at most 81 by growth at infinity. It loses at least 31 factors at zero and 16 at minus one. For generic coefficients it is nonzero, for instance its leading coefficient is nonzero by the large and small root calculation in the [independent audit](EXCEPTIONAL_DEGENERATION_AUDIT.md). Each remaining solution uses up at least one of the 34 remaining degrees, counting coincident \(z\)-values by the length formula for a determinant over the local discrete valuation ring. Reciprocal pairing is free generically and gives two representatives per effective inverse. Thus the full degree is at most
\[
 54\cdot17=918.
\]
The [arithmetic witnesses](E6_ARITHMETIC_MONODROMY.md) lift 2754 distinct simple solutions on the simply connected torus at an algebraically independent ordered target. This proves the matching lower bound without using a prior full-degree count. The independent angular computation gives the same equality by itself.

## Application to E7

All 56 nonsimplex facets have height one. Proper subfaces of these facets also include crosspolytopes. Their five opposite pairs cannot have zero moment, because vanishing of the tangential moments makes each pair equal and the five signed pair values of common nonzero magnitude cannot sum to zero. The other subfaces are simplices. Thus the first local test suffices.

Each of the 576 simplex facets contributes two by its root determinant and height. Each remaining facet has angular degree at most 280. Here is a direct bound. The toric closure of the 27 weight monomials on the effective facet lattice has projective degree 360. The differences generate that lattice. The six hyperplane sections \(Df-b f\) contain 80 distinct Morse base points of cubic torsion, verified from the weights. They are isolated even in this intersection since their tangent derivative is the invertible Hessian. Intersecting successively with hyperplanes bounds the sum of degrees of irreducible components of the final reduced intersection by 360, even if some intermediate components lie in the cutting hyperplane. This follows by applying the degree formula separately to each component cut properly and retaining the others at their original degrees. Thus at most 280 isolated solutions remain off the base. Volume, torsion and Hessian checks are in the [independent reconstruction](tools/audit_e7_facet_independent.py).

The [angular certificate](E7_ANGULAR_CERTIFICATE.md) produces 280 distinct simple effective points on an ordinary facet problem. They persist under generic angular perturbation. Weyl symmetry transports this lower bound to every minuscule facet. Hence the effective degree is
\[
 576\cdot2+56\cdot280=16832 .
\]
The resulting upper bounds use no claim about generic fold multiplicity or the target monodromy group. The nonproper analysis for **bounded** targets is still needed for the branch and inertia statements. This argument and the local tests are deductions here using the identified root data, toric degree formula, Puiseux theorem and elementary local algebra.
