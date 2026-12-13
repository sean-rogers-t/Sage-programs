# A symmetric group for every strictly dominant E6 character

For the joint statement and exact computation of the allowed rotation sums see the [strict exceptional theorem](STRICT_EXCEPTIONAL_MONODROMY.md).

## Statement

Let \(G\) be simple and simply connected of type \(E_6\) over \(\mathbb C\). Take the irreducible character with highest weight \(\lambda\) and all six Bourbaki labels \(l_i>0\). Write \(C=\ker\pi_\lambda\), \(M=Q+\mathbb Z\lambda\), where \(Q\) is the root lattice, and let \(m\) be the degree of the Springer–Cayley map on the effective torus \(T/C\) with character lattice \(M\). Then **all permutations of the \(m\) effective inverse points occur** over the ordered Cartan target. This remains true for the simultaneous Weyl quotient. On actual inverse points, including over the Lie algebra target, the group is
\[
 \left\{(c_1,\ldots,c_m;\sigma)\in C^m\rtimes S_m:
                         \sum_i c_i\in B\right\}.
\]
For \(\lambda\notin Q\), \(C=0\). For \(\lambda\in Q\), \(C=\mathbb Z/3\) and \(B\) is determined by the [torus product rule](GENERAL_ROTATION_FORMULA.md). Multiply all effective inverse points in their torus over the rational target. This is a rational torus-valued function. Reduce its divisor valuations modulo the simply connected cocharacter lattice and take the subgroup generated. This gives \(B\). Equivalently take field norms on a character basis. Self-duality implies \(B=0\). The parity proof below supplies no extra rule simplifying this separate test for general non-self-dual root-lattice weights.

The key deduction is **an odd nonconical meridian for every strictly dominant E6 weight**. This settles the even-versus-all permutations question left by [arithmetic progressions](E6_ALL_DIRECTIONS.md). The argument also works for the weights in the earlier [self-dual proof](E6_SELF_DUAL_SYMMETRIC.md). We do not infer uniqueness of the general complex critical inverse from a count modulo two.

Published inputs include the [trace projection of Kostant and Michor](https://arxiv.org/abs/math/0109066), [Rogers's torus formula, Theorem 1](https://arxiv.org/abs/1701.01538), and the Weyl character formula. The monodromy argument is a project deduction. Besides the earlier project results cited below, it uses two companion proofs.

* [The real D5 edge bound](E6_AXIS_SESSION.md) controls high multiplicity for every boundary edge of the projected polygon.
* [Parallel edges](E6_PARALLEL_EDGE.md) handles the exceptional alignment in which the leading target direction of the chosen vertex is parallel to a competing edge.

Work on the effective torus throughout the parity calculation. Under a fixed invertible linear identification of targets the map there is \(F=D\Phi\), the logarithmic gradient of \(\Phi=\chi_\lambda\). The center has odd order. There is no extra twisted-inversion identification. The [regular alternating and lift theorem](REGULAR_LIFT_AND_SIGN.md) supplies all even permutations with every zero-total shift on the lifts. A nonconical meridian has zero total since escape is conical by the [residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Hence its odd sign suffices, independently of the total test. Forgetting the marking adds no translation total by the [transfer theorem](UNIFORM_MONODROMY_TRANSFER.md), also clear from the absence of nontrivial homomorphisms from the reflection group to a quotient of \(C\). Conjugation identifies the Lie algebra group with the unmarked one as in that theorem.

## The entire fixed torus

Normalize squared root lengths to two. The simple roots at \(2,3,4,5\) span a subsystem \(D_4\). Take the elementary abelian group \(S\) of even sign changes in its four vector coordinates. Its fixed Lie plane is perpendicular to this \(D_4\). Write \(\beta_1,\beta_2\) for the orthogonal projections there of \(\alpha_1,\alpha_6\), respectively. They have squared length one and inner product \(-1/2\), by inverting the central Cartan block. The projected nonzero positive roots are
\[
        \beta_1,\quad \beta_2,\quad\beta_1+\beta_2
                         \qquad(8\text{ of each}).
\]
Indeed both end nodes have highest-root coefficient one. Each end simple root projects onto the **central D4 space** as the negative of a different end fundamental weight in that subsystem. Thus each supplies one triality orbit of size eight, with the same outside coefficients. There are no other roots at that pair of outside coefficients since the D4 projection must lie in the same weight coset and have norm one. There are 36 positive roots and 12 central positives. This leaves the third eight. All these facts can also be checked directly in the root list.

The differences \(s\mu-\mu\) for \(s\in S,\ \mu\in M\) span exactly the D4 **root lattice**. Inclusion follows from the reflection formula. At least one of the two triality orbits just used is a half-spin orbit. Flipping two of its signs supplies every D4 root up to sign. This sublattice is saturated even in the E6 weight lattice. Indeed the intersection of its rational span with the weight lattice can enlarge it only by an index dividing both 4 (D4 weight modulo root) and 3 (E6 weight modulo root, using saturation among E6 roots). Thus all of \((T/C)^S\) is one connected plane torus. Its roots-only coordinates have lattice \(\mathbb Z\beta_1+\mathbb Z\beta_2\). The actual lattice additionally includes the projection
\[
    \eta=a\beta_1+b\beta_2,\qquad
    a=(\omega_1,\lambda),\quad b=(\omega_6,\lambda).
\]
The covering degree over the roots-only coordinates is \(q=[M:Q]\in\{1,3\}\). Each real roots-only point has exactly one real lift, since the degree is odd. The \(q\) lifts in general multiply the whole character and gradient by distinct \(q\)-th roots of unity.

The plane reflections in \(\beta_1,\beta_2\) are induced by E6 Weyl elements. Use in turn the longest element of the D5 obtained by adjoining that end to D4. It preserves D4, negates its orthogonal line within D5 (the first vector direction of D5), and fixes the space perpendicular to D5. Hence the six A2 chambers are available as frames for the same restricted character. In the positive chamber the unique projected top weight is \(\eta\). In fact differences from it are nonnegative sums of the \(\beta_i\), and we expose the D4 Levi there. Both coefficients are positive and \(a/2<b<2a\), either by the inverse Cartan matrix or by pairing the strictly dominant \(\lambda\) with the projections of the two simple roots, which add nonnegative central-root combinations. Thus the polygon is the orbit hexagon. Set \(A=a+b>1\). In particular
\[
 3a=4l_1+3l_2+5l_3+6l_4+4l_5+2l_6,
 \qquad 3b=2l_1+3l_2+4l_3+6l_4+5l_5+4l_6.
\]

## The selected real fold

Write \(x_i=t^{-\beta_i}\), \(U=t^\eta\), and let \(c>0\) be the dimension of the highest D4 module. On the plane
\[
       \Phi=cU\{1+8x_1+8x_2+O((x_1,x_2)^2)\}.
\]
For instance group the Weyl numerator by left D4 cosets and take the identity limit on D4 after cancelling its denominator. Only the top coset contributes through linear degree. Every other shifted weight loses at least \(l_i+1\ge2\) in some outside node, by a reduced expression or by tracking the first outside lowering from the top coset. The uncancelled denominator is
\((1-x_1)^8(1-x_2)^8(1-x_1x_2)^8\).

Choose a nonzero real plane vector \(v_0\) with \(\eta(v_0)=0\), and \(v=v_0+\epsilon v_1\) with \(\eta(v_1)=1\). Write \(b_i'=\beta_i(v_0)\), both nonzero with opposite signs. Use small positive \(\epsilon\). The log Hessian kernel equation for \(v\) in the plane is
\[
 x_i\partial_i f=a_i f,\qquad
 f=\frac{v\cdot F}{cU}=\epsilon-8\sum_i b'_i x_i+
                 O((x,\epsilon)^2),\qquad (a_1,a_2)=(a,b).
\]
Indeed log differentiation of \(U\) in \(x_i\) gives exponent \(-a_i\). The linearization is invertible since \(A\ne1\). The unique small solution is real, with
\[
 x_i=\frac{a_i\epsilon}{8(A-1)b_i'}+O(\epsilon^2),\qquad
 f=-\frac{\epsilon}{A-1}+O(\epsilon^2).
\]
Use its real effective lift. This is an ordinary fold in the original six-dimensional problem. The planar log Hessian divided by \(cU\) tends to the rank-one square of \(\eta\). There are no mixed blocks by symmetry. The perpendicular block divided by \(U\) tends to the positive definite weight second moment of the highest D4 module, nontrivial by strict dominance. Finally
\[
        \frac{D_v^3\Phi}{cU}
           =-\frac{\epsilon}{A-1}\sum_i a_i(b_i')^2+
                O(\epsilon^2)
\]
by the first two layers, where \(v\) is held fixed when differentiating. Thus the kernel is simple and transverse to the critical locus.

The image has a smooth local branch with normal \(v\). This branch is nonconical because \(v\cdot F\ne0\). Its planar target has pole order \(A\) in \(\epsilon\), the normal pairing pole order \(A-1\), and the projective direction departs from \(\eta\) to **exactly first order**. In fact \(v_0\cdot F/(cU)=-A\epsilon/(A-1)+O(\epsilon^2)\). Rational pole orders are read on a Puiseux cover.

## Why only real plane competitors matter

Apply the [proper specialization argument](WEYL_PARITY_AUDIT.md) to \(S\) and ordinary real conjugation. Here is how the hypotheses enter.

* Take all generic critical points above the nonconical branch, compactify the torus equivariantly and remember the chosen local image germ and its normal at a very general small real parameter. The germ is stable under these commuting involutions, since the fold giving it is fixed. The [ADE determinant result](ADE_REGULAR_DETERMINANT.md) gives ordinary folds generically above this branch. Alternatively use the weighted specialization there, with weight \(e-1\) at each ramification index \(e\).
* The degree of this generic cycle specializes with multiplicities to an invariant zero-cycle. Use a complete flag of real simultaneous sign parameters on the smooth germ. At each step normalization over a discrete valuation ring and properness preserve degree, including ramified specializations. Points outside the common fixed locus contribute even total degree.
* A fixed toric boundary point is impossible. Any arc limiting there has its nonzero order vector in the relative interior of one strongly convex cone. The limiting target annihilates that vector by zero residue of \(d\Phi=F\cdot d\log t\). Averaging over \(S\) would give a nonzero rational vector in the fixed plane also annihilated by the target. Its nonconstant projective direction avoids all these countably many conditions at very general parameter.
* An interior fixed limit is a real plane point with the specified target and with \(v\) in its log Hessian kernel, by closure of the conormal equations. The selected point contributes exactly one since its critical section is locally isomorphic to the chosen image germ. Thus it suffices to exclude every other real plane solution with those data.

In checking this exclusion we may follow any competing solutions by real Puiseux arcs as \(\epsilon\to0\). If such solutions occur arbitrarily close to zero, real semialgebraic curve selection supplies an arc. The specified local branch of the implicit equations is itself algebraic in that sense, and target equality, the kernel equations, and inequality from the chosen inverse are semialgebraic. We do not need any comparison of higher ambient branch derivatives.

## Competitors at equal height

Move the competing arc to a chamber of the projected A2 by a Weyl frame change, also transporting target and normal. Then \(w_i=\operatorname{ord}_\epsilon x_i\ge0\). The height \(h=aw_1+bw_2\) is at least \(A\), since the gradient divided by \(U\) has no poles in this chart.

If \(h=A\), the competitor's \(f=v\cdot F/(cU)\) has order exactly one. Each equation \(x_i\partial_i f=a_i f\) forces \(w_i\le1\). Thus both equal one, and the leading target line is its vertex line. In the original frame that vertex is either \(\eta\) or \(-\eta\), by equal lengths. The former forces our original solution by implicit uniqueness and the distinct target scalars of the lifts.

For the latter the hexagon must contain opposite vertices, hence \(a=b=L\). The opposite chamber transformation sends the simple plane roots to minus one another. The projected root quotient has odd order, so \(-\eta\) in the orbit forces \(\eta\) in the projected root lattice (Weyl acts trivially on the quotient). Thus \(L\) is an integer and \(q=1\). The leading calculation at the opposite vertex now replaces \(\epsilon\) by \(-\epsilon\) and the \(b'_i\) by their swapped negatives. The two leading \(x_i\) are merely exchanged. Hence \(U=(x_1x_2)^{-L}\) has the same leading coefficient and so does \(cU\), while the leading gradient vector changes sign in the original frame. It cannot give the same value. This also treats balanced projections of non-self-dual weights.

## Higher competitors and the edge expansion

For \(h>A\), the whole gradient divided by \(U\) tends to zero. Both \(w_i>0\) are impossible since the vertex coefficient is nonzero. On an edge, pairing with the growth vector shows that its limiting normalized character vanishes as well. The angular derivative there vanishes too.

Interchange ends in the notation as necessary. Assume \(x_1\to0\), \(y=x_2^{-1}\to y_0\in\mathbb R^\times\). Positive multiplicities exclude \(y_0>0\). Use \(t=x_1\) now as scalar parameter and \(u=\log(y/y_0)\) as local angular displacement. Write the restricted character as
\[
                     P=t^{-a}p(t,u)
\]
with \(p\) analytic, using local choices of scalars and fractional powers. All remaining powers of \(t\) in \(p\) are integral, since weight differences use projected roots. The natural two target components are \(P_1=-t\partial_t P,\ P_2=\partial_u P\). One can also multiply \(t\) by a unit power of \(y\) to use orthogonal log coordinates, which only changes frames by a fixed invertible linear map. Denote the multiplicity of \(p(0,u)\) at \(u=0\) by \(m_0\).

The [edge calculation](E6_AXIS_SESSION.md) gives exactly the following alternatives needed here.

1. \(m_0\le3\).
2. \(m_0=8,\ y_0=-1\), and \(P_i^{\rm sh}=l_i+1\) is even on all five nodes of the D5 obtained by omitting node 1.

Here and below “unit” means analytic and nonzero at the center of the chart. Put \(\delta=l_1+1\). In the second alternative we distinguish the following two cases.

* If \(\delta\) is even, \(p=u^8\) times a unit. Indeed all shifted labels are even, so the Weyl formula factors the normalized character into \(\prod_{\alpha>0}(1+t_{\rm tor}^{-\alpha})\) and a normalized dominant character evaluated at the squared torus point \(t_{\rm tor}^2\). Its edge limit is positive at the squared angular value one. Precisely the eight roots above \(\beta_2\) supply simple angular zeros.
* If \(\delta\) is odd, the expansion takes the form
  \[
       p=u^8 V(t,u)+t^\delta u W(t,u)+O(t^{\delta+2}),
                \qquad V,W\text{ units}.                 \tag{1}
  \]
  Here \(O(t^{\delta+2})\) means analytic divisibility even before angular differentiation. To see the gap, group the shifted Weyl numerator by left D5 cosets. The first two correspond to \(\omega_1,s_1\omega_1\) in the orbit indexing those cosets by \(w^{-1}\omega_1\). Every lower orbit weight loses at least \(\alpha_1+\alpha_3\) from \(\omega_1\), since a simple lowering path must start at 1 then 3. Hence the defects paired with \(\lambda+\rho\) are \(0,\delta,\ge\delta+l_3+1\). The first two angular coefficients are projected D5 characters up to units, signs and monomials. This follows by cancelling the D5 denominator before evaluating on the plane. Remaining denominator factors are units at \(t=0\), and local powers of \(y\) are units. In the second coefficient the shifted D5 label at 3 increases by \(\delta\). The [divided difference proof](E6_AXIS_SESSION.md) shows that coefficient has a simple angular zero at \(-1\). This proves (1).

The distinction between parallel and nonparallel concerns the leading target **in the competitor's frame**. Its radial component is zero only if the original \(\eta\) lies along some A2 root. Since it is strictly dominant this can happen only when \(a=b\), and then only for the two alignments parallel to the competing edge. The [parallel calculation](E6_PARALLEL_EDGE.md) excludes these alignments using the same edge alternatives. We treat every nonparallel alignment next, including ones with \(a=b\).

## Nonparallel edges

Write \(d>0\) for the pole order of \(P_1\) with respect to \(t\). The target has leading nonzero radial component, so \(P_2=O(t^{-d})\), and the ratio \(P_2/P_1\) departs from its limiting value to **exact** order \(d/A\) in \(t\), by the first-order variation on the original branch. Indeed \(t\) has \(\epsilon\)-order \(A/d\). Also
\[
                        0<d<a<A
\]
because the competitor has height \(aA/d>A\).

Along the arc \(P\) has the same pole order \(d\). Differentiate along \(-t\,d/dt\). The result is \(P_1+o(1)P_2\), of pole order \(d\), which proves the claim on Puiseux series. All entries of the planar log Hessian are \(O(t^{-d})\). In fact each row paired with the moving tangent \((1,-t u'(t))\) is the derivative along the arc of one target component, of that bound. Each row also kills \(v\), whose limiting angular component is nonzero since it annihilates the limiting target direction. The two test vectors therefore stay uniformly independent. We have proved
\[
                  p_u=O(p),\qquad p_{uu}=O(p),\qquad
                    \operatorname{ord}_t p=a-d>0.          \tag{2}
\]
These bounds immediately exclude \(m_0\le2\).

### A local slope lemma for a triple zero

Suppose \(m_0=3\). Then \(p_{uu}\) has a simple zero in \(u\) at the origin. Center \(w=u-u_0(t)\) at its analytic zero and write
\[
      p=A_0(t)+B_0(t)w+w^3 V_0(t,w),\qquad V_0\text{ a unit}.
\]
The bounds (2) give \(w=O(p)\), \(B_0=O(p)\), and \(A_0=p+O(p^2)\). Thus \(s=\operatorname{ord}_t p\) is a positive **integer**, even for a fractional Puiseux arc. It follows that
\[
 \frac{p_u}{p}=\frac{B_0}{A_0}+O(p)=e+O(t),\qquad
 \frac{t p_t}{p}=s+O(t)
\]
for some constant \(e\). For the second equation first differentiate at fixed \(w\), using \(tB_0'=O(t^s)\). Passing to fixed \(u\) costs only \(t u_0'p_u=O(tp)\). Hence the target ratio is
\[
             \frac{P_2}{P_1}=\frac{p_u/p}{a-tp_t/p}
                               =\frac{e}{d}+O(t).
\]
This contradicts its required order of departure \(d/A<1\). This local lemma uses only an analytic two-variable numerator and the kernel and growth bounds.

### The order-eight zero

For even \(\delta\), \(p=u^8\) times a unit contradicts \(p_u=O(p)\). Identically zero \(u\) is excluded already by the pole of \(P\). For odd \(\delta\), use (1). Write \(r=\operatorname{ord}_t u>0\), allowing infinity.

* If \(7r<\delta\), the angular derivative has order \(7r\), strictly less than the order of \(p\).
* If \(7r>\delta\), it has order \(\delta\), also strictly less than the order of \(p\).
* If \(7r=\delta\), the second angular derivative has order \(6r\), still strictly less than the order of \(p\).

Each contradicts (2), even if the leading terms of \(p\) cancel.

This exhausts the nonparallel edges. Together with the parallel exclusion and equal-height comparison, only the chosen fold contributes an odd multiplicity to the real fixed count. The proper specialization argument thus gives the odd meridian, proving the theorem.

## Audit and scope

Run the [root and jet check](tools/check_e6_signed_session.py) with ordinary Python. It reconstructs the finite root and lattice data, the coset gap and the projected Taylor coefficients. The companion notes contain the separate checks of the D5 angular bound and parallel exclusion. The decisive inequalities and Puiseux arguments apply to unbounded labels in characteristic zero. A finite root list verifies structural data independent of those labels. Sample coefficient checks are controls on conventions. They do not certify a universal claim by extrapolation.

Strict dominance supplies the top transverse moment, the first-layer formula, the gap to later cosets and the interior projected vertex. Dropping labels to zero requires rechecking these steps. This argument also leaves open whether unseen complex critical competitors over the general branch can be excluded in pairs. Oddness suffices for the individual sign, but independent signs across several weights require more information about their branch divisors.
