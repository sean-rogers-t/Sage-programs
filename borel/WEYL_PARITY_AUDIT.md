# An independent specialization proof of Weyl parity

## What the argument measures

Suppose a torus log gradient \(F=D\Phi\) over \(\mathbb C\) is generically finite. A fixed linear change of target coordinates is allowed throughout, transported in pairings. Fix an irreducible branch hypersurface \(B\) carrying ordinary folds. Let \(f\) be the number of critical inverse points over its generic geometric point, summed over the specified critical components dominating \(B\). Assume these are generically reduced ordinary folds. In the applications one counts every such point and knows divisorial escape is conical. Thus for nonconical \(B\) the sign of the generic meridian is \((-1)^f\), provided all divisorial ramification there has been included.

Use the effective torus in the **unpaired** application. A parity assertion on all simply connected lifts may be useless when the translation kernel has even order. Counting the individual points on a paired effective torus likewise cannot give the sign on the pairs. We address this distinction below.

Here is an independent proof of the proposed Weyl criterion. It uses ordinary one-dimensional specializations of zero-cycles, without extending an irrational valuation or assuming that the original map is proper. The parity argument is a project deduction. Standard background consists of toric orbit charts, finite normalization over excellent discrete valuation rings, and separability in characteristic zero.

## A marked branch germ and the fixed-arc obstruction

Let \(h\in B\) be the image of a specified ordinary fold \(t_0\). Choose the **local branch germ** \(B_0\) parametrized by that fold. It is smooth, even if the full algebraic hypersurface has several analytic germs at \(h\). Write \(v\) for its nonzero normal covector. Assume a finite elementary abelian two-group \(S\) acts equivariantly on the problem and preserves the chosen germ and the family of generic critical inverses being counted. Initially the actions are linear target symmetries and monomial torus automorphisms, possibly with translations.

Use an equivariant complete projective toric compactification \(\overline T\). For instance take a full-dimensional lattice polytope and the Minkowski sum of its translates under the finite **linear** action. Its normal fan suffices. Take the closure of the critical graph in \(\overline T\times B\), recording also the projective conormal to the smooth part of \(B\). Only components dominating \(B\) are included. For the chosen germ the conormal extends regularly from that smooth part. Every interior limit \(t\) over this germ must satisfy
\[
                     F(t)=h,\qquad v\circ dF_t=0.                \tag{1}
\]
The latter equality holds generically by differentiating on the critical graph, then by closure. For a gradient it is exactly the log Hessian kernel condition in common Euclidean coordinates.

**Boundary test.** An \(S\)-fixed boundary point of this graph over \(h\) would give a nonzero rational cocharacter \(b\), fixed by the linear action of \(S\), with
\(\langle h,b\rangle=0\).

To see this, take any curve arc approaching the point from its dense torus graph. Such an arc exists by taking curve sections and normalizing. If the point belongs to the torus orbit of a cone \(\sigma\), the vector of character orders \(a\) of the arc lies in the relative interior of \(\sigma\). Indeed characters nonnegative on the cone are regular in its chart, and have nonzero value on this orbit exactly when they vanish as linear forms on the cone. The cone is nonzero and strongly convex. Along the arc the residue of the exact differential
\[
                   d\Phi=\sum_i F_i\,d\log t_i
\]
vanishes, so \(\langle h,a\rangle=0\). Every translate of the arc still limits to the same point and target and gives an order vector in the same relative interior with this same zero pairing. Their sum lies in that interior, is nonzero, and is invariant. This proves the test. In particular **one need not choose an invariant arc**.

Consequently there are no such fixed points if the invariant cocharacter space is an axis and \(h\) has nonzero pairing with it. More generally the same holds whenever \(h\) annihilates no nonzero invariant rational cocharacter. This latter condition is available at very general points of an invariant target family not contained in any of the corresponding hyperplanes. The exceptional countable union poses no problem over \(\mathbb C\).

## Why degree survives localization at the germ

Assume the fixed boundary is excluded. Suppose **every** \(S\)-fixed torus solution of (1) is an ordinary fold in the counted family with image germ \(B_0\). Then
\[
          f \equiv
          \#\{t\in T^S : F(t)=h,\ v\circ dF_t=0\}
                                   \pmod 2 .                  \tag{2}
\]
The version most useful for proof asks that just one solution exists, namely \(t_0\). More generally one can count only the fixed limiting points in the graph over the chosen germ, provided each such point is an ordinary fold. The stronger displayed hypothesis avoids deciding which of several germs a competitor belongs to.

Here is a detailed specialization argument.

1. Complete the local ring of the **chosen smooth germ**, using parameters \(x_1,\ldots,x_s\), \(s=\dim B\), which are simultaneous eigenvectors of \(S\). To construct them diagonalize the tangent action and average lifts of a cotangent basis with the corresponding characters. Pull back the graph to this ring, retaining its generic zero-cycle with multiplicities. The fraction field contains the original function field of \(B\), since the germ is dense. This base change preserves the geometric degree \(f\).
2. Specialize along \(x_1=0\), then \(x_2=0\), and so on. At each step localize the current power series ring at the indicated coordinate prime. This is an excellent discrete valuation ring. For a finite residue field extension of a generic closed point of the zero-cycle, normalize this ring in that extension. Over the closed point count all extensions with their ramification multiplicities and push them to the graph by properness. The sum of ramification indices times residual degrees is the original extension degree, by finite freeness of the normalization over the valuation ring. Thus the resulting **effective zero-cycle** still has degree \(f\), even if the closed graph fiber contains positive-dimensional subsets. Each step commutes with the group since the prime is invariant. The final cycle over \(\mathbb C\) is \(S\)-invariant.
3. At an ordinary fold giving the chosen germ the critical source maps locally isomorphically to that germ. In the interior the graph has no additional points over a fixed torus point and specified germ normal. The local inverse critical section therefore contributes one over the fraction field, and one at every specialization. No other contribution can end at this point. More explicitly, in the completion at the point the critical graph over this germ is the graph of the unique formal critical section. Its image after base change to the complete local base is a closed section by separatedness and fills the local ring of the relevant graph component. One can see this by completing again at the closed point, where the map is an isomorphism, and using faithful flatness. Hence all generizations on the counted graph through that point belong to this section. If there are extra germs in the ambient fiber product, take the closure of the generic graph over the chosen base first. In local fold coordinates its image germ is \(B_0\) and the same isomorphism holds. This argument prevents assigning multiplicity one merely from set-theoretic uniqueness.
4. Orbits of the other points of the final cycle have even cardinality and constant multiplicity. This proves (2).

This checks precisely where excess fibers, other branch germs and ramification in the specialization must be allowed. No step replaces a nonproper fiber by its reduced closure and counts the points of that closure without multiplicities.

## How the scalar test fits

For a Weyl subgroup \(S\) as above with invariant direction an axis, each component of \(T^S\) is a translate of the connected invariant one-torus. The gradient lies on the invariant axis there. Use all components, including torsion translates on the actual effective torus. Suppose the resulting scalar function has a simple critical point on one component with nonzero value \(h\), with invertible transverse Hessian. At the point the Hessian is equivariant, so the axis and its complement do not mix. Its kernel is the axis. The second derivative of the scalar function there is nonzero, which gives precisely the ordinary fold condition by eliminating the transverse coordinates. The chosen image germ is invariant and its normal is that axis. Moreover the radial target direction is transverse to this germ at \(h\), so it is nonconical. For another fixed point the condition (1) is exactly scalar criticality on its component. If the chosen point is the only such point at that value, (2) proves oddness. One need not assume the branch is globally smooth or that the other nonfixed critical points of the special fiber are isolated.

## Extensions

**Nonordinary competitors.** An important strengthening is to count each generic critical component with its generic ramification weight \(e-1\), allowing different \(e\)'s. Work away from generic divisorial escape and include all ramified components. At a general point on such a component the map to the branch is separable and dominant, so the differential has rank \(r-1\) there and the conormal equation (1) still holds. Weight the initial effective cycle by \(e-1\). These multiplicities are invariant under every symmetry. A fixed limiting point which is an ordinary fold contributes **one** because its own component has \(e=2\) on a dense open. The proof is otherwise unchanged. Thus a unique such fixed point under the stated exclusion tests proves oddness of the **meridian sign exponent** even if other components have not been classified. Indeed an inertia cycle of length \(e\) has sign \((-1)^{e-1}\). This refinement is used in the [regular F4 argument](F4_WEYL_PARITY.md).

**Compact real test.** For a self-dual character with real coefficients use
\[
             \tau(t)=1/\bar t,\qquad \tau(h)=-\bar h .
\]
The gradient is equivariant for these actions. Take a compact torus fold \(t_0\), so its target is purely imaginary. The smooth image germ is \(\tau\)-invariant. Adjoin \(\tau\) to a commuting elementary abelian Weyl subgroup as above, possibly trivial. The proof still works.

* On the toric compactification conjugation preserves cones and inversion negates them. Choose the fan stable under both. **No boundary orbit can be fixed by \(\tau\)**, irrespective of target or rank of the invariant space.
* Local equations and specialization of cycles are compatible with conjugate-linear action. Choose real parameters for the conjugation on the smooth germ, diagonalizing the commuting sign actions over its real tangent form and averaging lifts. The same coordinate ideals are stable. Closed points off the common fixed set now still have even orbit size.

Thus for parity it suffices to check **compact** fixed critical competitors with the specified value and normal. In the scalar case only the unit circles on the fixed components enter. In particular nonunit roots of a large elimination polynomial need not be tested for coincidence. With no Weyl group at all, a useful sufficient condition for oddness is that a real linear functional on the imaginary target have a unique global maximum on the compact source after composition with \(F\), there be an ordinary fold at that maximum, and its local branch be the specified one. For a nonconical conclusion one also checks nonzero normal pairing. Uniqueness is a genuine hypothesis.

**Other primes and larger fixed spaces.** For a finite abelian \(\ell\)-group acting algebraically, the same proof over \(\mathbb C\) with diagonal parameters gives a congruence modulo \(\ell\). The prime need not be two. The proof also works with any finite \(\ell\)-group preserving a complete coordinate flag of the germ. A nonabelian group need not supply such a flag. For a higher-dimensional fixed target the normal in (1) should be computed at the chosen fold. Merely testing criticality of the unrestricted map forgets information. A fixed fold in the restricted torus with invariant normal and invertible transverse block again gives an ambient fold. When applicable the general boundary test allows one to transfer odd multiplicity from such a restriction.

**Paired caution.** If a central twisted inversion \(j\) identifies sheets one must work on the quotient compactification and count the actual deck orbits. A fixed orbit there may be represented by a point fixed only after composing some group elements with \(j\). One must test every such twisted action. Its linear action on cocharacters changes by a sign, so the original fixed-axis exclusion need not hold. Even the compact involution composed with \(j\) can fix boundary cones. Away from inversion-fixed points one can repeat the argument if the fixed boundary has independently been ruled out and all fixed critical orbits at the chosen germ are ordinary and étale in passage to the quotient. No automatic paired parity assertion follows.

In particular these are sufficient criteria. They do not guarantee that a suitable fixed subgroup or a private scalar critical value exists for every highest weight.
