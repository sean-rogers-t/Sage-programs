# Review of the E wall arguments

This is an internal mathematical check, with separate derivations and
exact computations. There is no external review or priority claim.
Everything here concerns the simply connected complex group with the
trace-normalized Springer–Cayley map for a nonzero irreducible highest
weight. In log coordinates the effective torus, of lattice
\(Q+\mathbb Z\lambda\), maps by \(F=D\chi_\lambda\) up to an invertible
linear transformation. The published inputs include the construction
of [Kostant and Michor](https://arxiv.org/abs/math/0109066) and the
torus calculation of [Rogers](https://arxiv.org/abs/1701.01538).
We also use standard representation theory and, in establishing
alternating containment, the finite doubly transitive classification
cited in the [configuration proof](REGULAR_ALTERNATING_THEOREM.md).
The following monodromy conclusions and audit are project deductions.

## Scope of the conclusions

1. For **every** E6, E7 or E8 weight as above, some ordered
   nonconical meridian is odd on deck orbits (packets). On these
   packets, alternating containment alone suffices to identify the
   entire group, including shifts on the actual inverse points,
   by [the lift argument](WALL_LIFTS.md) and the size check below.
2. Alternating containment holds on **every fundamental ray**,
   including label one and all larger labels. In E8 the actual group
   is symmetric. In E7 every permutation of the pairs occurs with
   every even-total choice of flips. These pairs are central on the
   root lattice and come from twisted inversion otherwise.
   In E6 all packet permutations occur. Off the root lattice the
   packets are singletons. On it they are triples with rotations
   constrained only by the [norm test](GENERAL_ROTATION_FORMULA.md).
   The individual groups hold on all three geometric bases.
3. In E6 the [joint argument](WALL_E6_JOINT.md) also separates
   signs across arbitrary highest weights. Whenever each packet
   action is symmetric, all occur independently and only joint
   triple totals need testing. Separate arguments now give joint
   signs for [all E7 lists](WALL_E7_LAST_RAY.md) and for the
   [two-tensor range in E8](WALL_E8_JOINT.md). All use the
   original trace normalization. This review concerns the
   **individual** inputs used in those further deductions.

None of these deductions implies irreducibility of the full critical
determinant on general mixed supports or uniqueness of a general
critical packet. In particular the asserted odd meridian can
exchange additional pairs.

## The packet size hypothesis is automatic

Here is an independent uniform estimate, useful even off the rays.
For a positive Laurent character with full-dimensional hull containing
zero in its interior, its effective log-gradient degree is at least
\[
             \sum_{\text{facets }S} h_S ,
\]
where \(h_S>0\) is the integral support height at the primitive
effective outer conormal of \(S\).

Indeed take a general target \(y\), and solve \(F(t)=Y y\) as
\(Y\) tends to infinity. For a given facet of height \(h\) and
primitive conormal \(u\), put \(Y=s^{-h}\), \(t=s^{-u}w\).
The rescaled equation at \(s=0\) is \(D f_S(w)=y\), for the
facet sum \(f_S\). The exponents on \(S\) span the vector space
linearly since the affine span has codimension one and positive
height. Hence \(D^2 f_S(1)\) is positive definite, so a general \(y\)
has at least one regular torus inverse for this equation. Multiplying
it by the \(h\) different values \(u(\zeta)\), \(\zeta^h=1\), gives
\(h\) distinct regular solutions by primitivity. They lift uniquely.
Take a common parameter root for all facets. Different facets give
different order vectors \(-u/h\), so the contributions add.

The Weyl orbit of even one facet already contributes at least
\(27,56,240\) in E6, E7, E8 respectively. A nonzero normal in a
closed chamber has stabilizer a proper standard parabolic subgroup,
so compare the indices at the maximal proper parabolics. The
[review calculation](tools/check_wall_e_review.py) checks these
indices. After passing from the effective points to packets one
divides by at most two. Thus there are always more than seven packets.
The same argument uses 24 in F4.

## Geometry of the lift and the meridians

We independently obtained the point-stabilizer observation in the
[lift proof](WALL_LIFTS.md) by considering the difference of two
colorings on packets. Every element fixing a packet must have zero
increment on this difference by evaluation at that packet. Such
elements generate once the packet group contains the alternating
group, giving uniqueness up to translation. This avoids any need to
know that every ramifying divisor has a section. The extension of the
normalized coloring over a small target ball is valid even over a
singular fiber because the **source torus is smooth**, and the removed
inverse image of an algebraic set is nowhere dense with locally
connected complement on small balls. Weyl equivariance contradicts
the change by the deck generator over zero as in that proof.

On the fundamental rays there is a second proof of lifting. The
[earlier lift lemma](ALTERNATING_DECK_LIFTS.md) requires generation
by elements each fixing a sheet. Conical meridians have this by the
étale section through the identity. There is just one nonconical
branch on a ray, since there is one ramification prime and any
divisorial escape lies in a linear hyperplane through zero by the
log residue identity. A general meridian used in the orbital proof
has regular local inverse sections as well. In the selected scaled
chart it exchanges just one pair of the chosen labels, with all
other *selected* labels in neighborhoods of regular points over
the actual meridian center. There are at least 18 labels in each
such set. Even a different nearby fold of the limiting map leaves
a regular neighborhood at the perturbed branch where its image
germ is distinct. Twisted mates lie at opposite orders. Central
lifts of an interior regular section are étale. Conjugates of
these meridians therefore satisfy the hypothesis on the original
points. This verification matters if citing the earlier lemma.

Adjustment of the total is independent of sign because E7 has zero
total and the E6 totals have odd order. For forgetting the marking
one needs the paired reflection-return check in the
[transfer theorem](UNIFORM_MONODROMY_TRANSFER.md), not merely
the presence of the ordered permutations. For E6 the possible
increase modulo ordered totals factors through a group generated
by involutions. Over the regular Lie open, every inverse centralizes
the target, and the conjugacy orbit over a generic adjoint quotient
point is geometrically integral. These are the two steps identifying
the unmarked and Lie generic actions.

## Review of the ray proof

* **Critical prime.** In the [end proof](WALL_DET_END_RAYS.md) I
  recomputed the radial shear using \(L=(S-1)/S\). At a curvature
  root the correct log derivative of \(L\) is \(1/(1+S/(d+1))\).
  This agrees with the repaired resonance condition \(b=d+2\).
  In the two residual cases the A2 irreducibility argument over the
  rationals works because the possible extra product is itself
  rational by uniqueness of the main factor and vertex normalization.
  A shared factor with the full-degree irreducible A2 determinant
  forces a forbidden lower-string zero. No absolute irreducibility
  follows from those modular specializations alone.
* **Internal arms.** The [internal proof](WALL_DET_INTERNAL_RAYS.md)
  separates the mixed factor from pure arm factors. I checked the
  rank-one update, in particular the exponent \(r-2-n_j\) on each
  arm, and the coprimality argument. The hypersurface Gauss fiber
  argument uses a curve over the algebraic closure of the generic
  residue field, where a pole on that curve would give an integral
  relation on a generic normal. In the [edge pencil](WALL_DET_INTERNAL_EDGE.md)
  it is legitimate to set the third mass to zero in the center
  crossing. The leading matrix of the **joined** block stays
  invertible there, even though scalar blocks may degenerate. The
  analytic nonsquare discriminant excludes a rational selected
  root of that block. For label one the pole test on the other
  pencil uses irreducibility over the rational parameter field.
  Since the locality is defined over the rationals, conjugating
  after fixing a transcendence basis of complex constants really
  preserves the integrality condition. See also the
  [independent arm computation](tools/check_wall_fold_e_internal_audit.py).
* **Same-order separation.** The [comparison](WALL_FOLD_FUNDAMENTAL.md)
  works only on the designated orders and their opposites. In the
  singleton-chain test logarithmic differentiation of the negative
  moment identity gives symmetry in the independent angular moment
  coordinates. Contraction then kills the radial derivative, so
  the paired products are algebraic over the direction field alone.
  Keeping that direction fixed at a general facet detects the height
  discrepancy. When growth of the inverse might cancel, one really
  needs the opposite vertex condition used there. On the ends, the
  scalar stabilizers and second layer distinguish formerly coincident
  leading germs. For an adjoint ray with label one the residual adjoint
  character in that layer is essential.
* **Orbital argument.** In the [end](WALL_DET_END_ALTERNATING.md)
  and [internal](WALL_DET_INTERNAL_ALTERNATING.md) arguments, vanishing
  log residues discard some entire families of competing labels.
  For a leading edge the only further labels visible in the paired
  degree have independent transverse units. The invertible edge
  equations here follow from rational slope at a possible curvature
  root forcing a rational Laurent unit root, impossible. Substitution
  then leaves an order-one transverse map independent of the two
  edge outputs. The selected limiting branch projects dominantly
  onto that quotient by the span of its normals. Thus a general
  selected meridian fixes those visible edge labels as well. These
  checks isolate an eigenvector on a single pair by subtracting an
  **actual** meridian translate of a residue column. They isolate
  a transposition in the group preserving the orbitals. The
  determinant and primitivity then give double transitivity.
  Confusing this with a transposition in the actual group would
  bypass the necessary finite group argument.
* **Size of the local actions.** The scaled sheets continued around
  disjoint moving folds give independently acting symmetric sets,
  by conjugation with the preserving subgroup surjecting on the
  limiting monodromies. The lower bound for a nonalternating doubly
  transitive action uses genuine disjoint subsets of labels. The
  opposite sets must also be included in the three-arm case to get
  the stated strongest estimate. The upper comparison is by the
  simple-coordinate box and normalized toric degree. The argument
  does not require the generic degree to equal the volume.

## Review of oddness

The [E8](WALL_FOLD_E8_PARITY.md), [E7 and self-dual E6](WALL_FOLD_E7_PARITY.md),
[other E6](WALL_FOLD_E6_PARITY.md) and [E6 end](WALL_DET_E6_RAY_PARITY.md)
proofs count with ramification weights \(e-1\), which is necessary
away from the rays. I checked the estimates on the compact arcs,
the first-lost-grade qualifications in the real-plane argument,
and the use of a specified local image germ for specialization.
In faithful E7 one specializes pairs. The possible nonzero order
on a sign-block line is excluded by an odd-central-character weight
of valuation zero on it. At its nonzero residue a full reversal would
identify the reciprocal with minus that reciprocal. The same sign
comparison at the limiting torus point forces compactness, leaving
the twisted circles in addition to the main pair of circles. The
separate transverse-root twist test for small variance is needed.

Run the independent check from the borel directory with Python
and SymPy.

~~~sh
python -B tools/check_wall_e_review.py
~~~

The calculation passes all 21 self-dual E6, 243 E7 and 30 E8 small
variance cases, including every one of the 116 required E7 twists.
It recomputes multiplicities by descending dominant Freudenthal
recursion. Orbit sizes are Weyl indices. Frequency distributions,
including signed ones, come by averaging a weight against the joint
orbit of axis and twist. This bypasses the confluent denominator
and sign transport in the main calculations. The Casimir cutoff
exhausts the dominant weights needed in recursion. A higher term
\(\mu+j\alpha\), for dominant \(\mu\), has strictly larger shifted
squared norm after taking the dominant representative. We check
full dimensions and variances.

The real comparison also uses a different algorithm. Keep dyadic
subintervals that can still contain an interior maximizer of the
squared component as a function of cosine. Bound each polynomial
on an interval \([a,b]\) by the extreme coefficients of
\((1+t)^n p((a+bt)/(1+t))\) after dividing the degree-\(k\)
coefficient by \(\binom nk\). These bounds follow by positive
averaging. Prune when the critical equation has constant strict
sign or the value bound is below an achieved sample. The surviving
intervals fit into one region where the critical polynomial is
strictly increasing and the sine amplitude is positive. There
must be an interior nonzero extremum since the endpoints give zero.
This certifies uniqueness, nondegeneracy, the cosine bound and
the strict separation of the twist.

These independent finite computations check the small ranges.
The unbounded ranges use the homogeneous moment identities and
positive coefficient certificates in the main notes, together with
the analytic arc estimates. This review is a reading of the geometric
arguments and selected independent controls. It does not amount to
a formal verification of every antecedent project proof.
