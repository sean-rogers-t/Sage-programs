# Internal proof review of the F4 wall results

**Subsequent result, 11 December 2026.** The
[complete proof and audits](F4_CLASSIFICATION_SESSION.md)
give full symmetric inverse groups on all 15 supports in F4,
without exceptions, and their independent joint actions.
The historical bounds below are superseded.

This record concerns Springer–Cayley maps of nontrivial irreducible
representations of complex F4, on actual geometric inverse points.
The last section gives the [joint sign extension](WALL_F4_JOINT_ALL.md). The simply connected group's weight and root
lattices agree and the generic deck group is trivial. The construction
is due to [Kostant and Michor](https://arxiv.org/abs/math/0109066)
and the torus calculation to [Rogers](https://arxiv.org/abs/1701.01538).
The following deductions belong to the project. The review is internal.
The arguments here do not address priority.

## Conclusions checked

* [Oddness](WALL_FOLD_F4_PARITY.md) applies to every nonzero weight.
  The compact peak supplies an ordinary fold on a nonconical branch.
  Specialization counts ramified inverses with weight \(e-1\).
  The independent tail sign changes fix exactly the axis because
  differences on half roots generate all three perpendicular integer
  coordinate letters. A fixed escape cone would supply a nonzero
  invariant order perpendicular to this nonzero axial value by log
  residue. Equivalently compact conjugation reverses every boundary
  cone. Thus the compact fixed test has only the maximizing point,
  with simple lift and contribution one. This proves odd sign. An
  odd meridian alone could exchange many pairs.
* [End determinant](WALL_FOLD_F4_END.md) and
  [permutation proof](WALL_FOLD_F4_END_SYMMETRIC.md) apply at
  **all** positive multiples of \(\omega_1,\omega_4\).
* [Internal determinant](WALL_FOLD_F4_INNER.md) and
  [permutation proof](WALL_FOLD_F4_INNER_SYMMETRIC.md) apply at
  **all** positive multiples of \(\omega_2,\omega_3\).
* In both cases the individual monodromy is the full symmetric group,
  including over the ordered Cartan. These arguments impose no
  threshold on the multiple. They leave the number of folds at the
  general ambient branch value undecided. Separate arguments below
  cover simultaneous independence and mixed supports.
* [Binomial width](WALL_F4_BINOMIAL.md) works on **every wall**,
  including mixed supports, and controls factors with multiplicity.
  It bounds the part carried by subtorus translates. Other parts may
  still have large widths.

## Critical points of the argument

On the short end, the factorization of the first spin Hessian is
genuine. The second-layer test at its crossings is necessary. After
the radial monomial is removed, different global factors would have
zero product derivative there. The explicit kernel test is nonzero,
also at the smallest label. Similarly on internal rays the simple
mixed determinant is irreducible on the inactive **root** torus,
using the quadratic in \(w^2\) and its nonsquare discriminant over
the A2 weight field. This suffices because the full F4 torus uses
simple-root coordinates, with those exact inactive coordinates
remaining on taking the first initial. Joining it to the A1 factor
uses the derivative of the normalized ambient determinant. Neither
step needs irreducibility after separating all angular weights on a
cover. In the wall propagation argument the Newton support is
additive on adding the active deficit valuation to any dominant one,
since every path starts at that active node. Thus every other factor
must remain monomial after this refinement. The non-edge initial
across the active reflection survives it on both sides. This is why
one can use Weyl invariance of the extra product in the edge tests.

**Correction found in review.** In the internal short-node calculation,
at a nontrivial \(d\)-th root \(x\), the pure second transverse
coefficient is
\[
                  -x(1+x+x^2)(z^2+1+z^{-2}).
\]
The preliminary proof used \((1+x)^2\) in the middle instead. In
particular the coefficient can vanish at a primitive cube root.
The corrected pencil allows the parameter
\(\delta=1-1/(2+x+x^{-1})\) when \(x\ne-1\).
Only \(0,1/2,2/3\) are rational possibilities. The two possible
cancellations require either \(36+48\delta=49d/(d+2)\) or
\(2\delta=d/(d+2)\) with \(\delta\ne0\), both impossible.
The \(\delta=0\) determinant test and the separate sign test at
\(-1\) are essential. At \(d=2\) the A2 attachment factor really
does vanish on the candidate line. The B3 calculation eliminates
this last putative factor.

On the ends the scaled inverse problem has an order-two angular
ambiguity. Distinct leading branches must be checked before moving
the paired folds. For the C3 comparison the product test in the
[rank-three note](BC3_LAST_NODE.md) distinguishes squared moduli
of the four normalized inverse products on a complex open
neighborhood. Any root of unity has modulus one, so it cannot
exchange different projective solutions there. The remaining signs
are already accounted for in the radial quotient. The opposite first
variations inside an angular pair are separated by the diagonal
normal tests. The implicit moving critical point does not contribute
to its own first normal velocity. This explains the use of a normal
test on a dense open of the irreducible ramification divisor. For six
selected points after removing field automorphisms the available
action may be just \(A_6\). Three vector dimensions per set still
follow, since a three-cycle could otherwise fix a projective frame
on a line. The short-end bound \(96d^4<2^{6d}-1\) starts at
\(d=2\). The two smallest fundamental cases use their prior proofs.

On the internal rays the line and conic calculation has degrees
12 and 48 **per radial chart**. The cube-root choice in restoring
\(Z\) is unique by the squared A1 relation and \(3\nmid 2k\).
The inverse problem thus includes actual angular points.
The trial direction \((a,c)=(2,3)\) has a pole collision in the
conic case and misses two of the proposed ordinary critical points.
At \((7,3)\) the degrees and distinct critical counts attain their
bounds. A nonzero sum of critical values would only exclude invariance
of the whole set under a nonidentity scalar. The cyclotomic test
excludes even a **single overlap** between the finite nonzero
critical values after any nontrivial root-of-unity scaling, and works
for any finite list of radial copies.

For either pair of rays the transported swaps are controlled on the
selected charts. On the other charts the top log residues vanish.
The ordered-pair argument uses a common base point with the labels
chosen at one prolongation of the scaling valuation. Matrices of
ordered-pair orbits commute with actual continuation, so the
difference of the residue column and its permutation has the same
scalar identities. Unselected entries stay zero because the actual
subgroup used preserves the selected sets. An elementary
transposition is thereby obtained **in the group preserving the
orbitals**. Connectivity by primitivity gives double transitivity.
The large selected subsets and the published finite classification
cited in [the alternating proof](REGULAR_ALTERNATING_THEOREM.md)
supply the stronger alternating containment. Oddness finishes the
permutation argument. Replacing this sequence with a bare assertion
that the actual ambient meridian exchanges just one pair would
introduce a gap.

## Replays

The following tests passed locally with Sage's Python.

~~~sh
sage -python tools/check_wall_fold_f4.py --independent
sage -python tools/check_wall_fold_f4_end.py
sage -python tools/check_wall_fold_f4_inner.py
sage -python tools/check_wall_f4_review.py
~~~

The [first](tools/check_wall_fold_f4.py) compares the compact
criterion with a second algebraic test in the 183 small variance
cases, and tests the uniform positive-coefficient inequalities.
The [second](tools/check_wall_fold_f4_end.py) checks the end
root data, edge derivatives, smoothing, critical velocities and
numerical exclusions. The [third](tools/check_wall_fold_f4_inner.py)
checks the internal root data, pencils and exceptional substitutions,
including the rational function calculation and power test.

The [last](tools/check_wall_f4_review.py) separately reconstructs
the angular **full Hessian**, using a different target direction
\((11,5)\) and a second prime \(1000033\). On the ratio plane
it finds the correct generic test fiber lengths and respectively
5 and 20 critical values after taking sixth powers. It uses
saturation away from the zero output and the poles. Instead of a
ratio resultant it powers the multiplication matrix and checks
squarefreeness of the resulting characteristic polynomial. No
parametrization of the conic or univariate differentiation of the
line restriction enters this check. It also evaluates the second
layers directly on full F4 weight multisets for \(d=2,3\), including
the vanishing middle coefficient. Finally the two rank-three
sine cases in the binomial argument are tested by direct bordered
moments in B3 and C3 at orders six and five, respectively. These
are controls. The general conclusions also require the
characteristic-zero arguments in the linked proofs.

## Mixed supports and the phase argument

I checked the F4-specific part of the
[two growing labels theorem](WALL_F4_PHASE.md), conditional on the
shared specialization and adjunction machinery cited there. It gives
individual symmetry with finitely many possible exceptions for a
fixed bound on the third largest label. On each wall with three
positive labels, infinitely many remaining exceptions would have
to accumulate on one of finitely many rational affine lines.
The proof does not specify a numerical threshold or address joint
independence.

The [additional independent checker](tools/check_wall_f4_phase_review.py)
runs as follows.

~~~sh
sage -python tools/check_wall_f4_phase_review.py
~~~

It builds root lists and Weyl moves in Sage. It differentiates the
**denominator** by the product rule and then inverts. For cubic
contractions it uses a one-variable Taylor expansion. It directly
factors the rectangle polynomials over the new finite field, checks
smooth rational witnesses, and tests the independent deformations at
crossings. It also checks the full-space inverse-gradient separation,
the pole matrices, the order-one and cubic witnesses, and both required
factorization patterns for each prescribed pair of cyclotomic values.
The rectangle and adjacent checks use characteristic 263. The
double-bond tests use primes above 400 and distinct mirror evaluations
for the two patterns with each coefficient pair fixed. All passed.

Here are points checked separately in the argument.

* Splitting ownership of two directions would give vertices for
  **every** pair in the product of the two Weyl orbits. Their inner
  products vary. A simultaneous Weyl orbit has a single inner product.
  This is independent of the difference of root lengths.
* In the rectangles the two crossing variations constrain the same
  two-dimensional background space. One survives for every nonzero
  background direction. A ramified field extension cannot evade the
  first-order test because the unequal bidegrees distinguish the
  normalized reductions. The two simple boundary places then control
  arbitrary powers of both letters.
* The first mirror reduction alone splits on the new long edge.
  The second reduction restores both regular vertices, with zero
  normal rows and columns. Its highest degree in their multiplier
  is therefore three. The two successive orders of minimization
  expose the same point in normal valuation and deficit. That point
  has a unique decomposition among the exposed points of the
  summands. Thus one may transfer ownership of the long edge back
  to the first polygon even though its edge polynomial factors there.
* A single irreducible cubic modulo a prime could reflect an
  extension of the **constants**. Here the two Frobenius types at
  the same place and fixed multipliers also give both discriminant
  square classes. This excludes a constant times a rational square
  and forces the geometric normal subgroup of arithmetic \(S_3\)
  to contain an odd element. The separate simple-zero witness
  supplies the Kummer place for arbitrary powers.
* In the last degree bound an idempotent for a rational root has
  numerator degree at most \(1728+1728+1728=5184\) after multiplying
  by the discriminant. The linear equations have coefficient degrees
  below 200 in the two multipliers, including monic reduction. A
  nonzero maximal-rank minor at one good pair suffices. The primitive
  exponent difference test prevents collision of distinct monomials
  when the larger reduced exponent exceeds the minor degree bound.
  The product of the ten tested primes exceeds that bound, so a
  smaller positive difference cannot be divisible by all ten.

## The three-label extension

I also checked the F4-specific proof in the
[three-label theorem](WALL_F4_THREE.md), using the same shared
specialization machinery. This removes the possible infinite
exceptional lines of the two-label theorem. There remains an
unspecified **finite** set of potential failures for individual
symmetry. The argument neither exhibits such a failure nor rules
out all of them.

The [independent checker](tools/check_wall_f4_three_review.py)
repeats the four orientations in characteristic 269. It takes full
four-by-four determinants before removing the squared linear factor,
and detects both smooth zeros by **bordered minors**, differentiating
along a line in a truncated series ring. It checks the nonzero cubic
by a one-direction Taylor expansion and uses all three active
coordinates for the inverse-gradient test. All passed locally.

~~~sh
sage -python tools/check_wall_f4_three_review.py
~~~

Beyond those tests, the crucial points of the proof are as follows.

* The leading transition determinant splits. In the next term the
  common gradient variation disappears on the kernel of the rank-one
  square. Expanding the two numerator ratios yields the sign in
  (5), so even when \(l=2s\) the two lowest terms cannot cancel.
* For the simple root one must exclude a rational root **before**
  passing to the generic formal Laurent field, where a simple root
  lifts. Expansion also at the smooth zero of \(\nu\) sends a
  rational root into the fraction field of the multivariable
  completion. The local leading coefficient stays a unit. Normality
  now forbids the pole of the first variation.
* For the double root a rational linear coefficient would split the
  planar pencil. In the trace coordinate the discriminant still has
  simple factors after the square pullback in the phase variable.
  The two lifted series graphs have distinct initial coefficients
  and nonzero derivative of the discriminant in the trace direction
  at their generic points. Thus it cannot be square.
* At the terminal inactive node the full three-node pole orbit is
  needed. The six pole vertices survive both reductions. The three
  signed binomial coefficients, paired by the stabilizer reflection,
  have distinct directions, hence are primitive as a tuple. The
  resulting linear polynomial over the mirror variables is
  irreducible and carries the already assigned edge. Conversely
  killing a factor of the regular sum leaves a nonzero linear form
  in the pole sum. Taking successive initial terms with that form
  nonvanishing in the last coordinate yields strictly negative
  exponents in the four variables, hence nonsingular scaled ordinary
  Hessian. This excludes factors depending only on the other phases.
  At an internal inactive node the ternary quadratic test instead
  excludes a factor in the additional variable alone.

## Exact binomial factors

The [sharpening](WALL_F4_BINOMIAL_EXACT.md) separately determines
the entire binomial part of the F4 torus Jacobian for every nonzero
irreducible, even off the walls. Each such prime has multiplicity
two and is contracted. On the walls the only ones possible are the
short-root signs, exactly when both short ordinary labels are odd.
The [independent checks](tools/check_wall_f4_binomial_exact.py)
include the threshold term omitted in the earlier bounded-width
proof, where its value was unnecessary.

## Joint signs

The [joint proof](WALL_F4_JOINT.md) treats the closed middle face,
both ends and strict entries in the trace normalization. The
[extension](WALL_F4_JOINT_ALL.md) now proves independent signs for
all nonzero F4 irreducibles, also allowing independent positive
scales. It gives the full product on every list with individually
symmetric groups. This resolves the independence issue left by
the separate ray arguments at the start of this review.

The extension compares the **second derivative of a local branch
graph** on whole ambient target neighborhoods. A prescribed
ordinary fold supplies a germ stable under the tail signs. Parity
forces a competing point on the fixed plane, and whenever that
point is an ordinary fold, the implicit critical lift through the
valuation flag gives the same germ. This allows the curvature test
in the extra directions even though the comparison point itself
has zero tail coordinates. On the hardest competing arcs, one must
first check simple folding and a nonzero ambient tail pivot.
The Laplacian identity in §6 there prevents the cancellation that
would invalidate this test at the axial pin.

Both joint scripts passed. The [second implementation of the arc
calculation](tools/check_wall_f4_joint_all.py) uses the two full F4
alternants and weighted Taylor polynomials. It separately recovers
the critical equation and curvature orders at representative pins.
There is no one-fold assertion in the general joint sign theorem.
