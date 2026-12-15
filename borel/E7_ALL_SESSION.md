# E7 inverse monodromy research record

13 December 2026 in Chicago, 19:46:40 to 22:46:40
(14 December, 01:46:40 to 04:46:40 UTC).

## Scope and starting point

For the simply connected complex group of type E7 and every
nonzero dominant integral highest weight, determine the geometric
permutation action on the actual generic inverses of its
trace-normalized Springer–Cayley map. Include simultaneous lists
over the same target. Use the ordered Cartan, the simultaneous
Weyl quotient and the Lie target. Earlier [signs](WALL_E7_LAST_RAY.md)
and [lifting](WALL_LIFTS.md) reduce this question to alternating
containment on the packets, which are pairs. The pair involution
is central translation for a root-lattice weight and twisted
inversion otherwise. The desired answer is every permutation of
the pairs with exactly even total interchange inside the pairs.
The goal does not require realizing a single transposition by
one small loop around a branch divisor.

## Starting checkpoint, 01:51 UTC

Of 127 nonempty ordinary supports, the [rays](WALL_DET_END_ALTERNATING.md)
and [simple vertices](WALL_FACE_SIEVE.md) leave 103 mixed supports
with 362 pointed active edges. The strategy is to extend the
[E6 proof](E6_ALL_CLASSIFICATION.md), first constructing a prime of
the critical determinant receiving the leading fold, proving it
has width at least six times that of the weight polytope in
some direction, then using the actual orbits on ordered pairs.

The first [edge check](tools/check_e7_all_edges.py) found three
exceptions to the numerical inequality used in the shorter-string
argument for E6. An additional coefficient of the mass identity
excludes all three, as described in the [edge proof](E7_ALL_EDGES.md).
The longer string, vertex, width and geometric implications are
under investigation. This checkpoint is provisional.

## Checkpoint, 02:30 UTC

There is now a [classification argument](E7_ALL_CLASSIFICATION.md)
for every support. The [critical-width proof](E7_ALL_UPPER.md)
connects the factor, path and sieve lemmas. The terminal
coefficient checks agree including 24 shared incoming A1 cases.
The first extra independent word check caught an omitted first
argument of the grouped Weyl numerator at a free edge. Section 4
of the [path proof](E7_ALL_PATH.md) now uses the two correct
arguments, and §5 explains why that variable cannot intervene
at the claimed row budgets. The independent [geometry
review](E7_ALL_GEOMETRY_REVIEW.md) includes a second scalar proof
for six-forms. A separate [degree proof](E7_ALL_MINIMUM.md)
and [independent bound](E7_ALL_MINIMUM_REVIEW.md) identify
the two smallest degrees. The first integrated replay passed
332 commands including 18 E7 additions. This is an interim
record. The simultaneous sign and lifting reviews are in
progress. Additional goals are the extent of actual local
simple branching and lifting through connected torus isogenies.

## Checkpoint, 03:00 UTC

The [lifting check](E7_ALL_LIFTS_REVIEW.md) and [independent
packet signs](E7_ALL_SIGNS_REVIEW.md) now cover the two central
characters and positive scalings. The [pencil](E7_ALL_PENCILS_REVIEW.md)
and [scalar](E7_ALL_SCALARS_REVIEW.md) audits are available.
A [polynomial rigidity proof](E7_ALL_RIGIDITY_REVIEW.md) extends
the target automorphism result to dominant polynomial maps
with a rational lift. The [isogeny proof](E7_ALL_ISOGENIES.md)
on arbitrary lattices, its [geometric review](E7_ALL_ISOGENIES_REVIEW.md)
and [arithmetic version](E7_ALL_ARITHMETIC.md) have separate
hypotheses. Replay passed 341 commands using verified cache
entries after replacing an unsupported Hermite form routine by
explicit lattice witnesses. The [second sign-degree comparison](E7_ALL_SIGN_DEGREE_REVIEW.md)
now reduces the sharp adjoint comparison to one weight. The
[half-spin calculation](E7_ALL_D6.md) addresses that weight,
with a separate compactification count in progress. In counting
its critical divisor the projection base contributes **three**
zeros per point, since the linear term vanishes on the product
torus. Counting them as simple would overstate the degree.

## Checkpoint, 03:54 UTC

The [second sign degree](E7_ALL_SIGN_DEGREE.md) now has the
independent [D6 count](E7_ALL_D6_REVIEW.md). The angular
[half-spin theorem](E7_ALL_HALF_SPIN.md) and its
[review](E7_ALL_HALF_SPIN_REVIEW.md) compare the related
Gaussian cycle degree calculation. On extra torus covers
the [parity review](E7_ALL_ISOGENIES_PARITY_REVIEW.md) and
[Weyl-vector calculation](E7_ALL_ISOGENIES_RHO.md) distinguish
zero and nonzero total translations. See also the
[small subsystems](E7_ALL_ISOGENIES_A3.md).

The stronger local question still has open cases. The
[dual test](E7_ALL_DUAL.md) and [review](E7_ALL_DUAL_REVIEW.md)
exclude lines in part of the competing-order argument.
The [local comparison](E7_ALL_LOCAL.md) now excludes even
tied first arrivals with an active A2. The
[rectangular identity](E7_ALL_RECTANGLE.md) and
[separate reconstruction](E7_ALL_RECTANGLE_REVIEW.md)
give a type A mechanism. Reality of the moment is insufficient
for the stronger conjecture: a four-letter rectangle has a
flat Hessian with real irrational entries in the moment.
One cannot use real in place of rational here.

A [specialization theorem](E7_ALL_SPECIALIZATION.md) uses
[ordered gonality](E7_ALL_GONALITY.md) and a Lie differential
from two orthogonal walls. The first nonvanishing calculation
was repeated in eight-letter coordinates. The additional
[minuscule line](E7_ALL_MINUSCULE_PATHS.md) requires odd
invariant multipliers and simultaneous zero divisors. A
first assertion of multiplicativity from separate pole bounds
would fall short at degree 18. The other marking quotients
and uniform growth in the highest weight are under review.

The expanded replay passed 354 commands after replacing one
elementwise matrix operation by entry products in the
A2 check. The older SymPy in the Sage environment rejected
the mixed coefficient domains. This was a portability issue.
Check the JSON result and each exit code as well as the shell
wrapper. No failed run is used as evidence.

## Consolidation, 04:42 UTC

The [main proof](E7_ALL_CLASSIFICATION.md) and
[end-to-end review](E7_ALL_FINAL_REVIEW.md) address all 127
supports, including their positive-label families, both
pairings on the actual inverses and the joint action. The
[guide](E7_ALL_GUIDE.md) explains the connection to the
forward formula. The following further work does not enter
its characteristic-zero group conclusion.

### Local geometry

The [contact analysis](E7_ALL_LOCAL.md), including §§8–17,
excludes **all equal-height competitors** for the selected
general fold at mixed supports. The [D proof](E7_ALL_LOCAL_D.md),
[spin calculation](E7_ALL_LOCAL_SPIN.md) and
[D review](E7_ALL_LOCAL_D_REVIEW.md) correct two early risks.
A pairwise test at support 37 omitted a projection equation,
and the D5 spin module meets the opposite spin attachment.
A vector-shift argument would have treated the wrong layer.
The [two-row theorem](E7_ALL_LOCAL_INTERIOR.md),
[projection](E7_ALL_LOCAL_PROJECTION.md) and its
[independent check](E7_ALL_LOCAL_PROJECTION_REVIEW.md)
cover the remaining type A attachments. The first inventory
assertion of at most two attachments before projection failed
at \(16@23567\). The program now allows this triple, which
the projection and vertex tests remove before using any
two-factor implication. The two implementations of the
rectangular projection recover the counts 62, 37, 28, 15
and the 11 normalized final tuples. One traverses simultaneous
Dynkin columns and the other uses doubled root coordinates.

The [higher-face test](E7_ALL_HIGHER.md) gives necessary
conditions with a height gap. For a top product with smooth
vanishing factors the independently checked maximal factor
and root counts leave two choices of contributing chain.
The final tangent argument in §5 excludes both by the earlier
root-plane test. A separate check of that deduction included
the dimension of the conical tangent union and possible
nonprimitive steps of projected strings. The general higher
regime remains open. For a competitor of height \(H'>H\) the top
gradient vanishes, so its character cannot be divided out.
When there are intervening levels even the cost equality
in that note is unavailable. Existence of single exchange
by a local meridian for every weight remains separate from
the complete answer for the group.

### Arithmetic and quantitative questions

The [specialization theorem](E7_ALL_SPECIALIZATION.md)
with the [second gonality bound](E7_ALL_GONALITY_REVIEW.md)
and [transfer](E7_ALL_HEIGHT.md) gives finiteness of unmarked
exceptions in degrees through 50 on general affine lines.
The [Weyl marking](E7_ALL_MARKING_PATHS.md) gives degree 29
when the marking is required as well. The
[subset estimate](E7_ALL_PENCIL_GROWTH.md) and
[height audit](E7_ALL_HEIGHT_REVIEW.md) address the first
degree with infinitely many exceptions. The order of growth
\(mD^6\) there uses the earlier asymptotic single-fold input
for a lower bound on the branch degree. Here \(D\) is the
**minimum** over the list of the maximum label of each entry.
The explicit small-degree finiteness assertions are independent
of that input.

The [finite-field calculation](E7_ALL_FINITE.md) and
[conditional analysis](E7_ALL_FINITE_REVIEW.md) explain which
translation constraints are observable on further square-root
covers. The full binary script checks all 2,903,040 Weyl
elements. In [the uniform reduction theorem](E7_ALL_REDUCTION.md)
\(D\) instead bounds the whole box of representations from
**above**. A six-slot orbit and simultaneous discriminants
avoid specializing a presentation of factorial size. The
[second proof](E7_ALL_REDUCTION_REVIEW.md) uses four slots
and gives growing-list estimates for rational inverse counts.
The [signed-cycle proof](E7_ALL_CYCLES.md) and
[independent ambient argument](E7_ALL_CYCLES_REVIEW.md)
treat extensions, growing lengths and limitations on uniformity.
These theorems are about good reductions, with excluded primes.
The necessary and sufficient growth regimes have not been
matched.

### Reproduction

The [projection review](E7_ALL_LOCAL_PROJECTION_REVIEW.md)
also supplies a shorter two-row argument at far attachments,
independent of the moving-normal rank test.

The [integrated replay](irreducible-monodromy-verification.json)
passed 369 distinct commands, 55 for this session. All 55 E7
commands were also run using a separate cache started empty
for these checks. The integrated replay reuses prior successful
runs keyed to the command, local imports and witnesses. During
development some invocations rejected changing inputs, including
a pass in which each subprocess had succeeded. These were rerun
on the saved versions. Use the [audit commands](E7_ALL_FINAL_REVIEW.md)
to reproduce the check without caches. Geometry, representation
theory and asymptotic estimates are arguments in the notes.
Computer checks do not certify the whole proof.

### Next objective

Resolve whether a higher-order cancellation can supply a
second critical packet. The first useful target is an
analogue of the isolated-layer normal equation that survives
intervening heights. A proof that it forces a single angular
component carrying the entire leading direction would turn
a multiscale question into a concrete obstruction on a proper
root subsystem. A genuine counterexample must satisfy the
full order-one target and normal equations over the moving
branch. A singular zero of an individual face is insufficient.
