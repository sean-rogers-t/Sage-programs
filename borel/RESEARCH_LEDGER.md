# Springer and Borel research ledger

## 15 December 2026, type A chamber walls with consecutive support

**Project theorem.** For fixed \(n\ge5\) use any finite list of
complex \(\mathrm{SL}_n\) irreducibles with positive labels on
one interval of length at least two and zero elsewhere. This
includes the strict case. Use the trace-normalized
Springer–Cayley map with differential the identity at one.
Keep the simply connected lattice \(P\), the effective
\(Q+\mathbb Z\lambda\) and the dual and packet conventions of
the strict theorem below. No parabolic or integral cycle
comparison enters this statement.

* The simultaneous packet group contains the product of
  alternating groups. The exact group on inverse points is
  the full preimage of an explicit subgroup of packet signs
  and deck totals. A polynomial of a single diagonal letter
  determines the subgroup on all three bases. See
  [the theorem and prescription](A_WALL_INTERVAL_GUIDE.md).
* If each **wall** input has at most three odd Dynkin labels,
  the packet group is the product of full symmetric groups,
  independently of the joint totals. This includes all
  two-node and three-node intervals and all the intervals
  under consideration in \(\mathrm{SL}_5\). See
  [the joint sign proof](A_WALL_THREE.md). Even for an
  unrestricted interval list, every input with at most
  three odd labels has a free sign. Keep its deck total.
  The [six-letter extension](A_WALL_SIX.md) also includes
  every such interval in \(\mathrm{SL}_6\). It uses a
  sixth-degree potential, its first exchanged quadratic
  and a dimension bound on the inverse of a line under
  their combined gradient.
* The [equal-height theorem](A_WALL_EQUAL.md) excludes
  competing real inverses outside the marked packet in
  arbitrary rank at the marked monomial height. The key
  [weighted identity](A_WALL_JET.md), §8, works at any
  nonzero real Schur evaluation with nonzero letters,
  including arbitrary repetitions. See also the
  [sum of squares check](A_WALL_UNIFORM_REVIEW.md).
  Greater-height competition is a separate problem.
* The finite degree and angular size reductions, real jet
  comparisons and independent character checks are detailed
  in the [session record](A_STRICT_SECOND_SESSION.md).
  These are internal checks. The trace projection and
  torus formula are published inputs cited in the guide.

**Open.** Remove the general sign test for longer intervals
in \(\mathrm{SL}_n\) with \(n\ge7\).
With four odd labels a face can have order six. No failure
of symmetric monodromy follows from that local example.
Disconnected supports and single supported nodes require
separate arguments. Earlier results for individual such
families remain in force. The generic complex fold count
is stronger than the sign statement.

## 14 December 2026, strictly dominant type A in every rank

**Project theorem.** For every \(n\ge3\) take any finite list
of strictly dominant irreducibles of complex \(\mathrm{SL}_n\)
at the same general target. Normalize each trace projection by
\(d\theta(1)=I\). On the torus of the simply connected group
the weight lattice is \(P\), on the effective torus it is
\(Q+\mathbb Z\lambda\). Remove repetitions and identify duals
of even central order. The joint geometric permutation group
on packets is the direct product of the full symmetric groups.
On the actual inverse points take the full inverse image of
the attainable joint deck totals. The
[theorem and proof guide](A_STRICT_SECOND_GUIDE.md) gives
the finite total calculation, changes of base and the separate
rank-one conventions. This is a statement about inverse covers,
independent of parabolic choice and integral Borel images.

The new ingredient is independent odd packet permutations
on the ordered base, supplied by distinct nonconical branches.
The [two-function count](A_STRICT_SECOND_SIGN.md) rules out
changing endpoint incidence, and [logarithmic projection](A_STRICT_ROUTE_LOG.md)
with the [cycle bound](A_STRICT_SECOND_CYCLES.md) treats
positive angular rank. The [two weighted moments](A_STRICT_SECOND_MOMENTS.md),
[fixed-ratio motion](A_STRICT_SECOND_CLOSE.md) and
[transpose interpolation](A_STRICT_SECOND_FINAL_PIN.md) close
the last isolated-letter case. See the [audit record](A_STRICT_SECOND_SESSION.md)
and [group comparison](A_STRICT_CHANGE_GLOBAL.md).

This resolves the sign obligations recorded in the earlier
entry below. It leaves the single-fold question open. The
proof excludes other real critical packets in the marked
chart. It does not count the conjugate nonreal pairs.
These are internal proofs and checks. The external sources
supply the construction, weight formula and background
results as cited. No priority claim is made.

## 14 December 2026, strictly dominant type A (first session)

**Partial all-rank classification.** The
[proof guide](A_STRICT_GUIDE.md) separates the packet
permutations, the remaining abelian totals and the stronger
single-fold question. These are project deductions.

For every \(n=2^k+2,\ k\ge2\), the
[two singleton argument](A_STRICT_CONTACT.md) gives the full
symmetric group on packets for every strictly dominant irreducible
of \(\mathrm{SL}_n\). These symmetric factors are independent for
any finite list after repetitions and duals of even central order
are identified. The odd meridians have zero total deck shift.
Combine with the [simultaneous lower bound](REGULAR_LIFT_AND_SIGN.md)
for the actual inverses. See the [independent audit](A_STRICT_CONTACT_REVIEW.md),
including the correction to the shifted alternant exponents.

In every rank the same conclusions hold for lists consisting of
**self-dual** strictly dominant weights, including the cases
of central order two. See the [reciprocal plane](A_STRICT_SELFDUAL.md),
[paired extension](A_STRICT_SELFDUAL_PAIRED.md) and
[independent review](A_STRICT_SELFDUAL_REVIEW.md).

In every rank the [label parity theorem](A_STRICT_THREE.md)
works for arbitrary lists with each entry having at most three
odd labels or all labels odd. This includes every strictly
dominant input to \(\mathrm{SL}_5\). See the
[cubic review](A_STRICT_CUBIC_REVIEW.md), [quartic review](A_STRICT_ANGULAR_REVIEW.md)
and [pin audit](A_STRICT_PARITY_ANGULAR_REVIEW.md).
The [mixed comparison](A_STRICT_MIXED.md) and
[audit](A_STRICT_CONTACT_MIXED_REVIEW.md) combine these
families whenever \(4\nmid n\), and otherwise except for
a possible comparison between a self-dual weight outside
the parity range of central order two and a non-self-dual
weight in that range of strictly larger height and central
order divisible by four.

The [one-letter reduction](A_STRICT_LIFTS.md) tests the remaining
abelian lift data. The [lift audit](A_STRICT_LIFT_REVIEW.md)
corrected a factor of two at a confluent cluster without changing
the stated counts. There is no assumption of free simultaneous
translation totals.

For general weights the [session](A_STRICT_SESSION.md) separates
the sign problem from proving a generic *single* critical packet.
The [rank and degree tests](A_STRICT_ALTERNATE.md),
[joint velocity calculation](A_STRICT_ALTERNATE_RADIAL.md),
[pinned bound](A_STRICT_PINNED_CYCLES.md) and
[arithmetic test](A_STRICT_CONTACT_ARITHMETIC.md) constrain
a competing singular-face family. The [second angular test](A_STRICT_ALTERNATE_FOLD.md),
[quartic identity](A_STRICT_QUARTIC.md) and
[sign partition](A_STRICT_SIGN_CYCLES.md) address a purely
radial fastest motion. These necessary conditions do not
yet exclude general real competitors.

The [unscaled radial line](A_STRICT_RADIAL_CUBIC.md) in
one remaining case has quadratic polynomial degree. Its
leading shifts must be noncollinear by the
[collinear](A_STRICT_CONTACT_RADIAL_COLLINEAR.md),
[conic](A_STRICT_PARITY_RADIAL.md) and
[two-point](A_STRICT_CONTACT_RADIAL_TWO.md) arguments.
The [trace](A_STRICT_ALTERNATE_RADIAL_TRACE.md),
[genus](A_STRICT_RADIAL_GENUS.md) and
[null differential](A_STRICT_ALTERNATE_RADIAL_NULL.md)
tests require field degree at least four, positive exponent-one
weight and repeated leading shifts. These are constraints on
one obstruction, not a solution for general mixed parity.
Chamber-wall work remains deferred. No priority claim.

## 14 December 2026, the E8 inverse group and the exceptional classification

For each nonzero irreducible highest weight \(\lambda\) of
simply connected complex E8 the geometric inverse group of the
trace-normalized Springer–Cayley map is \(S_{N_\lambda}\) on
the actual \(N_\lambda\) inverses of a general target. A finite
list of distinct weights gives the direct product on one common
target. The result holds on the ordered Cartan, the simultaneous
Weyl quotient and the Lie algebra. The marking, if retained,
contributes an independent Weyl group. The [guide](E8_ALL_GUIDE.md)
explains the connection to the forward torus formula.

The [proof](E8_ALL_CLASSIFICATION.md) combines eight rays
and 22 simple supports with 225 mixed supports, with unrestricted
positive integral labels on each support. The [width bound](E8_ALL_SIEVE.md)
uses face tests through rank six. The [permutation argument](E8_ALL_BRANCH.md)
uses the classification of finite doubly transitive groups.
The [joint signs](E8_ALL_SIGNS.md) require additional comparisons
when a transverse quadratic coefficient vanishes. The
[audit](E8_ALL_FINAL_REVIEW.md) and [research record](E8_ALL_SESSION.md)
separate published inputs, project deductions and computational
checks. These are internally reviewed research claims.

The [exceptional comparison](EXCEPTIONAL_ALL_CLASSIFICATION.md)
now covers all five types and joint lists within each type.
E6 can have coupled total rotations on triples and E7 has
an even number of reversals on pairs. There is no such
constraint for G2, F4 or E8. For E8 even [arbitrary complex
rescalings](E8_ALL_COMPLEX.md) work on distinct weights.
The **local** question asking for one ordinary fold with no
other critical inverse over a general point of a given branch
is stronger and remains open in general.

The two smallest E8 degrees in this family are
[328,320 at the adjoint](E8_ALL_MINIMUM.md) and
[9,778,560 at the 3875](E8_ALL_SECOND.md), both unique.
See [powers](E8_ALL_POWERS.md), [changes of target](E8_ALL_RIGIDITY.md),
[number fields](E8_ALL_SPECIALIZATION.md) and
[finite fields](E8_ALL_FINITE.md) for applications with
their own hypotheses. A [common perturbation theorem](COMMON_QUADRATIC_PERTURBATION.md)
gives a different uniform result in every simple type.
Adding the same general combination of fundamental modules
and tensor squares separates the new inverse groups from
one another and from any fixed finite cover. A
[polytope condition](COMMON_POLYTOPE.md) gives exact generic
degrees and branch geometry for larger families of sums.

## 13 December 2026, all irreducibles in E7

The [inverse classification](E7_ALL_CLASSIFICATION.md) now covers
all 127 nonempty Dynkin supports with arbitrary positive labels
on each support for simply connected complex E7. For the
trace-normalized Springer–Cayley map of highest weight
\(\lambda=\sum_i d_i\omega_i\), write \(2p\) for its generic
degree and \(z\) for the nonidentity central element.
If \(d_2+d_5+d_7\) is even, pair \(g\) with \(zg\). If it
is odd, pair it with \(zg^{-1}\). The permutation group on
the actual inverses is \(W(D_p)\). Every permutation of the
pairs occurs with every even set of interchanges within pairs.
The packet count \(p\) is even. Distinct weights give the full
direct product over the same target. This holds over the
ordered Cartan, its simultaneous Weyl quotient and the Lie
algebra. The [sign argument](E7_ALL_SIGNS_REVIEW.md) treats
distinct positive rescalings too.

The [guide](E7_ALL_GUIDE.md) and [research record](E7_ALL_SESSION.md)
identify dependencies and independent checks. The substantive
new group step treats 103 mixed supports by means of a
[simple critical prime](E7_ALL_VERTEX.md), a [width bound](E7_ALL_UPPER.md)
and [ordered-pair orbits](E7_ALL_BRANCH.md). Neither a claim
of priority nor an external review is implied. A single small
loop realizing just one exchange of packets for every weight
is a [separate question](E7_ALL_LOCAL.md).

The [smallest two degrees](E7_ALL_MINIMUM.md) are 7272 at
\(\omega_7\) and 33664 at \(\omega_1\), both unique. The
[branch comparison](E7_ALL_SIGN_DEGREE.md) concerns the sign of
the packet permutation. See also [change of target](E7_ALL_RIGIDITY.md),
[arbitrary torus isogenies](E7_ALL_ISOGENIES.md), [Weyl return](E7_ALL_MARKING.md)
and [generic arithmetic groups](E7_ALL_ARITHMETIC.md). These
are generic results. They do not assign the full generic group
to every numerical specialization.

The [end-to-end audit](E7_ALL_FINAL_REVIEW.md) separates the
classification from its extensions. On mixed supports every
equal-height competitor to the selected fold is excluded by
[the full contact argument](E7_ALL_LOCAL.md) and
[projection tests](E7_ALL_LOCAL_PROJECTION.md). Greater exposed
height remains open. For general paths over number fields see
[the specialization theorem](E7_ALL_SPECIALIZATION.md) and
[height dependence](E7_ALL_HEIGHT.md). For finite fields see
[the fixed-data theorem](E7_ALL_FINITE.md), [uniform reduction
in a weight box](E7_ALL_REDUCTION.md) and [signed cycles](E7_ALL_CYCLES.md).
The last results concern reductions of the characteristic-zero
maps, with a controlled exclusion of primes. The estimates for
[growing lists](E7_ALL_REDUCTION_REVIEW.md) and [growing cycle
lengths](E7_ALL_CYCLES_REVIEW.md) give further bounds in
both directions. The sharp field-size ranges remain open.

## 13 December 2026, all irreducibles in E6

The [classification](E6_ALL_CLASSIFICATION.md) removes the finite
qualification for simply connected complex E6, for all 63 nonempty
Dynkin supports and arbitrary positive labels on a support. With
trace normalization, work first on the character lattice
\(M=Q+\mathbb Z\lambda\), then lift to the weight lattice \(P\).
Every permutation of the \(p\) effective inverses occurs.
If \(d_1-d_3+d_5-d_6\ne0\bmod3\) this is the whole action.
Otherwise each effective inverse gives three points. The action
allows rotations in each triple, constrained only by the total.
For any finite list of distinct weights all packet permutations
are independent. The vector of totals must lie in the span over
\(\mathbb F_3\) of the divisor-order columns of the norms of
\(t^{3\omega_1}\). This is exact on the ordered Cartan, simultaneous
Weyl quotient and Lie target.

The [guide](E6_ALL_GUIDE.md) separates the inverse problem from
the published construction of the map. The [research record](E6_ALL_SESSION.md)
and [final audit](E6_ALL_FINAL_REVIEW.md) describe the internal
checks. Beyond the six ray and twelve simple tangent supports the
proof uses a [leading critical prime](E6_ALL_VERTEX.md),
[two width arguments](E6_ALL_SIEVE_REVIEW.md) and
[ordered-pair orbits](E6_ALL_BRANCH.md). The extra condition that
a single local meridian should realize just one swap retains
a [finite qualification](E6_ALL_RIGIDITY.md). No external review
or claim of publication priority is implied.

The [two smallest actual degrees](E6_ALL_GROWTH_REVIEW.md) are
1080 for the minuscule pair and 2754 for the adjoint. The adjoint
has the fewest packets, 918. See also the [all-type growth bound](E6_ALL_GROWTH.md),
[branch sign minima](E6_ALL_SHARP_AUDIT.md), [finite-field consequences](E6_ALL_FINITE.md)
and [specialization on paths](E6_ALL_SPECIALIZATION.md).
For a fixed list over a split number field and general ordered
or Lie paths with pole degree \(m\) as specified there, the
predicted arithmetic group occurs except at finitely many
parameters in degrees below \(18m\). At equality a cubic loss
can persist. The [plane obstruction](E6_ALL_PLANE.md) distinguishes
the ordered and Lie problems even for the same representation
on the same parameter curve.
For the wider classification the next goal is alternating containment
on the remaining E7 supports. The [E7 signs](WALL_E7_LAST_RAY.md)
and [lifting argument](WALL_LIFTS.md) would then give the actual
groups, without first requiring a theorem about every local fold.

## 11 December 2026, all irreducibles in F4

The [classification and proof guide](F4_CLASSIFICATION_SESSION.md)
gives \(S_{N_\lambda}\) on the **actual** generic inverses of
every nonzero irreducible Springer–Cayley map in type F4.
All 15 ordinary Dynkin supports are covered with no size cutoff.
The group is the same on the ordered Cartan, simultaneous Weyl
quotient and Lie algebra. Distinct weights have independent actions.
This supersedes the earlier finite-exception qualification for F4.

The [mixed proof](F4_MIXED_GEOMETRY.md) and the
[independent audits](F4_INDEPENDENT_REVIEW.md) give two routes
through the remaining supports. After removing the square of the
forced root product there is one reduced irreducible determinant
factor for every weight, including [23](F4_MIDDLE_EXACT.md)
and [123,234](F4_ONE_END_EXACT.md). There is one nonconical
branch hypersurface with exactly one fold at its general point. Its affine
symmetries and the joint actions with changed targets are
determined on the [Cartan](F4_AFFINE_RIGIDITY.md) and the
[Lie algebra](F4_LIE_RIGIDITY.md). Connected
[torus isogenies](F4_TORUS_LIFTS.md) allow exactly the shifts
of total zero.

The [one-fold proof](F4_SINGLE_FOLD_GUIDE.md) excludes competing
critical points for all weights. Its key additional obstruction
for a perpendicular radial target uses the degree of
[a derivative of the vertex support](F4_ORTHOGONAL_SUPPORT.md).
It gives a second proof of full symmetry by transpositions.
The [three-frequency calculation](F4_FREQUENCY_AUDIT.md)
also gives a proposed proof of the pairwise disjointness
assertions in Gutkin's Conjectures 1 and 2 in his preprint.

The [degree comparison](F4_DEGREE_GAP.md) identifies the two
smallest degrees, 96 and 384, uniquely. On general affine lines
the sharp first possible genus of a substitution losing inverse
permutations is 97 on the ordered Cartan and 191 on the Lie
algebra. The Weyl marking alone can lose information at genus 10.
See [ordered curves](F4_ORDERED_GENUS.md), the
[path theorem and list tests](F4_PATH_GENUS.md) and
[the graph and degree proof](F4_CLASSIFICATION_AUDIT.md), §§21–23.

These are project deductions with internal checks. No priority
claim is made. The all-types monodromy problem is still open.

**Latest conclusion of the wall session.** The [two-layer E6 proof](WALL_FIELD_E6_COMPLETE.md)
now proves maximality outside one unspecified finite set in the entire
E6 chamber, also for lists with the joint norm condition. See the
[quadratic review](WALL_E6_QUADRATIC_REVIEW.md). The new
[plane determinant criterion](WALL_PENCIL_CRITERION.md) offers a
route in higher multiplicity. Its remaining root applications are open.

## 3 December 2026, exceptional chamber walls

Read the [wall theorem and review guide](EXCEPTIONAL_WALL_SESSION.md)
for exact hypotheses and reproducible checks. The full classification
is **open**. These are project deductions. They extend the previous
strict and rank-two results on geometric monodromy for irreducible
Springer–Cayley maps on simply connected groups.

* On **every fundamental ray**, and in E at **every simple highest
  vertex**, the maximal group rule on actual inverse points now
  holds without size exceptions. The [overlapping face proof](WALL_FACE_SIEVE.md)
  eliminates all 48 simple wall supports from the outstanding list.
  [Parity and lifting](WALL_LIFTS.md) reduce the individual question
  to alternating containment on ordered packets in E. The E6 norm
  condition and E7 even-total condition still apply.
* In F4 both [middle labels positive](WALL_F4_ONE_END.md) also
  suffice exactly. The [full F4 argument](WALL_F4_THREE.md)
  leaves at most finitely many possible exceptions, confined to
  seven mixed supports. In E, [phase specialization](WALL_FIELD_SPARSE.md)
  covers every triple and 69 of 120 four-node directions, with
  finite qualifications and arbitrary bounded other labels.
  The report explains the remaining dimensions and the separate
  last E6 argument. No failure of maximality is known here.
* For lists of distinct irreducibles with common trace normalization,
  packet signs are independent throughout [F4](WALL_F4_JOINT_ALL.md),
  [E6](WALL_E6_JOINT.md) and [E7](WALL_E7_LAST_RAY.md). Thus in
  individually settled families only joint E6 norm totals can couple
  their actions. [E8](WALL_E8_JOINT.md) has a sufficient tensor test.
  The [later proof](E8_ALL_SIGNS.md) covers arbitrary E8 lists.
* Independent checks, corrected errors and limitations are detailed
  in the [report](EXCEPTIONAL_WALL_SESSION.md). The numerical checks
  have a [replay manifest](irreducible-monodromy-verification.json).
  No external verification, publication or priority claim is implied.

## 3 December 2026, strict exceptional classification and finite exceptions

The [strict exceptional theorem](STRICT_EXCEPTIONAL_MONODROMY.md) now includes **every** strictly dominant E6, E7 and E8 weight. It supersedes the earlier sign gaps and dominance restrictions below. These are project deductions with internal checks. No external certification or priority claim is intended.

* The [E6 plane proof](E6_SIGNED_SESSION.md) supplies the missing odd permutation without assuming self-duality. E6 has all permutations on effective points. For central triples, both the zero-total group and the [full wreath product](E6_TOTAL_SESSION.md) occur. The [oriented boundary test](BOUNDARY_EULER_ROTATIONS.md) decides which, with an independent graph-ideal formula. The joint rotation sums can be dependent, for instance for a dual pair.
* The [E6](E6_JOINT_BRANCH.md), [E7](E7_SIGNED_PLANE.md) and [E8](E8_JOINT_BRANCH.md) branch comparisons give independent packet permutations for arbitrary finite lists of distinct strictly dominant weights of one type. The E7 individual action permits exactly even total reversals of the pairs. E8 has full symmetric action. The more involved joint E8 proof has a [separate review](E8_SCALE_INDEPENDENT_AUDIT.md). None of that comparison is needed for the individual classification.
* The [finite-exception theorem](FINITE_EXCEPTION_MONODROMY.md) proves a stronger **single critical packet** on the vertex branch outside a finite set of strictly dominant weights in every fixed irreducible root system of rank at least three. The [successive comparison](SINGLE_FOLD_SURROGATE.md), [unit estimate](SINGLE_FOLD_UNIT_PROPAGATION.md) and [independent review](SINGLE_FOLD_INDEPENDENT_REVIEW.md) explain the bound. We have no useful numerical threshold. The [simple vertex extension](SIMPLE_VERTEX_SINGLE_FOLD.md) reaches some walls. Single-packet geometry alone does not settle propagation across other critical divisors.
* For the related map obtained by dividing by the character minus a common general constant, the [shifted trace theorem](SHIFTED_TRACE_MONODROMY.md) and [independent audit](SHIFTED_TRACE_AUDIT.md) give simultaneous monodromy including lifts for **all** nontrivial irreducibles in **all** simple types. The [projection theorem](SCALAR_PROJECTION_THEOREM.md) gives the degree drops at special constants and a common polarization. This rational change of the map can change monodromy.

See the [session record](STRICT_EXCEPTIONAL_SESSION.md), [classification guide](IRREDUCIBLE_MONODROMY_CLASSIFICATION.md) and [review guide](IRREDUCIBLE_MONODROMY_REVIEW.md) for scope, proofs and reproducibility. Older entries remain useful as history.

### Consequences of the strict theorem

The [specialization guide](INVERSE_SPECIALIZATION_GUIDE.md) is the entry point for results on one numerical equation. These are additional project deductions. The main monodromy classification concerns a generic target. The specialization statements require the chosen general line to be fixed first, depend on the finite list, and give no effective exceptional set.

* **Explicit computation.** [Weight convolution](WEIGHT_MOMENT_ROTATIONS.md) gives finite integer methods for degree and rotations, potentially very expensive. On one E6 sublattice [27 heights](E6_HEIGHT_RULE.md) decide all rotations. A common minuscule determinant then gives the only possible shared cubic. [Arithmetic descent](STRICT_ARITHMETIC_MONODROMY.md) over split fields adds at most one simultaneous reversal. There is a [diagram comparison](OUTER_E6_MONODROMY.md) as well.
* **Geometry of restrictions.** A [general ordered translate](STRICT_LINE_MONODROMY.md) suffices. Lines through zero lose the totals. One [highest Kostant line](INVARIANT_LINE_MONODROMY.md) realizes everything including independent marking. On this last line the [only possible extra low-genus field](LOW_GENUS_INVERSE_THEOREM.md) through genus one is the explicitly tested minuscule cubic. This accounts for every rational or elliptic substitution and, by Faltings, every rational specialization outside a finite set.
* **Ordinary lines.** On a general [ordered Cartan line](ORDERED_CARTAN_SPECIALIZATION.md), the full arithmetic group occurs with only finitely many exceptional rational values. A second [logarithmic proof](ORDERED_LOG_RAMIFICATION.md) even allows bounded algebraic degrees 3, 3, 4 respectively. On a general [Lie algebra line](GENERAL_LIE_LINE_SPECIALIZATION.md) one also retains the independent Weyl marking, through parameter degrees 6, 9, 15. These strengthened bounds use Song–Tucker, Proposition 2.3. Both comparisons admit higher degree paths. The [finite-field and prime densities](INVERSE_POINT_STATISTICS.md) for actual rational solutions follow by Chebotarev, including an exact test for dependence of the limiting hit events.
* **Endpoint and comparison updates.** On a general degree-\(m\) polynomial path in the ordered Cartan the inclusive range is now \(\lfloor m\,\operatorname{rank}(G)/2\rfloor\) by the [strict finite ramification argument](ORDERED_PACKET_RAMIFICATION.md). On a straight ordered line every substitution from a curve of genus at most 24 preserves the full group. At genus 25 the only possible loss is the minuscule E6 cubic. The [separate adjoint result](ADJOINT_ORDERED_SPECIALIZATION.md) treats all five exceptional types and identifies the smallest genus of a proper intermediate field, attained precisely by choosing one effective inverse. The [mixed-list comparison](ADJOINT_STRICT_COMPARISON.md) gives independence of the adjoint entry from all strict E8 entries and from non-self-dual strict E6 entries. The analogous mixed comparison for self-dual E6 and E7 remains open here.
* **Different scope.** [All-support single folds](ALL_SUPPORT_SINGLE_FOLD.md) and [reduction to primitivity](PRIMITIVITY_SUFFICES_E.md) are further research toward walls. The former needs more review of its uniform phase argument. Even accepting it, primitivity on arbitrary walls remains open. The [classical cyclic constructions](ODD_CYCLIC_REALIZATION.md) are additional work with their own specific hypotheses. None is used to establish the strict E theorem.

For proof dependencies, independent audits, computational scope and open obligations see the [strict review](STRICT_EXCEPTIONAL_REVIEW.md). In particular independent checks here mean internal mathematical arguments and finite tests. Earlier narrower claims below describe preceding stages.

**3 December 2026. Inverse monodromy by highest weight.** Start with the [classification guide](IRREDUCIBLE_MONODROMY_CLASSIFICATION.md), [internal review](IRREDUCIBLE_MONODROMY_REVIEW.md) and [session history](IRREDUCIBLE_MONODROMY_SESSION.md). The question concerns all nontrivial irreducibles of a complex simple simply connected group. The full classification remains open. The following are internal research deductions with separate dependencies.

* **All weights.** The [trace separates effective points](CHARACTER_PRIMITIVE_ELEMENT.md), the [rational deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md) classifies the symmetries and pairings, and [conical inertia](CONICAL_INERTIA_THEOREM.md) isolates a transitive subgroup. [Rigidity](JOINT_MONODROMY_RIGIDITY.md) controls rational comparison in rank at least three outside the independent vector quadratics.
* **Complete ranges.** All labels through rank three, even simultaneously. See [rank one](A1_JOINT_MONODROMY.md), [two](RANK_TWO_JOINT_MONODROMY.md), [three](RANK_THREE_ALL_MONODROMY.md). Other ranges include [minuscule and quasi-minuscule](MINUSCULE_MONODROMY_CLASSIFICATION.md), all classical fundamentals, stable diagrams and spinors, [F4 fundamentals](F4_FUNDAMENTAL_MONODROMY.md) and [exceptional fundamental stretches](STRETCHED_EXCEPTIONAL_SEPARATION.md). A [negative spin return](B_TENSOR_NEGATIVE_RETURN.md) first occurs for tensor weights in rank sixteen.
* **Strictly dominant weights.** In A, D and E and specified double-bond ranges, [alternating containment](REGULAR_ALTERNATING_THEOREM.md) and [lifts](ALTERNATING_DECK_LIFTS.md) reduce even simultaneous groups to [abelian tests by divisor orders and half-orders](REGULAR_LIFT_AND_SIGN.md). [Compact parity](WEYL_PARITY_THEOREM.md) determines the individual groups throughout [E8](E8_REGULAR_SYMMETRIC.md), [E7](E7_REGULAR_SYMMETRIC.md) and [self-dual E6](E6_SELF_DUAL_SYMMETRIC.md). [D5 restriction](E6_AXIS_RAYS.md) and the [all-directions theorem](E6_ALL_DIRECTIONS.md) give symmetric effective groups along arithmetic progressions in every dominant direction from three E6 seeds, with [independent checks](tools/check_e6_regular_audit.py). [Dominance independence](EXCEPTIONAL_DOMINANCE_INDEPENDENCE.md) separates the three E families just specified along chains, with a [second proof and F4 extension](EXCEPTIONAL_DOMINANCE_AUDIT.md). [Joint intermediate fields](JOINT_INTERMEDIATE_FIELDS.md) are determined even without sign independence in the simultaneous alternating range. In [F4](F4_WEYL_PARITY.md) oddness holds without determinant assumptions. [Split real](REGULAR_REAL_ODDNESS.md), [fixed-plane](SIGNED_PLANE_PARITY.md) and [spin](SPIN_PLANE_PARITY.md) arguments handle further classical weights.
* **Priority.** Resolve the odd sign for arbitrary non-self-dual regular E6, then reach weights on the walls. The compact parity argument gives oddness and leaves open uniqueness of the fold orbit. Preserve that distinction.

**2–3 December 2026, exceptional adjoint monodromy.** The [classification and proof map](EXCEPTIONAL_ADJOINT_MONODROMY.md) complete the generic inverse permutation theorem for all simple types and central forms. On the effective torus every permutation occurs. Lifts have exactly the product-one rotations on the marked base, with only the known rank-one enlargement on forgetting the marking. The new ordered effective branch degrees for F4, E6, E7 and E8 are respectively 1536, 8748, 140224 and 2626560. The common critical-divisor proof uses widths along coroots of long roots. A [uniform lifting theorem](POSITIVE_CHARACTER_LIFT_THEOREM.md) extends the ordered result to arbitrary connected finite torus isogenies. The [large-target audit](EXCEPTIONAL_LARGE_TARGET_AUDIT.md) independently bounds the E6 and E7 degrees. Isolating one actual fold requires extra work. The [E6 proof](E6_ARITHMETIC_MONODROMY.md) lifts a critical source and 2748 smooth inverses together. The [E7 proof](E7_BRANCH_GEOMETRY_AUDIT.md) separates two opposite angular folds by the middle layer of roots. The [crosspolytope proof](EXCEPTIONAL_GAUSS_WORK.md) recovers critical points from tangent normals in F4 and E8. See the [research record](EXCEPTIONAL_MONODROMY_OVERNIGHT.md) for audits, repairs and the next question. These results concern the fixed adjoint character. Priority has not been established.

**2 December 2026, consolidated classical adjoint theorem.** All ranks of A, B, C and D have symmetric effective monodromy and the full product-one central rotation group on the marked Cartan. The projective degree and the irreducibility of the effective branch divisor are known, with the two-point rank-one exception. Odd type D has an explicit correction from the poles of the torus Jacobian at finite escape walls. The unmarked group, actual Lie cover and generic regular Jordan fibers have separate comparisons. Both fundamental \(G_2\) representations were checked independently: the groups are \(S_6,S_{18}\). At this earlier checkpoint the two exceptional central-lift conclusions were still conditional. [Theorem, sources and proof map](CLASSICAL_ADJOINT_INVERSE_BRANCH_THEOREM.md) · [General Jordan-fiber criterion and scheme audit](JORDAN_FIBERS_OVER_ETALE_TORUS_POINTS.md) · [\(G_2\)](G2_CAYLEY_MONODROMY.md)

**Classical adjoint monodromy beyond type A.** For \(Sp_{2n}\), \(n\ge4\), the effective permutation group is symmetric on \(4^n/2\) blocks and all even central flips occur over the ordered Cartan. The [quartic comparison proof](CLASSICAL_ADJOINT_MONODROMY.md) and the [root-gradient check](tools/check_classical_adjoint_branch_jacobian.py) use different descriptions. The ongoing program is testing how that mechanism changes in orthogonal types and at smaller rank.

**Follow-through on the recurrent program.** The [regular-class monodromy proof](SL_ADJOINT_BLOCK_MONODROMY.md) returns the type A results to the original singleton/double target strata. Two independent arguments give the effective symmetric group, and the determinant equations identify the central rotations and the change on forgetting two singleton labels. The [branch divisor proof](SL_ADJOINT_BRANCH_IRREDUCIBILITY.md) determines irreducibility in every rank. The [type B and D spin comparison](B_SPIN_SQUARE_MONODROMY.md) supplies a second simple-group family with all three target bases distinguished. A rank-independent quartic argument for the symplectic adjoint representation is the next live proof path.

**2 December 2026, inverse-branch geometry.** The [program and all-simple-type degree table](INVERSE_SPRINGER_CAYLEY_PROGRAM.md) consolidate the finite torus opens, their boundary losses and the next questions. The type A adjoint monodromy on \(N(2^N-2)\) sheets is the sum-zero subgroup of the cyclic wreath product, proved by [finite ramification](SL_ADJOINT_EFFECTIVE_MONODROMY.md) and by [explicit loops](SL_ADJOINT_MONODROMY_ASYMPTOTIC.md). The [central and quotient theorem](SL_ADJOINT_CENTRAL_MONODROMY.md) explains the exceptional change of base in \(SL_2\). The [branch degree and multiplicity](SL_ADJOINT_BRANCH_DEGREE.md) come from independent line sections. The [self-dual norm theorem](SELF_DUAL_SPRINGER_SHEET_PRODUCT.md) extends the total-rotation restriction across simple types. An infinite family of [trace-polynomial characters](SL_TRACE_POLYNOMIAL_MONODROMY.md) realizes the full wreath product. These are internal mathematical deductions; the cited inputs and independent arithmetic checks are given in each note.

**2 December 2026, classical fibers beyond the counting recurrence.** The [classical fiber program](CLASSICAL_ADJOINT_FIBER_PROGRAM.md) gives closed counts for regular sources and for all conjugacy classes over generic semisimple targets, class dimensions, the exceptional nilpotent schemes in C/D, and degeneration results. It also records arbitrary Jordan transport over generic semisimple parts and closed counts above regular Lie targets. The [torus and full-group nonproperness theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) connects the scope of finiteness with the earlier rank-one occupancy calculation. The numerical certificates are internal checks, and the scheme and specialization statements have separate written arguments.

**2 December 2026, counting conjugacy classes.** For \(SL_N\) the number of regular classes over a generic centralizer-exact target with \(s\) singleton and \(d\) double blocks is \(N2^s\) for \(d>0,s>0\), and \(N(2^N-2)\) on the torus. All other proper block patterns give zero regular classes. The entire generic fiber is a smooth disjoint union of semisimple orbits; with arbitrary target multiplicities \(m_i\) it has \(N(\prod_i(m_i+1)-\gcd(m_i)-1)\) classes. Matrix, character and permutation arguments and direct rational quotient checks are recorded. The all-type finite counting goal has an exact root-data recurrence and a separate Weyl-stabilizer formula. Efficient block formulas for \(B,C,D\) at nontorus Levis are a next target. [Type A theorem](SL_ADJOINT_REGULAR_ORBIT_COUNTS.md) · [All-type recurrence and independent checks](ADJOINT_ORBIT_COUNT_RECURRENCE.md)

**1 December 2026, complete adjoint generic nonemptiness and excess.** The [all-type theorem](ADJOINT_GENERIC_EXCESS_CLASSIFICATION.md) classifies every proper Levi of every simple simply connected complex group. The only positive cases are \(E_6/A_5\) (two parameters), \(E_7/A_5\) with perpendicular \(A_2\), and \(E_7/(A_5+A_1)\) (one parameter each). Each varying coordinate is absent from every central weight-space character. A [structural criterion](BRANCHING_CRITICAL_VALUE_NORMALS.md) gives existence and exhaustion from the full branching. The [coverage check](tools/audit_adjoint_excess_coverage.py) matches the closed rule to the family theorems on all 463 exceptional standard subsets. The earlier classical all-rank proof and all-type scheme smoothness are inputs.

**Earlier on 1 December, finite coefficient rule.** The [finite coefficient rule](ADJOINT_FIBER_BRANCHING_RULE.md) decides generic emptiness and the set of excess dimensions from the full adjoint branching. The [single-factor theorem](SINGLE_A_LEVI_BRANCHING.md) explains excess two, one and zero among the nonempty exceptional Levis with derived group of type \(A_5\). Two other standard \(E_7\) embeddings are empty. The [subsequent goal](ADJOINT_EXCESS_RESEARCH_GOAL.md) led to the all-type theorem above.

The 29 October checkpoint follows. The research priority is **generalizable statements**:
uniform formulas, structural explanations, sharp hypotheses and counterexamples.
Individual group calculations serve as tests of those statements and remain
valuable exact results with their own stated scope.

Active direction: ordinary classical integral Springer images, explicit
adapted bases and multiplication. The user selected this return before
further equivariant work. The prior K-theory results remain preserved.

**29 October, IMG-44:** [the adapted-basis note](CLASSICAL_ADAPTED_SMITH_BASIS.md)
extracts a single simultaneous basis from the existing primitive-prefix
proof. Its dual gives explicit integral B and D square-sector classes,
an exact multiplication rule, and the canonical multiplicative Smith
filtration. A primitive divided-power corner consists of monomial
symmetric functions with all parts in [ceil(n/2),A], divided by 2^length.
It contains every highest-exponent class and has an exact image
intersection. This is a constructive deduction from the earlier proofs,
not a new multiplicity formula or an external review.

**29 October, IMG-45 and IMG-46:** [the full D basis](TYPE_D_EXPLICIT_INTEGRAL_BASIS.md)
now includes Euler gluing, with separate native/Sage checks of the
integral embeddings and multiplication. The
[geometric denominator formula](CLASSICAL_SATURATION_GENERATORS.md)
expresses the B/D square saturation through kernels of restriction to
the square-zero defect varieties W_t. High monomial symmetric functions
give a uniform subideal of each kernel and exactly the top kernel.
Equality at every level is the remaining short-presentation conjecture;
nine finite integral ideal checks do not settle it. IMG-47 now proves
every layer when the smaller block has size two, in arbitrary rank,
by monic integral straightening. The next proof target is a
higher-variable straightening rule, not another rank census.

Preceding direction: equivariant/K-theory Springer-image specialization; the
Cayley-fiber work is shelved. IMG-37 classifies faithful specialization
for the full literal defining SL_m/P1 source: exactly m=2. For m>=3 the
finite defect has precisely the primes dividing m.

**28 October, IMG-43:** [the next elementary layer](TYPE_A_K_NEXT_ELEMENTARY.md)
proves (Delta_m)_(p+3),(p)=(Z/p^v_p(m))^a_(p+3) for m>p>=5.
The weight-three Witt comparison is complete, using a generalized
Bockstein argument and explicit monomial detectors. At m=p the formula
is (Z/p)^(a_(p+3)-2): coefficient deletion and the root equation each
remove one factor, with source membership supplied by a degree-three
identity and the full root intersection proved separately.
The following paragraph records the preceding moment stage.

Next structural target: the entire first Frobenius band p<=d<2p.
The improved high-coefficient recurrence now settles every nonpolarizable
sector k>=p for odd p. What remains is a uniform comparison of the full
and proper binary-hyperplane tensor obstructions in k<p, followed by
the elementary Witt comparison. No full-band multiplicity theorem is
claimed. This targets a general mechanism rather than another rank table.

**28 October, IMG-41 and IMG-42:** [the first corrected formula](TYPE_A_K_FIRST_CORRECTION.md)
now completes weight p+2 for every odd p dividing m: for m>p the factors
are (Z/p^s)^(a_(p+2)-1) plus Z/p^(s-1); for m=p they are
(Z/p)^(a_(p+2)-2). The [next-layer moment theorem](TYPE_A_K_NEXT_LAYER_OBSTRUCTION.md)
explains a source/ideal torsion cancellation in weight p+3 for p>=5,
giving the uncorrected partition multiplicities for the actual unrooted
MOMENT image. IMG-43 subsequently completes the elementary Springer comparison
and its root boundary in that degree. A general high-coefficient recurrence handles arbitrary excess
and rank after inverting excess! (and 2 at excess one), while an explicit order-five class
in weight twelve disproves an unrestricted relative-saturation extension.
All are internally checked written deductions, not external review or
priority claims. Here specialization forgets equivariance in K-theory;
it does not identify K-theory with integral cohomology.

The following IMG-40 paragraph records the preceding stage; its p+2
multiplicity gap is now closed by IMG-41.

**28 October, IMG-40:** [a closed partition formula](TYPE_A_K_STABLE_MULTIPLICITIES.md)
now determines every p-primary factor in weights d<=p, and d=p+1 for odd
p, uniformly in m:
(Delta_m)_d localized at p is (Z/p^v_p(m))^a_d, with
a_d=sum_(k>=2) P_k(d-2^k+1). A universal moment source and two exact
subset-hyperplane annihilators explain the multiplicities. Integral
saturation and an injective mass specialization retain the actual image.
A divided-power argument extends saturation to d=p; the first Witt
coordinate correction preserves the defect, including the root boundary m=p.
A bilinear gluing and Bockstein argument proves the next degree for odd p,
with a corrected integral basis. The square f_1^2 kills the entire defect.
A fixed tensor certificate also proves (m/p)[q_1 q_(p+1)-m q_(p+2)]=0
for all odd p|m, without yet giving the full multiplicity correction. The established
Artin transfer carries the formula to full flags and parabolics at primes
not dividing the gcd of their Levi block sizes.
The full degree-three piece is also determined at the small primes.
Degrees beyond these ranges remain unresolved; the stable formula
demonstrably fails unchanged at m=10, p=5, d=7. Independent jet and dual-constraint checks pass; external
review and priority remain unestablished.

**28 October, IMG-39:** [the integral difference-trace recurrence](TYPE_A_K_INTEGRAL_RECURRENCE.md)
now proves m Delta_m=0 in EVERY rank. It constructs all homogeneous
coefficient-ideal lifts using Newton sums, integral Hasse translation,
and the known periodic binomial-content formula. This closes the uniform
overflow and full annihilator gaps, including mixed-prime ranks. The
proof applies more generally to the full jet source of any monic
polynomial specializing to (X-a)^m over an augmented Z-algebra. A native
integer replay and an independent companion-matrix/symbolic check pass;
external review and literature priority remain unestablished.
The coefficient-family theorem also gives the m upper bound for the
projective equivariant cohomological root-polynomial image; it does not
prove sharpness for that different coefficient family.

An integral degree-three class now proves the FULL exponent exactly m
for EVERY m>=3. Its exact order is detected independently by a Q/Z
functional and maximal minors; IMG-37's nonzero 2-primary part completes
the m=2 mod 4 case. A free integral Artin-source extension gives the full-flag defect
as (m-1)! copies of the projective defect, with graded shifts. For Levi
block sizes n_i the same cofree-source argument transfers p-locally when
p does not divide gcd(n_i), and integrally when gcd(n_i)=1; in the latter
case the ungraded group is (m-1)!/(product n_i!) copies of Delta_m.
Integral relative traces give an m*gcd(n_i) bound for every parabolic,
without claiming sharpness at the excluded primes. The prime-power
largest-order quotient (Z/m)^phi(m) splits noncanonically. Full Smith
multiplicities, excluded parabolic
primes and other representations remain open.

The earlier [relation criterion](TYPE_A_K_ANNIHILATOR.md),
[homogeneous descent and finite certificates](TYPE_A_K_GRADED_LIFTS.md),
and [prime-power lower-bound proof](TYPE_A_K_PRIMARY_LAYERS.md) remain
valid intermediate results. Their historical negative proof flags do
not describe the new trace argument. No API or PDF was changed.

GEO-97 completes [the classical polynomial-adjoint block classification](CLASSICAL_POLYNOMIAL_ADJOINT_BLOCKS.md).
The ordinary adjoint classification was already complete at GEO-49; the
recent literature report's roadmap overlooked that fact. The new result
classifies constant dominant components and representation-dependent
nonemptiness for every actual f(chi_Ad), with zero generic transverse excess.
Only all-four-block patterns and the B3/GL1 SO5, D4/GL1 SO6 patterns can lose
all dominant components. Exact value tables give the f' test. The D5 double-
zero boundary is retained as a nonreduced, nondominant control. Separate
symbolic and ambient-root checks corroborate the proof; external review
and literature priority remain unestablished. A subsequent focused
[exhaustion audit](CLASSICAL_POLYNOMIAL_ADJOINT_BLOCKS.md#8-focused-component-exhaustion-audit)
supplies the actual hypersurface normal form, distinguishes central covers
from ramified quotient maps, and verifies the passage to regular group
fibers. Six two-sided block-ideal equalities and five residual-ideal
decompositions pass. This strengthens GEO-97 without changing its table
or adding a new result ID; GEO-49/93/95 remain explicit theorem inputs.

Current direction (GEO-93--96): [generic nonemptiness and excess from
critical values](ADJOINT_NONEMPTINESS_CRITICAL_VALUES.md), followed by
[polynomial-character representation extensions](CHARACTER_COMPOSITION_FIBERS.md).
The clean-component central image is proved rational linear and determined
by a torus stabilizer. This gives a structural criterion, explicit root
corollaries, and a separation of finite central data from smooth excess.
The general root-data classification is still open. Character polynomial
composition preserves proper-Levi generic smoothness, with an exact
component-survival rule; type A nonemptiness survives, whereas an E6
shifted-adjoint tensor family erases the contact stratum. The adjoint
zero-target calculation also extends the theorem to semisimple groups
and all Levis. These are written deductions with independent exact
controls, not external review or claims of literature priority.
GEO-96 gives a direct all-q contrast to type A: the GL4^q strata in
B_(4q), C_(4q), D_(4q) have constant adjoint character and an exact
polynomial-character survival rule. In C and D, adjoint tensor powers
of order at least two erase their nonempty generic regular fibers.

GEO-92 adds a [fresh E8 degree and actual-group transfer audit](E8_DEGREE_TRANSFER_AUDIT.md).
It found no fatal gap, independently reconstructed the original critical
generators, and strengthened the infinity multiplicities to exactly 3,1,1,1.
It also records the formal extension to central quotients of simple groups.
The finite-prime membership engine remains an explicit computational
dependency. Its recommendation of OPEN-14 (equivariant image specialization)
was an alternative; the user selected the Cayley geometry direction above.

GEO-91 supplies the [consolidated adjoint theorem and dependency audit](ADJOINT_GENERIC_FIBER_THEOREM.md).
It found no additional gap in the common scheme reduction, coverage or
characteristic-zero certificate implications. A fresh native check enumerates
445 E-type standard subsets and replays all 136 cubic transfers. This is an
internal proof review with explicit computational dependencies, not external
peer review or a new uniform proof. Independent mathematical review is the
recommended next step.

The [review package](review/adjoint-generic-fibers/README.md) is now prepared
against pushed proof commit 4c21f18, with an explanatory certificate guide,
a file manifest and isolated replay commands. This packages GEO-90/91;
it adds no theorem or external-review endorsement. In particular the
finite-prime memberships depend on one pinned exact F4 engine, whereas
the native audit independently checks the specified polynomial identities
and monomial dimension/degree counts.

Current exceptional coverage: A-D, G2, F4, E6 and E7 are covered by the
recorded adjoint generic regular-fiber proofs. GEO-86 certifies the E8
Weyl equivalences and transfers the three existing E8 proofs to seven
standard subsets. GEO-87 adds the 21-member A1^3 class and GEO-88 the
28-member A2+A1^2 class. GEO-89 closes four more classes (29 subsets):
that checkpoint covered 247/255. **GEO-90 now completes the final
A2+A1^3 class and all 255 proper E8 standard subsets**, closing the
all-simple adjoint generic regular-fiber theorem by cases. Its
[degree-at-infinity proof](E8_LAST_ADJOINT_FIBER.md) keeps the actual
critical scheme and allows empty generic fibers. The remaining goals
include nonemptiness, special targets, and a uniform root-theoretic
explanation. Earlier dated checkpoints below retain their historical
scope. See also the
[four-case checkpoint and its then-remaining gap](E8_FINAL_CASES.md) and the
[complete class table and scheme-preserving transfer](E8_WEYL_TRANSFERS.md).

LIMIT-20 now rules out full Weyl symmetry plus actual-character positivity
as a sufficient first-jet principle: an actual SL3 representation and
all its tensor powers have generic nonreduced fibers in a proper Levi
central stratum. The representation is reducible and NOT adjoint.
[The exact construction](WEYL_JET_OBSTRUCTION.md) also records uniform
adjoint long-root jet identities and the still-missing ideal implication.

The 26 October continuation adds GEO-81, a generic-smoothness theorem
for arbitrarily many square-discriminant blocks sharing one affine
variable. It handles the ramification boundary and embedded structure.
LIMIT-19 prevents assuming this is a universal affine normal form:
the existing E8 root-derived model has a squarefree quartic highest part.
No new exceptional coverage follows. See [the coupled proof and exact
remaining root problem](SHARED_SQUARE_COUPLINGS.md).

This is the working index of results, partial results and questions for this
program. An **open question** means unresolved here, not necessarily open in
the literature. Literature priority is separate from mathematical validity.
The supporting proofs and [proof/source audit](PROOF_STATUS.md) determine the
precise hypotheses; this ledger does not replace them or re-audit them.

The [current fiber-program review](CAYLEY_FIBER_REVIEW.md) states the active
goal: explain generic regular-source Springer fibers from Levi branching.
BASE-07 isolates the standard geometric criterion; verifying its hypotheses
from roots and central characters is the research problem. GEO-71/72 now
give a [common binary criterion](BINARY_BRANCHING_FIBERS.md) and two E7
applications, historically raising coverage to 123/127; GEO-82/85 now
complete E7. The user resumed case completion on 26 October. At the
checkpoint in the [uniform adjoint conjecture note](UNIFORM_ADJOINT_PROOF_TARGET.md),
one certified E8 Levi class remained. GEO-90 now closes that case;
GEO-93--96 above record the subsequent nonemptiness and representation work.
The earlier trace-form attempt and its then-missing rank bound remain
recorded there as proof-method history.
The continuation rules out the stronger larger-centralizer shortcut:
Sp4 adjoint has an exceptional nonzero central target with exactly the
specified GL2 centralizer and a regular-source transverse triple point.
This tests a uniform proof route; it adds no coverage and does not
disprove generic smoothness. The desired uniform trace-identity argument
remains unresolved, although the required case bound is now proved by
the separate degree certificate.
GEO-73 now proves [uniform central rigidity](CENTRAL_RIGIDITY_FIBERS.md):
the character is constant on every reduced semisimple-fiber component,
and generic fibers have finite image in the Levi abelianization. This
holds for every nondegenerate trace representation, including nonregular
source points; it does not remove nilpotents or prove generic smoothness.
The subsequent proof-method audit gives an abstract potential whose
finite central scheme image remains a double point at every nonzero
target. Even generic scalar central specialization can therefore lose
fiber structure (length 16 becomes 15). This is an exact limitation of
the trace/gradient argument, not an adjoint counterexample or a new
coverage result; see section 5 of the GEO-73 note.
A quartic three-variable variant has the same failure, showing that
the earlier degree bound alone cannot close the general proof.
GEO-74 now proves the actual adjoint cubic-coefficient restrictions uniformly
in simply laced types: mixed cubic coefficients are single Laurent units;
A1-triple coefficients are independent primitive binomials attached to D4
subsystems and isolated centralizer A1 factors. Their trace coordinates
give an exact scheme-preserving elimination of the corresponding central
torus variables on the stated fibers. This is structural progress, not
a proof of smoothness of the remaining coupled critical equations.
GEO-75 extends the coefficient description to every external quadratic
and cubic term: their weights are simplices or cross-polytopes, giving
standard A/D characters of isolated centralizer factors. All centralizer
root functions e^beta-1 are units on the relevant actual fibers. There,
individual nonlinear-coefficient divisors are smooth or have transverse
D2 crossings. A common centralizer character system proves reducedness
of EVERY simultaneous nonlinear-coefficient zero scheme on this open.
It does not prove reducedness or generic smoothness of the coupled
affine critical scheme; the main conjecture is still open.
The subsequent rank attempt changes only the linear term of an existing
adjoint model and obtains an honest reductive-Levi representation with
generic nonreduced fibers. Its nonlinear coefficients and constant term
are unchanged. Thus that coefficient data cannot imply the rank bound.
The exact adjoint linear multiplicities prevent this particular resonance;
a uniform nonresonance argument using the full character remains missing.
This is recorded as a limitation of GEO-75, not as new adjoint coverage
or another completed step toward the main smoothness theorem.
The 25 October differential-identity attempt also remains unsuccessful:
the flat root-length Laplacian identity survives the nonreduced control,
and invariant torus derivations do not give the ordinary quotient
Jacobian ideal at the discriminant. The full Weyl symmetry needed to
distinguish the adjoint character has not yet supplied the rank bound.
The active note records this failed route without adding a result ID.
The subsequent bracket argument supplies an exact Casimir expression
for the differential but no target relation: its commutator consequence
is the existing equivariance identity, and its first-order automorphism
constraints are already accounted for by tangent vectors to G. The
differential kernel need not be a Lie subalgebra. These limitations are
proved and checked in the active note and existing Sp4 audit; there is
no new generic-smoothness claim or ledger entry.
The higher-order follow-up derives the corrected effective quartic after
eliminating nondegenerate Hessian variables, including central variables.
It agrees with the original Sp4 triple-point ideal and the exact smooth
E6 excess. This is an application of the standard splitting lemma, not a
new uniform theorem. The remaining obstruction is still to exclude a
dominant incidence component with nonconstant residual potential; no
such image bound follows from the jet calculation. No new ID is added.
The generic-target attempt now retains the full fiber algebra over C(c).
It distinguishes legitimate target localization from source localization,
which can delete the entire E6 excess fiber. The altered-Levi control branch
also has a separable central image and smooth generic component points,
but a persistent embedded nilpotent at their intersection. Thus those
weaker properties cannot prove the adjoint conjecture. The full generic
algebra's regularity at ALL points remains open; no new ID is added.
The weaker reducedness attempt also remains open. Its two requirements
are multiplicity one at minimal primes (R_0) and no embedded primes (S_1).
Neither follows uniformly from the current root arguments. An equivalent
certificate is a nonzero target polynomial p killing the nilradical of
the relative incidence algebra; none has been constructed uniformly.
The active note records the failed depth argument without claiming a theorem.
The subsequent bounded search tests two full E8 adjoint characters for
a nilpotent counterexample. It proves the entire relative critical scheme
of one candidate smooth, including its central boundary. The other has
a finite etale rank-38 relative algebra over the CENTRAL SOURCE function
field, with independent symbolic/modular corroboration; that screen alone
left its central boundary untested. This is not a Springer degree or a generic-target calculation.
No counterexample or uniform theorem is obtained. The active note and
[search audit](adjoint-nilpotent-search-audit.json) record the exact scope;
no new result ID or exceptional census is added for this bounded search.
The boundary continuation rules out six entire source curves over the
generic two-dimensional target by exact dimension bounds. At that stage
only two exclusions had independent original-ideal membership replays;
the later continuation below completes all six. A tracked basis proves a finite free presentation
on a certified source open, leaving ten additional denominator factors
as possible nilpotent supports. These are certificate factors, not a
classification of singular fibers. The candidate and general conjecture
remain unresolved; flatness on the larger target-allowed source open is
the proposed structural next target. Details and limits are in the active
note, without a new uniform-theorem entry.
The flatness attempt finds genuine non-finiteness at allowed central
source points: exact critical-fiber lengths drop from generic 38 to 37,
independently corroborated modulo good primes. This rules out a finite
rank-38 extension there, but does NOT disprove flatness. Standard local
complete-intersection arguments prove flatness and reducedness of the
total scheme above the checked zero-dimensional fibers. No proof that
all allowed fibers are zero dimensional was obtained. A second tracked
presentation leaves three shared curves and a finite intersection set;
those loci remain in the problem. The candidate's generic-target
reducedness and the uniform conjecture are still open. The exact
non-finiteness argument and the incomplete proof gate are recorded in
the active note; no new uniform-theorem entry is added.
The subsequent Schur-pencil argument resolves that zero-dimensionality
gap on the ENTIRE allowed central open. Its highest form and constant
leading coefficients make every plane-pencil member squarefree. A
compact centered-block identity and two uniform quartics exclude all
vertical critical curves, including every exceptional parameter and
intersection. Sage and an independent characteristic-zero SymPy audit
verify the full-potential identities. Thus the relative algebra there
is flat, reduced, and pure two-dimensional by standard algebra. The
prior boundary exclusions make the generic-target algebra finite etale
or zero, proving generic regular-source smoothness for this candidate.
The older six boundary certificates now also have a complete independent
audit: 60 original-ideal memberships on four boundaries and two full-potential
involutions preserving the actual gradient schemes. The source-open proof
is independently checked in full. This closes that audit gap.
The candidate's generic-target degree and nonemptiness, and the uniform
all-simple conjecture, remain open. This closes the authorized test using
a structural argument; it does not restart the exceptional census.
E7 completion is paused; another finite coverage increase is not the goal.
GEO-76 now identifies the root subsystem behind every cubic interaction:
D_(m+3) for A1,A1,A_m, or E_(m+4) for A1,A2,A_m with 2<=m<=4.
This follows uniformly from the root norm budget and standard Dynkin theory;
it does not separate overlapping interactions in the full adjoint character.
GEO-77 excludes a dominant singular-incidence image wherever the actual
relative critical fiber is smooth, including positive excess. The remaining
adjoint-specific obstruction is the image of points singular in BOTH schemes.
Two exact engines check the root and control identities. Neither result
settles the main conjecture, adds Levi coverage, or establishes novelty.
The direct differential route now has a general limitation: the whole
algebra of Weyl-invariant flat constant-coefficient logarithmic operators
acts scalarly on the ambient root orbit, so none of its joint eigenvalue
equations distinguish the adjoint character from the altered-multiplicity
control. This does not concern radial group Casimirs or replace actual
ambient Weyl invariance. The singular-image bound remains unproved.
The overlap continuation proves GEO-78, a normal-form singular-image
bound for f=(1-sum u_i v_i)(x^2-delta)+Q with delta not identically zero.
It explains the correct linear coefficient in the existing E6 control
through an omitted-root reflection. No general adjoint normal-form
reduction has been proved. Rank-two directional overlap identities are
syzygies; actual SL4 overlap cancellation disproves separate-subsystem
criticality. The uniform conjecture and coverage remain unchanged.
BASE-08 now supplies the classical full radial Casimir equation and
its Schur transport; the altered E6 control fails this stronger identity.
LIMIT-15 rules out determinant-only scalar reconstruction for the
existing E8 block by an exact nonzero differential wedge and a genuine
Schur pole. Neither result controls the remaining singular target image.
The precise gap is the additional term in the differentiated incidence
identity (84); no vanishing or nonzero target annihilator is established.
LIMIT-16 now shows this gap is substantive: an abstract cubic potential
satisfies the radial equation with a logarithmic-gradient coefficient,
yet its singular-block embedded component dominates the target. The
exact equations without H inversion and the root formula for b are
recorded in the active note. This is a limitation of the proposed
criterion, not an adjoint counterexample. The full compatibility of
character and discriminant from the same root system is the missing
input; scalar-radial-only arguments are stopped.
The subsequent full-character/discriminant attempt proves the uniform
Jacobian-square formula from Steinberg's theorem; it gives etale
ambient character coordinates, not smoothness of the critical scheme.
LIMIT-17 rules out propagating criticality to higher Adams characters
even for the actual SL3 adjoint model over the generic central parameter.
The root polynomial and its Newton identities remain valid, but cannot
be imposed as extra critical equations. Actual generic-target reducedness
and the full singular-image bound remain unproved in general.
GEO-79 now gives an explicit all-Levi, all-rank type A nilradical theorem:
on the finite central cover N^2=0 and every central target coordinate
annihilates N. Only partitions (2,...,2) have nonzero relative-incidence
nilradical; their generic nonzero target fibers are empty. This uses
the full adjoint two-trace factorization and exact ideal decompositions,
not a reduction of the scheme or a generic-source localization. The
original SL4 incidence is genuinely nonreduced, excluding global
radicality as a shortcut. Type A generic smoothness was already proved
by the quadratic theorem; no new coverage or novelty is claimed. The
remaining exceptional target-annihilator problem is still unresolved.
The next attempt produces LIMIT-18 rather than an annihilator: the full
E6 root-discriminant radial field fails to preserve the critical ideal
on a target-dominating regular-semisimple branch, and no nonzero target
multiple repairs that failure. Native symbolic and independent ambient
root calculations agree. Central norms supply no replacement without
an already established module annihilator and nonzero norm; the existing
positive-excess and altered-character controls expose those gaps. The
exceptional generic-target reducedness claim remains unproved. There is
no new positive theorem or coverage increase in this attempt.
The 26 October direct generator-relation approach gives GEO-80: an exact
intersection, entire nilradical and colon formula for every aligned
quadratic coupling with delta!=0. Its target annihilator is the explicit
elimination ideal (delta/rad(delta),c-DQ) intersect C[c], retaining
repeated-factor multiplicities. The full E6 aligned adjoint restriction
has a nonzero square-zero nilradical annihilated by its central target
coordinate. Original Laurent gradient ideals and exact membership
identities pass independent checks. Generic smoothness for this family
was already proved in GEO-78; this adds the direct module/certificate
description, with no new coverage or novelty claim. No comparable whole
ideal decomposition for the remaining exceptional couplings is proved.
The [research proposal and progress inventory](../articles/research-program-proposal/README.md)
records the broader program in four core aims and extension track E, with
proof routes and milestone gates. Its earlier priority was the local arithmetic
of integral images, followed by effective generic degrees and regularity
criteria; those tracks remain background to the current fiber investigation.
The [classical expository paper](../articles/classical-equivariant-exposition/README.md)
introduces the Bruhat and ring presentations, states the integral A-D
results and explains the equivariant/K-theoretic image program.
Track E adds equivariant, K-theoretic, formal-group-law, quantum, affine and
Kac–Moody projects. The first local-image benchmark and an equivariant
specialization counterexample are now recorded in SRC-08, IMG-10/11 and
LIMIT-06. The [other-theories exploration](OTHER_THEORIES_PROGRAM.md) now
adds finite oriented/K comparisons, a quantum projective benchmark,
affine type A arithmetic and an equivariant K/Cayley determinant formula.
The original exploration consists of proof notes and research prototypes.
The [classical equivariant API](CLASSICAL_EQUIVARIANT.md) now implements
type A input maps and the symplectic projective integral cokernel;
its exact source and classification limits are explicit.
The preceding focus was the classical A-D equivariant program:
defining/vector representations first, integral source images and higher
Fitting ideals, starting from the type A baseline and symplectic
projective model before B/D quadrics and isotropic Grassmannians. The
[current sequence](OTHER_THEORIES_PROGRAM.md#current-focus-equivariant-images-in-the-classical-a-d-families)
retains the Spin/SO lattice distinction; it adds no completed theorem.
The Spin parity classification is shelved at the user's request. The expanded
ledger has 190 entries, including 22 open questions. The proposal itself
adds no theorem; subsequent progress is tracked here and in its README.

The current focus is the geometry and representation-dependent degrees
of generalized Cayley maps. The Smith direction is paused. The preceding
regularity work has the following scope and progress.
GEO-06 completes the exterior-power SL_n family, and GEO-07 now completes
all nontrivial irreducible SL_n highest weights by a positive-character
argument. GEO-08 excludes every fundamental Sp_(2n) representation;
GEO-09 now excludes every irreducible at n>=2 with a universal central--Weyl
witness and an independent branching proof. It also covers reducible
representations of one central parity. GEO-10 extends that obstruction to
all irreducible Spin_(2n+1) highest weights at n>=2, including spinorial
ones, and every nontrivial SO_(2n+1) representation. GEO-11 now resolves
arbitrary central mixtures: Sp torus-positive characters are exactly
A det(1+g)^m+B, but fail at regular nonsemisimple inputs; type B at n>=3
has no torus-positive representation. Thus neither group has a nontrivial
globally regularity-preserving representation at n>=2, including Spin5=Sp4.
GEO-12 determines the sharp invariant principal localization for the
symplectic determinant family: det(1+g) alone gives harmonic separation,
while the full Jacobian has an additional trace factor. Sufficiency is
a corollary of known Kostant separation and classical Cayley coordinates.
GEO-13 now closes type D, every exceptional type and arbitrary type A
sums, completing the table for every connected complex simple group
and actual finite-dimensional rational representation. It uses a uniform
primitive-root obstruction, with A1/C exceptions handled separately.
OPEN-12 now concerns extensions outside this completed classification
and minimal localization for other maps; external review and priority
remain unverified. A further GEO-12 audit confirms the exact good locus
and minimal invariant principal localization. GEO-14 now proves the
all-rank polynomial-determinant degree law 2n deg(F), its scalar fiber
equation, surjectivity and finite flatness over invertible targets.
GEO-15 now extends KM's Spin calculation to every actual polynomial
spin character F(chi_S): degree 2 floor(N/2) deg(F), an explicit
finite-flat presentation over an open target, and SO descent exactly
for even F, with half the degree. Mixtures can nevertheless collapse
additional character levels over zero. GEO-16 determines the full map's
maximal finite target locus, gives a global Jacobian, and separates
criticality, non-finiteness and regularity. It also exhibits a spurious
Spin_4 branch factor from an invalid extension of the scalar model.
GEO-17 moves to individual half-spin representations: a Pfaffian-cofactor
term replaces scalar rescaling, and the entire zero fiber in the Cayley
chart is classified. GEO-18 now completes the underlying global zero
fiber, including nonsemisimple points, by a four-eigenvector condition
at each sign. The all-rank sharp dimension is r(2r-1)-12 for r>=4,
so the Spin_10 dimension is exactly 33. GEO-19 now proves generic degree
148 for each Spin_10 half-spin map: normalized weight-polytope volume
208 minus sixty simple toric boundary intersections. Independent exact
fibers in two coordinate models corroborate the characteristic-zero
proof. GEO-20 now supplies the all-rank half-spin formula
2^(r-1)(r^2-3r-2)+4r, with Spin_12 degree 536. A deformation counts
all facet strata and excludes deeper-face escapes at a general target;
four reduced original Spin_12 fibers in two models corroborate it.
The current target is transfer beyond Spin. GEO-21 separates general
toric degree criteria from special product-character hypotheses,
independently rechecks the existing E6 minimal degree 1080, and proves
by exact generic examples that normal layers can change boundary
corrections even when facet characters agree. GEO-22 now reproduces
the existing E6 adjoint correction 1890 by deformation: stationary
middle layers preserve the facet count, and a two-normal unit combination
excludes crossings. Its exact hypotheses are stated separately. GEO-23 now
proves F4 minimal degree 96 with no boundary correction and independently
checks four reduced fibers in two models. An odd-crosspolytope criterion
unifies this with E6 minimal; the no-boundary criterion also gives finite
flat torus maps. The F4 quotient is finite flat, while an explicit
16-dimensional conjugacy class in the zero fiber excludes finiteness of
the full group map. GEO-24 completes the F4 minimal/adjoint multiplicity
family: degree 96 for b=0, and for b>0 degree 240 at a=b, 336 at a=5b,
384 otherwise. The two exceptional ratios have height-two Morse boundary
corrections 144 and 48. Twenty reduced original fibers in two models
corroborate the written proof. GEO-25 now extends the mixture calculation
to arbitrary rank in B and C. For SO_(2n+1), the degree with b>0 is
2^n(2^n-n), minus 2n binomial(n-1,k) at a/b=4k-2n+1. For Sp_(2n),
every b>0 gives degree 4^n with no correction. Defining-only degrees
are 2^n. Spin pullback doubles the B degree, and pure adjoint descent
to PSp halves the C degree. Independent original fibers and lattice
checks corroborate the written all-rank proof. Explicit curves collapse
to zero at every exceptional B ratio, proving non-finiteness there. Next is the non-finite
target locus at the exceptional B ratios, using the explicit
trace-coordinate equations to distinguish escaping branches from
fixed compactification base points.
GEO-26 implements defining SL3/Sp4 Borel coordinates and classifies all
fixed-t unipotent fibers. Sp4 has two collapse divisors; at their crossings
mixed terms distinguish rank three from rank two and the image is not
closed. GEO-27 now reconstructs these triangular maps from torus data and
root commutators, with a uniform proof and independent checks for other
representations. GEO-28 supplies automatic finite-type root-data adapters
and general character integration, including exact evaluation on root
hypertori by a proved finite-jet bound. Tests extend through dense E8
adjoint coordinates. GEO-29 now proves a general centralizer formula for
the vertical rank and completes the G2 minimal/adjoint rank rules. Full
symbolic 7- and 14-dimensional trace checks agree. Mixed terms can recover
rank on root hypertori; away from them the rank is constant on tU.
The [2026-10-23 assessment](CAYLEY_FIBER_ASSESSMENT.md) now pauses further
rank tables and the proposed F4 rank API. KM 4.12 already defines the
translated centralizer map; known nilpotent-map theory handles much of
the proposed extension. The uniform fiber reduction and type A power-map
normal form are explanatory deductions. LIMIT-13 disproves a universal
affine-fiber hope. GEO-30 now supplies a uniform exterior-mixture
classification and realizes every matrix-power order in even dimension,
as well as the zero map using a tensor square. The higher-index bridge
uses established character theory. GEO-31 now realizes every type A
nilpotent polynomial map, up to scalar, in the fixed irreducible
middle-exterior family by varying a noncentral semisimple point.
GEO-32 now identifies a full-fiber component: for even block size m it is the
collapsed unipotent variety and is generically reduced; for odd m it
is a larger target-centralizer sweep with multiplicity two. Its local
structure at nonregular unipotent points remains open here.
GEO-33 extends realization to genuine type C centralizers: the primitive
middle-exterior representation of Sp_(4m) realizes every odd nilpotent
polynomial on sp_(2m), up to scalar, by varying the semisimple point.
The zero case gives a 2m^2-dimensional collapsed unipotent variety.
GEO-34 now proves that its target-centralizer sweep is a full-fiber
component with generic multiplicity one in every rank. The mixed
character pairing is unimodular, so all transverse parameters disappear
at regular-unipotent points. The Sp_4 singular point nevertheless has an
embedded nilpotent thickening. OPEN-21 retains the specific conjecture
about reduced branches, but it is no longer the main research target.
GEO-35 gives a general logarithm-corrected character potential: at smooth
quotient points its Jacobian algebra controls components and multiplicities.
A linear-in-invariants elimination criterion explains both the A and C
families. At singular points the exact object is the critical scheme of
the pulled-back potential, not the pullback of its critical scheme.
GEO-36 now applies this to simple groups: fundamental zero fibers have no
regular points in every type, and Levi branching gives all-rank classical
target bounds. GEO-37 classifies components meeting the regular locus for
exterior^k of SL_(2k) over every S(GL_k x product GL_(r_j)) target stratum:
2 M simple components, or M double components on 1+I^2 lambda^2=0,
where sum r_j=k and M=k!/(product r_j!).
GEO-38 now settles the symplectic analogue for every Sp_(4m) primitive
middle-exterior target with a 2m-dimensional kernel: the signed assignment
count is 2^m m!/(product r_j!), with multiplicity one throughout. GEO-39
proves the stronger all-rank kernel bound 2 floor(n/2) for Sp_(2n)'s last
fundamental representation and gives an exact one-variable reduction at
the odd-rank boundary with distinct nonzero target pairs. The remaining
general gate, OPEN-22, is to classify residual critical schemes from Levi
branching. GEO-40 now refutes the proposed generic isolated-critical-point
assertion for fundamental representations: the spin module of Spin_(2n+1)
has smooth regular fibers of dimension n(2n-3) over every nonzero rank-two
semisimple vector target, with excess n-2. This is not a failure of generic
reducedness. GEO-41 now proves a type-independent generic-smoothness theorem
under jointly affine Levi branching, with excess ell-codim(Z). Singular
coefficient points cannot reach generic central targets. GEO-42 applies
it uniformly to exterior SL_N single-repeated-block strata and last-fundamental
Sp_(2n) strata with arbitrary permitted zero block and distinct nonzero
pairs. This proves generic reducedness there, including odd symplectic
boundary strata, without counting components or establishing nonemptiness
in every admissible case. GEO-43/44 now classify affine branching for every
fundamental representation and proper standard Levi: written all-rank
classical formulas, and a complete exceptional certificate proof covering
3,373 pairs (133 affine). Norm bounds prove all positive exceptional cases;
extremal weights obstruct all negative ones. A Sage-free auditor checks the
entire exceptional classification. GEO-45 now proves generic smoothness
for every quadratic branching, including changing matrix rank. GEO-46
classifies generic regular-fiber nonemptiness and dimensions for SL_N
adjoint in every rank. GEO-47 transfers the theorem to classical adjoint
Levis, with precise cubic exceptions in B and D. GEO-48 now closes those
exceptions by square substitution and a quartic spectral exclusion;
GEO-49 completes the all-rank classical adjoint generic nonemptiness
and dimension classification. Nonempty generic regular fibers have
dimension dim K-rank G. In B/C/D the exact criterion is GL blocks at
most four and residual rank at most two/one/three (D_n with n>=4).
The positive direction is proved by a uniform deformation, including
mixed block sizes, not a rank table. GEO-50 adds a uniform inherited-root-norm
obstruction for Levi factors. GEO-51 proves that the exceptional adjoint
extension must allow excess: the E6/A5 contact stratum has smooth regular
fibers of dimension 32, two above the classical baseline, for every
nonzero central target. A scheme transfer explains this and the empty
F4/C3, E7/D6 and E8/E7 contact strata; G2/A1 is handled by its relative
critical curve. GEO-52/53 now give a charge-sensitive degree criterion and restrict the
remaining simply laced adjoint obstruction to cubic couplings involving
A1 and at least two other A-factors. Both E6 minimal representations have
smooth or empty generic regular fibers for every Levi. GEO-54 supplies
an exact suspension transfer and the E6/A2+A1+A2 two-orbit result, each
orbit of dimension 14. GEO-55/56 now close the two remaining original
cubic mechanism tests by product transfer and a Fricke boundary argument:
the specified E6 A1^2+A2 and A1^3 refinements have nonempty smooth generic
regular fibers of dimensions 10 and 6. GEO-57 now supplies an arbitrary-size
spectral criterion for bipartite cubic couplings, including the excess
2d-1 of a contributing semisimple eigenvalue block. Its noncollision and
boundary hypotheses are substantive: LIMIT-14 shows that support alone
does not suffice. GEO-58 now proves that the original-coordinate adjoint
pencil class contains only the E6 omission of node 4. GEO-59 instead uses
the forced linear character terms: multiplier elimination proves the E7
A1+A2+A3 theorem, with two generic regular K-orbits of dimension 20.
GEO-60 supplies a simultaneous unit-matrix elimination theorem and a
unique-matching branching criterion; GEO-61 supplies a general polynomial
residual quotient formula. GEO-62 completes the E8 node-4 omission:
six generic regular K-orbits of dimension 28, with exactly ten exceptional
nonzero central targets and an explicit double-point scheme at each.
GEO-63/64 now give a uniform factor-to-quartic reduction and a complete
first-step original-coordinate classification of the 136 cubic E6/E7/E8
standard Levis, with at most four residual affine variables. GEO-65 uses
explicit Weyl transfers and the existing seed proofs to complete generic
regular-fiber smoothness or emptiness for every proper E6 Levi.
GEO-66 groups the 32 E7 cubic embeddings into seven Weyl families, all
represented inside the node-4 maximal Levi. GEO-67 gives a general
nonunit-multiplier criterion with controlled boundary, and GEO-68 applies
it to A3+A1+A1: nonempty smooth generic regular fibers of dimension 16.
At that stage E7 coverage was 99 of 127 proper standard Levis, with 28 cubic
embeddings in five Weyl families unresolved. Refinement alone does not
transfer generic smoothness from a larger Levi.
GEO-69/70 further prove a symmetric-pencil rank-stratum criterion and the
complete A1^4 family, with nonempty smooth generic regular fibers of
dimension 8. At that stage the E7 count was 101 of 127, with 26 cubic
embeddings in four families remaining. PART-07 isolates the A2+A1^3 companion's exact
quartic reduction and pending six-polynomial membership certificate.
The 24 October review leaves these counts unchanged. Its standard
bad-image criterion and literature audit distinguish established geometry
from the unproved all-simple-adjoint conjecture. The companion certificate
is a secondary task. GEO-71/72 meet the review's next structural milestone:
a binary critical-equation criterion with verified content, separability,
boundary and trace-ramification hypotheses covers the cubic A1^3 and
A2+A1^2 Weyl families. Their 22 embeddings have nonempty smooth generic
regular-source fibers of dimensions 6 and 10 respectively. E7 coverage is
now 123/127, leaving A2^2+A1 (three embeddings) and A2+A1^3 (one).
General recursive elimination and arbitrary coordinate changes remain
open, as do E7/E8 all-Levi smoothness. Other exceptional embeddings,
representations, whole fibers and special-target strata remain separate.
Published tensor scaling already explains unbounded multiplicities for
reducible families. Novelty remains unverified.
Full-group inverse presentations remain a later goal toward branch and
non-finite target equations.
Boundary scheme structure and maximal finite target loci remain open
here. The user has restricted
this phase to generalized Cayley maps; alternative
global harmonic complements are background, not active research targets.

## Status and maintenance

| Status | Meaning |
| --- | --- |
| Published input | An established result used by the program; the linked note identifies its source. |
| Repository theorem | A written deduction with the proof/audit recorded here, under its stated hypotheses. This does not mean external review, formal verification or established novelty. |
| Exact finite result | A completed exact calculation or identity for the specified groups, representations, spaces and degrees. Exhausting one space does not establish an arbitrary-rank theorem. |
| Partial or conditional | A proved part, a conditional implication, or limited evidence; the missing step is identified. |
| Counterexample | A verified obstruction to the specified stronger statement. |
| Implemented method | A computational capability with an explanation and verification; not automatically a new mathematical theorem. |
| Open question | A question to investigate. It is not a conjecture unless an explicit proposed statement is supplied. |

Keep the identifiers below stable. When a question is resolved, retain the
question and link it to the result that resolves it. Every substantial change
should record its scope, proof or counterexample, computational evidence and
literature status. Do not promote examples to a theorem or an unlocated citation
to a novelty claim. A proposed new calculation should name the general question
it tests. Add further entries as the program develops.

## Maps and integral objects

For simply connected simple complex G, write T for a maximal torus,
P=X(T) for the weight lattice, Q for the root lattice, and W for the Weyl
group. A standard Levi L has Weyl group W_L and parabolic P_L. Let
S_Q=Sym_Q(P tensor Q). The normalized trace Springer morphism theta_rho
has differential equal to the identity at 1. Its torus restriction gives
an injective pullback theta_rho^*:S_Q -> Q[P].

The full integral torus source, linear lattice and Levi source are

\[
\mathcal C_\rho=\{f\in S_{\mathbb Q}:\theta_\rho^*f\in\mathbb Z[P]\},
\qquad \Lambda_\rho=(\mathcal C_\rho)_1,
\qquad \mathcal A_{\rho,L}=\mathcal C_\rho^{W_L}.
\]

The polynomial-character map in the Kumar papers is the composite
beta^{P_L} after (theta_rho^*)^{-1}, where that inverse is defined on the
image of the injective pullback. It is not a birational inverse of theta_rho.
The Borel image in polynomial coordinates is
J_{rho,L}=beta^{P_L}(A_{rho,L}). Integrality in cohomology must be justified
before treating this image as an integer lattice. A chosen normalized
generator algebra need not equal the full character source A_{rho,L}.

The source grading is on the polynomial side, not Laurent total degree.
Polynomial degree d means cohomology H^(2d). For an integral image I_d,
its nonzero Smith factors describe Sat(I_d)/I_d, where
Sat(I_d)=(I_d tensor Q) intersect H^(2d)(G/P_L;Z). This is an index in the
selected rational image, and becomes an index in all cohomology only if
that rational image has full rank.

## Published foundations and the earlier papers

| ID | Statement | Status and relationship to this program | Reference |
| --- | --- | --- | --- |
| BASE-01 | Rational Borel presentations, BGG divided differences, Schubert bases and parabolic pullbacks. | Published input. These supply the ambient rings and evaluation methods. | [Framework](MATHEMATICS.md) |
| BASE-02 | Trace projection and Rogers's weight-moment formula explicitly determine theta_rho on T. | Published input. The general coordinate formula is from Rogers's paper, not a new result of these extensions. | [Formula and attribution](SPRINGER_GEOMETRY.md) |
| BASE-03 | Polynomial characters transported by inverse Springer pullback map to flag cohomology. | Published input from Kumar Part I; Parts II/III supply the classical and exceptional generator calculations used here. | [Connection to the papers](MATHEMATICS.md), [articles](../articles/README.md) |
| BASE-04 | The generalized Cayley map has the same generic degree as its map T/W -> t/W; its full differential determinant enters harmonic localization. | Published input from Kostant--Michor. Our explicit coordinates and determinant factors make these constructions calculable. | [Geometry and published locators](SPRINGER_GEOMETRY.md) |
| BASE-05 | Integral theta/eta Schubert calculus, quaternionic flag descriptions and integral Leray--Hirsch. | Published inputs to the Smith and joint-image arguments; the ambient theories are not new results here. | [Source audit](PROOF_STATUS.md), [joint-image audit](TYPE_C_JOINT_AUDIT.md) |
| BASE-06 | K-theoretic characteristic maps, oriented flag presentations, primitive K-classes, quantum rings, loop-space Hopf models and Peterson correspondences. | Published inputs to the other-theories exploration. The ambient frameworks and the K-theoretic Peterson theorem are already established; this project specifies representation-dependent images within them. | [Sources and status](OTHER_THEORIES_PROGRAM.md), [primitive character data](OTHER_THEORIES_COTANGENT.md) |
| BASE-07 | Generic fibers of a finite-type complex scheme X -> A^s are smooth, allowing emptiness, if and only if the image of the nonsmooth locus of X has nondense closure. | Standard consequence of characteristic-zero generic smoothness, generic flatness and flat-plus-smooth-fibers. Applied to X=V(partial_x chi) and mu=D_z chi, this isolates the representation-dependent task. It does not prove the all-simple-adjoint conjecture, nonemptiness or zero excess. | [Proof and sources](CAYLEY_FIBER_REVIEW.md#2-a-uniform-criterion-and-which-part-is-already-standard), [exact controls](cayley-fiber-review-audit.json) |
| BASE-08 | The adjoint character satisfies V(Phi)=2h^vee Phi-Psi for the radial Casimir drift V and the root-length-weighted root sum Psi. In simply laced type this is V(Phi)=2(h^vee-1)Phi+2 rank(G). | Classical Weyl-character/Casimir input, attributed to Samelson Section 3.7. Descent to the localized Levi quotient and transport to the Schur scalar are elementary written corollaries; the internal Levi discriminant remains. The equation excludes the altered E6 control but does not imply the remaining singular-image bound. Independent coefficientwise root-string and Sage rational-evaluation checks, with separate Schur linear solves. No new representation-theoretic theorem or novelty claim. | [Identity, derivation and exact gap](UNIFORM_ADJOINT_PROOF_TARGET.md#the-identity-supplied-by-the-full-root-character), [native audit](adjoint-radial-schur-audit.json), [Sage verification](adjoint-radial-schur-verification.json) |

## General source and representation results

The two broadest source results are

\[
\mathcal C_\rho=\operatorname{Sym}_{\mathbb Z}(\Lambda_\rho),
\qquad
\Lambda_\lambda=I_\lambda(Q+\mathbb Z\lambda)^*
\quad\text{for irreducible }V(\lambda),
\]

where the dual is for the invariant inner product with long roots of
squared length two, and I_lambda is the trace index with I_ad=2h^vee.
The multiplicity-weighted lattice is D_lambda=sum_mu Z(m_mu mu), using
the weights mu and their multiplicities m_mu in V(lambda).

| ID | Statement | Scope and status | Proof or evidence |
| --- | --- | --- | --- |
| SRC-01 | The full integral torus source is generated in degree one: C_rho=Sym_Z(Lambda_rho). | Repository theorem for the normalized trace construction on simply connected simple complex groups, with faithful differential, including direct sums and inhomogeneous polynomials. | [Theorem](TRACE_SOURCE_THEOREM.md), [audit](TRACE_SOURCE_AUDIT.md) |
| SRC-02 | For every nontrivial irreducible, the multiplicity-weighted moment lattice is D_lambda=Q+Z lambda and Lambda_lambda=I_lambda(Q+Z lambda)^*. | Repository theorem in every finite simple type. The exceptional classification is a corollary, including E8; explicit weights are unnecessary for the lattice formula. | [Classification](IRREDUCIBLE_CHARACTER_LATTICES.md), [audit](IRREDUCIBLE_LATTICE_AUDIT.md) |
| SRC-03 | The literal integral Levi source is Sym_Z(Lambda_rho)^(W_L). | Corollary of SRC-01 and equivariance for every standard Levi in its scope. This invariant ring need not be generated by linear invariants. SRC-08 now proves integrality of its Borel image in this scope. | [Source theorem and scope](TRACE_SOURCE_AUDIT.md), [integrality proof](LOCAL_IMAGE_BOUND.md) |
| SRC-04 | A coprime lattice-exponent/scaling comparison gives degreewise source and Borel-image sums and intersections. | Repository lattice lemma for certified sources Sym_Z(a Lambda), Sym_Z(ac Lambda'), Lambda subset Lambda', with c coprime to the exponent of Lambda'/Lambda. | [General lemma and E7 application](E7_REPRESENTATION_COMPARISON.md), [E6 application](E6_REPRESENTATION_COMPARISON.md) |
| SRC-05 | Repeating the same representation leaves the normalized Springer map and its full source unchanged. | General consequence of multiplying both trace matrix and trace moment by the same integer. It explains the reducible counterexample LIMIT-03. | [Direct-sum limitation](IRREDUCIBLE_CHARACTER_LATTICES.md) |
| SRC-06 | The specified literal defining/vector SO/Sp form scales each degree-d normalized image lattice by 2^d. | Repository normalization deduction for the character lattices specified in the audit. It does not apply automatically to Spin or other representations. | [Normalization proof](INTEGRAL_LITERATURE.md) |
| SRC-07 | Minimal/adjoint sources admit all-Levi comparison formulas in E6 and E7; F4 admits uniform 3^d image scaling. | Repository theorems for these representation pairs, in every degree. The E6/E7 formulas illustrate SRC-04, rather than classifying every pair. | [F4](F4_REPRESENTATION_COMPARISON.md), [E6](E6_REPRESENTATION_COMPARISON.md), [E7](E7_REPRESENTATION_COMPARISON.md) |
| SRC-08 | Lambda_rho is contained in the actual character lattice X, and the full literal Levi source has integral Borel image. | Uniform repository deduction in SRC-01's normalized simply connected simple complex scope: differentiate an integral Laurent pullback at 1, then use primitive Schubert pullback. Not a statement about arbitrary rationally normalized selected generators. | [Proof](LOCAL_IMAGE_BOUND.md), [audit](LOCAL_IMAGE_AUDIT.md) |
| SRC-09 | Complete two-local full root invariant sources for the D5+A1 and D4+A1 E7 Levis, with 25 and 18 generators. | A general leading-monoid Hilbert criterion supplies the proof: explicit reductions of integral invariant products give a monomial Hilbert lower bound equal to the rational invariant upper bound, then saturation and degreewise Nakayama prove generation in all degrees. The monoid holes are retained by finite residue ideals, verified by nonnegative witnesses, closure and an independent Hilbert recursion. D5+A1 uses 25 leading witnesses through degree 32 and 43 residue-module minima; D4+A1 uses 18 witnesses through 16 and 21 minima. The additional degree-23 D5+A1 generator is independently proved necessary in the source and redundant after Borel. These are complete source theorems over Z_(2), not conclusions from a generator cutoff. The strategy uses standard commutative algebra; literature priority for these presentations is not established. | [General criterion and exact sources](E7_LOCAL_SOURCES.md), [D5+A1 audit](experiments/e7-d5a1-initial-source-audit.json), [D4+A1 audit](experiments/e7-d4a1-initial-source-audit.json) |
| SRC-10 | The pair (Lambda_rho,tau_rho) determines the embedded literal K-image, where tau_rho is the reduced character divided by trace index in m_G/m_G^2. | A chain-rule deduction for every finite simply connected simple G and P. This is sufficient comparison data, not an injective classification of image subrings. The primitive K-class and differentiated tensor recursion are published Hodgkin/Davis data. Tensor powers preserve normalized tau but can change the source lattice and actual Springer morphism. | [Proof and operations](OTHER_THEORIES_COTANGENT.md), [finite comparison](OTHER_THEORIES_FINITE.md), [prototype](experiments/other-theories-cotangent-pilot.json) |
| SRC-11 | A diagram-stable representation has a Springer morphism compatible with restriction to its connected fixed subgroup; its full integral source can enlarge there. | Trace-orthogonal projection proves the uniform compatibility. Exact source defects for SL_(2r)/Sp_(2r), E6/F4 and Spin8/G2 are Z/2, (Z/2)^2 and Z/3 in the specified representation sums. The first family holds for all r>=2; the exceptional rows use exact moment and restriction lattices. Folding itself is classical; no universal defect classification or affine trace map follows. | [Proof and hypotheses](OTHER_THEORIES_FOLDING.md), [exact check](experiments/other-theories-folding-pilot.json) |

## General integral-image results and classical families

The orthogonal single-tail results use exactly q_i=e_i(x_tail^2), with
p=product(x_tail) and p^2=q_k in D. Type B has a,k>=1; the main type D
theorems have a>=1,k>=2. Changes of integral source are explicit, not implicit.

| ID | Statement | Scope and status | Proof or evidence |
| --- | --- | --- | --- |
| IMG-01 | Combinatorial generator formulas and stable specialization arguments work in types A/C/D. | Earlier repository alternative proofs/refinements of published main results. Includes the completed dissertation argument, type A sign convention and type D Euler class; not a claim that Parts II/III lacked proofs. | [Classical proof note and comparison](../articles/combinatorial-proofs/README.md) |
| IMG-02 | The normalized type C tail comparison supplies a primitive integral Schur lattice. | Established integral geometry applied in the repository proofs. This supplies the primitive reference lattice needed to interpret B row weights. | [Orthogonal structure](ORTHOGONAL_SMITH.md), [B filtration](TYPE_B_FILTRATION.md) |
| IMG-03 | Every nonzero normalized type B Smith factor and its multiplicity has a closed positive partition/Gaussian formula. | Repository theorem for all ranks and allowed blocks, including primitivity of every required prefix. The finite tables are corroboration. | [General proof](TYPE_B_GENERAL_SMITH.md), [formula](TYPE_B_CLOSED_CONJECTURE.md), [audit](TYPE_B_GENERAL_AUDIT.md) |
| IMG-04 | Every type D square-sector Smith factor agrees with the corresponding type B factor. | Repository theorem for all allowed blocks and degrees. Earlier two-row and three-row arguments remain independent special-case proofs. | [General comparison](TYPE_D_SQUARE_THEOREM.md), [two-row proof](TYPE_D_TWO_ROW_SMITH.md) |
| IMG-05 | The full normalized type D formula follows from square/Euler sectors and unit-level gluing; there is no further positive-level gluing. | Repository theorem for all allowed blocks, with the even-tail step included. | [General theorem](TYPE_D_EVEN_GLUING_THEOREM.md), [audit](TYPE_D_EVEN_GLUING_AUDIT.md) |
| IMG-06 | Stable primitivity, explicit sufficient degree ranges, block duality and exponent bounds hold for the specified B/D images. | Uniform repository deductions. These concern the selected image, not surjectivity onto all cohomology. | [Overview and bounds](ORTHOGONAL_SMITH.md), [D exponent bound](TYPE_D_FULL_EXPONENT_BOUND.md) |
| IMG-07 | Type B Smith prefixes have an integral incidence/defect interpretation for a square-zero operator. | Repository theorem linking Schur-product rows, primitive prefixes and defect-stratum ranks. Classical Birkhoff/Hall/profile-counting polynomials are published inputs, not new enumerative polynomials. | [Defect comparison](TYPE_B_DEFECT_COMPARISON.md), [integral completion](TYPE_B_GENERAL_SMITH.md) |
| IMG-08 | On normalized type C two-step flags, the joint image is saturated, the separate-image sum is primitive, and the separate intersection is Z. | Repository corollary of classical integral geometry for every a,b,k>=1 and every degree. Integral kernels and graded ranks are also established. | [Theorem](TYPE_C_JOINT_PRIMITIVITY.md), [audit](TYPE_C_JOINT_AUDIT.md) |
| IMG-09 | On normalized B/D two-step flags, the separate-image sum is primitive inside the joint image, the intersection is Z, and ambient torsion is 2-primary. | Repository theorem for a,b>=1, k>=1 in B and k>=2 in D. Ambient joint saturation is false in general; complete ambient multiplicities remain OPEN-07. | [Orthogonal joint theorem](ORTHOGONAL_JOINT_IMAGES.md) |
| IMG-10 | Every full-source degree-d Borel-image cokernel is killed by t_G e_rho^d, where e_rho=exp(X/Lambda_rho); good primes also recover the full equivariant image. | Explicit corollary of classical torsion-index/BGG machinery and the source inclusion, without a Levi Weyl-order factor. Equivariant triangular induction proves good-prime surjectivity; each graded specialization kernel is finite with primes dividing t_G e_rho. This is not a sharp bad-prime Smith/kernel classification. | [Proof and attribution](LOCAL_IMAGE_BOUND.md), [audit](LOCAL_IMAGE_AUDIT.md) |
| IMG-11 | For defining SL_n on SL_n/P_1=P^(n-1), the full literal degree-d image is (n/gcd(n,d)) Z h^d for 0<=d<n. | Written all-n projective-family deduction: Lambda=Q, Levi invariants are elementary root differences, their images are binomial(n,j) h^j, and a valuation argument computes the monomial gcd. This root-characteristic formulation needs further literature comparison; no novelty claim. | [Family and proof](LOCAL_IMAGE_BOUND.md), [independent checks](experiments/local-image-independent.json) |
| IMG-12 | E6 root-to-weight image quotients have exact 3-primary multiplicities on all 63 proper standard parabolics. | A Cayley-plane module-basis proof and good-Levi deconvolution cover 60 cases. The remaining A5 and A2+A2+A1 cases have complete coefficient-lattice proofs, independently replayed in all 52 base degrees; A2+A2 follows by a common (1,z) basis and multiplication by 1+q. The bound 27 and full-flag top ratio 9 follow from published torsion-index results. These are computer-assisted repository deductions, with priority unresolved; ambient H/N is separate. Shared-prime scalar irreducible comparisons follow by min/max valuations. | [60-case theorem](E6_ROOT_WEIGHT_COMPARISON.md), [completion](E6_REMAINING_CASES.md), [tables](E6_REMAINING_TABLES.md), [completion audit](E6_REMAINING_AUDIT.md) |
| IMG-13 | E7/P7 has explicit simultaneous root/weight image bases at 2; the quotient is elementary 2 with polynomial q[14]_(q2)+(q6+q10)[7]_(q2). | N has towers h^i (i<=27), h^i(2s), h^i(2t) (i<=13); M doubles exactly the odd h exponents. Candidate-ring identities are deduced from the published cohomology presentation; both complete sources and all images are independently replayed in every degree. An index-3 stable common complement and a root quadratic lift give exponent 2 on all 64 retained subsets of the E6 Levi, without giving their multiplicities. General bound 8 is known; priority of the sharper deductions is unresolved. | [Basis theorem and refinement bound](E7_ROOT_WEIGHT_COMPARISON.md), [proof/source audit](E7_ROOT_WEIGHT_AUDIT.md), [independent replay](experiments/e7-two-primary-basis-audit.json) |
| IMG-14 | All 64 refinements of E7/P7 have proved relative multiplicities through degree 9: m_(I,d)=[q^(d-1)] (1-q6)(1-q8)/((1-q)^(6-|I|) product_j(1-q^(d_j))). | Uniform computer-assisted deduction in degrees 0..9 only, for the full root/weight invariant sources. Independent 56-weight and 27-form relations, primitive kernel columns, and full-source A5 BGG checks agree. IMG-15 now settles the full flag and 61 of these refinements in all degrees; IMG-16 adds the D5 pair and IMG-17 completes D4. Published Borel/Levi inputs are separated from these deductions; novelty unresolved. | [Refinement theorem and audit](E7_REFINEMENT_MULTIPLICITIES.md), [independent 64-case table](experiments/e7-refinement-independent.json) |
| IMG-15 | E7 full-flag relative factors are all 2, with polynomial q P_W/(1+q). Good-Levi transfer settles 108 proper parabolics; P7 adds a 109th. | A full-source A6 intermediary gives an exhaustive 576-dimensional image certificate, fresh adjoint-ideal reconstruction and plain-Python Buchberger/image audits. Classical common Artin fiber bases transfer the result. This argument settles 61/64 P7 refinements; IMG-16 adds the D5 pair and IMG-17 completes D4. Direct saturated full-flag kernels in degrees 10..13 independently corroborate the formula and exhibit integral half-sum corrections. All irreducible scalar Q/X comparisons follow on this scope; ambient H/N, arbitrary direct sums and novelty remain separate. | [All-degree theorem and audit](E7_FULL_FLAG_COMPARISON.md), [transfer scope and tables](experiments/e7-full-flag-transfer.json) |
| IMG-16 | Both D5 refinements of E7/P7 have all-degree relative factors 2, with polynomial q(1+q5)(1+q4+q8)[7]_(q2)[18]_q and 756 factors total. | Full ten-generator integral invariant source, a 1512-dimensional rational quotient, and both complete images are certified in degrees 0..43. Separate Python source, fresh-weight moment/Jacobian, Buchberger and image audits check the proof. E6 opposition identifies the two cases. Together with IMG-15, this covers 111 proper E7 parabolics and 63/64 P7 refinements; IMG-17 completes D4. Classical ingredients are identified; novelty and ambient H/N remain separate. | [D5 theorem and audit](E7_D5_REFINEMENT.md), [complete images](experiments/e7-d5-images.json) |
| IMG-17 | All 64 standard refinements I contained in {1,...,6} of E7/P7 have relative root/weight factors only 2, with multiplicity polynomial q P_W(E7)/((1+q)P_WI). | The final D4 case has 7,560 factors across degrees 0..51. Its full ten-generator integral source is certified; the relative source quotient over D5 has dimension 34, obstructing a free rank-10 source shortcut. All 34 module generators give equal root and weight extension indices in every degree. On all 112 cases, choose an omitted i in {2,5,7}: the odd-index common complement and integral quadratic lift give N/2N free on (1,beta(omega_i)) over C=image(M -> N/2N); C is not M/2M. This algebra statement is a formal consequence of the proved dimensions. Separate native source/Buchberger and tower/Smith-elimination audits check all new arithmetic, using the previously audited D5 base. Combined scope: exactly the 112 proper E7 parabolics omitting at least one of nodes 2,5,7, including all 64 P7 refinements. The other 15 retain all three nodes and have N^1=M^1, so this same polynomial cannot extend unchanged. The index comparison lemma is elementary; the equality is exhaustively proved for this flag. A structural explanation, ambient H/N and novelty remain separate. | [D4 theorem and completed-family corollary](E7_D4_REFINEMENT.md), [complete family inventory](experiments/e7-d4-summary.json) |
| IMG-18 | Complete E7/P1 (D6) and E7/P6 (D5+A1) relative full root/weight image formulas. D6 has 34 nonunit factors and first gap degree eight; D5+A1 has 366, all two, and first gap degree two. | The D6 polynomial is q8(1+q)([10]_(q2)+q4[6]_(q2)+q12), verified through complete required source components and a full-image sandwich. Four explicit Weyl conjugacies reduce the initially excluded 15 diagrams to 11 types. For D5+A1, the full weight source is the audited D5 algebra A[t]. The independently checked lower-image calculation proves exponent two in all degrees through top degree 42. SRC-09 now proves the full 25-generator root source in all degrees; its additional degree-23 generator has Borel image in the earlier lower algebra. Hence that algebra is the full root image and every earlier multiplicity bound is exact. The complete coefficient polynomial is packaged explicitly. The two cases illustrate that degree-one root/weight equality does not determine higher gaps. Together they add two cases to the preceding 112; IMG-19 supplies further completed transfers. Ambient H/N, structural generalizations and novelty remain separate. | [Remaining-family reductions](E7_REMAINING_PARABOLICS.md), [D6 summary](experiments/e7-d6-summary.json), [complete D5+A1 formula](E7_D5_A1_COMPARISON.md), [complete D5+A1 audit binding](experiments/e7-d5a1-complete-summary.json) |
| IMG-19 | Complete relative E7 formulas for twelve A5-family diagrams, with a common even-block multiplicity formula. | The index-three A5+A2 intermediary has 293 relative factors two. Its complete nine-generator A5 root source and all image degrees have independent audits. Common integral A2 source bases give the A5+A1 and A5 transfers, with 879 and 1758 factors. A uniform involution lemma proves complete even-block root sources; their 51- and 342-generator modules give full image formulas with 4911 and 29982 factors in the two base cases. Separate rational reducers and row/column mod-four eliminations agree on every column and multiplicity through top degrees 53 and 57. Common A2 bases and audited Weyl conjugacies give all twelve diagrams. The exact common formula is U0 times the six-variable Gaussian block multinomial minus C0 times the halved-block multinomial at q4. C0 is signed. Its C3 Weyl-polynomial identity is verified; geometric folding and arbitrary-rank extensions remain open. No ambient-image or priority claim. | [A5 family proof](E7_A5_FAMILY.md), [source audit](experiments/a5-even-block-sources-audit.json), [full image comparison](experiments/e7-even-block-222-comparison-audit.json), [common formula](experiments/e7-even-block-formula.json) |
| IMG-20 | Complete relative full root/weight Borel-image classification for all 127 proper standard E7 parabolics. | Every degree satisfies 2N_I contained in M_I contained in N_I. The 112-case polynomial applies to retained sets omitting a node among 2,5,7; the other fifteen diagrams are covered by IMG-18/19 and the final D4+A1 calculation. That calculation uses the complete 18-generator root source, a full 34-generator weight-source module and a rank-ten quadric tower over P6. An independent native FLINT audit reconstructs every generator/module image and verifies the embedded local lattices through degree 50, giving 3618 factors two. The final package checks all retained sets, dimensions, cohomology ranks and multiplicity polynomials; first relative degrees have counts 112 at one, twelve at two, two at four and one at eight. The normalized minimal/adjoint Springer sum quotients follow from J56=12^d M and J133=36^d N. Ambient H/N, other root data, structural explanations and priority remain separate. | [Complete theorem](E7_ALL_PARABOLICS.md), [D4+A1 proof](E7_D4_A1_COMPARISON.md), [independent image audit](experiments/e7-d4a1-tower-images-audit.json), [all-parabolic data](experiments/e7-all-parabolics-summary.json) |
| IMG-21 | A quadratic-derivation criterion forces the root/weight multiplicity polynomial q Hilb(N)/(1+q). It applies in every degree to SL_(2r), r odd, at two, on every parabolic with an odd Levi block. | If the actual integral quadratic-source kernel is stable modulo two under partial(h)=1, partial(A)=0, then N/2N is free on 1,h over the reduced actual root image. For the type A family, centered root coordinates give the quadratic lift, and the classical integral Chern ideal is derivative-stable in all degrees. Thus N=H and the relative 2-primary factors are all two, with the stated polynomial. A native Schur/Pieri multiplication-closure audit checks five complete Grassmannians of ranks 6,20,10,120,252. This is an elementary deduction from published presentations; no priority, all-even-block or odd-primary claim. The all-degree E7 application remains PART-05. | [Criterion and type A theorem](E7_QUADRATIC_DERIVATION.md), [independent type A images](experiments/type-a-quadratic-derivation-audit.json) |
| IMG-22 | A rank-one saturation lifting lemma handles the first E7 integral half-sum, proving the quadratic derivative mechanism through degree 11 on all 112 cases. | The mod-two cubic and quintic are formal Frobenius derivatives of the common quadratic. A single coefficient syzygy produces a primitive half-sum; its derivative has an explicit integral invariant lower-kernel lift. For an already invariant kernel element, uniqueness forces the needed coefficient lifts, so no general modular invariant-lifting assertion is used. The argument covers every subgroup of the E6 Levi under the stated kernel hypotheses; common-fiber descent covers the 108 good-Levi cases, in fact through degree 13 using the prior full-flag certificate. Independent fresh moment, bit-rank and linear-ideal calculations verify all finite E7 inputs. This is a bounded structural proof, not an all-degree replacement for IMG-20's earlier proofs or a priority claim. | [Rank-one lemma and E7 theorem](E7_DEGREE11_LIFTING.md), [independent audit](experiments/e7-degree11-lifting-audit.json) |
| IMG-23 | An integral cofree-source criterion implies all-degree central-parity kernel stability. It applies to Sp_(2n) for every rank and every standard parabolic, and to SL_(2r) for any r on parabolics with an odd Levi block. | The chosen rational Borel relations must generate a torsion-free integral presentation, lie in the actual Levi source, and be derivative-stable modulo two; a free source basis containing 1 gives contraction. For type C, the Cartesian weight lattice, symmetric squares and block/signed-tail Artin bases prove all hypotheses. For type A, the odd-block equivariant splitting supplies the actual invariant source and free basis, with the Chern derivative identity proving stability. This is an elementary deduction from published presentations, not a root-image Smith formula or a complete root-data classification. Fresh integer reflection/BGG kernels corroborate three C3 parabolics; independent polynomial arithmetic proves the classical identities. | [General criterion and all-degree classical theorems](CENTRAL_PARITY_KERNEL.md), [kernel checks](experiments/central-parity-kernel.json), [independent audit](experiments/central-parity-kernel-audit.json) |
| IMG-24 | For Spin(2n+1)/B, an every-rank Artin-source reduction identifies the integral kernel with the extension of its auxiliary symmetric-source kernel. Degree-four central-parity failure occurs exactly at n=3. | Use E=Z_(2)[z,c2,...,cn], c1=2z, and the free unit-containing Artin basis of S over E. For n>=4 the quadratic and quartic relations eliminate c2 and c4 monically, so no extra quartic saturation occurs. In rank 3 the missing c4 permits the extra division by two causing the failure. A closed four-relation Spin9 presentation proves all-degree stability; complete finite-flatness certificates give stable ranks 5 and 6 and first failures in ranks 7 and 8 at degrees 11 and 16. The arbitrary-rank classification is still open here. Known Borel and symmetric-polynomial theory are inputs; no novelty or root-image Smith formula is claimed. | [Every-rank reduction and quartic theorem](SPIN_PARITY_EXTENSION.md), [entire-kernel certificates](experiments/spin-parity-extension.json), [independent finite-flatness audit](experiments/spin-parity-extension-audit.json) |
| IMG-25 | An arbitrary-rank integral Pieri lattice recurrence presents the odd-spin symmetric Borel image and decides central-parity stability and the first failure degree. Every n=1,2 modulo 4 has a stable entire kernel, and every rank is stable through polynomial degree n. | The published Schur-P presentation realizes the image as N=M[z], where M has basis 2^ell(lambda)P_lambda. Degreewise N_d=M_d+U N_(d-1) gives exact Hermite bases; the proposed derivative descends iff its relation matrix factors through the reduced image-coordinate matrix. A lowering operator with even same-length coefficients and [L,U]=(T-2d) proves the infinite positive family when T=n(n+1)/2 is odd. The infinite Schur-P derivation proves the universal degree bound. Known Schur/Pieri and raising/lowering theory are inputs; the derivative conclusions are deductions, not a novelty claim or a closed classification. | [Recurrence and uniform proofs](SPIN_PARITY_RECURSION.md), [native audit](experiments/spin-parity-recursion-audit.json), [quadratic cross-check](experiments/spin-parity-quadratic-check.json) |
| IMG-26 | The odd-spin central-parity obstruction is exactly an adjacent-rank boundary-image quotient, in every rank and degree. | For the actual full weight source on Spin(2n+1)/B over Z_(2), set L=ker(N_(n+1) -> N_n). Lower a boundary part n+1 to n, discarding a repeated part, to obtain b. Then 2bL is contained in N_n, and (bL+N_n)/N_n is the actual derivative obstruction. In degree d its dimension is rank_F2(2 F_(d-1)^(-1)bL_d mod 2), equivalently the drop in the image-index valuation. The first positive rank is exactly the first failure, with no earlier descent assumption. Equivalently, for C=M[z^2], the defect is a_(d-1)-e_d-e_(d-1), where e_d=log2[N_d:C_d]; entire stability is equivalent to total index exponent 2^(n-1). Rank 15 first fails at degree 37, independently checked by the original derivative test. These are proved structural criteria, not a closed numerical classification in n or a novelty claim. | [Boundary theorem and proof](SPIN_PARITY_BOUNDARY.md), [exact calculation](experiments/spin-parity-boundary.json), [independent derivative audit](experiments/spin-parity-boundary-audit.json) |
| IMG-27 | The literal Springer-character K-map has the same integral kernel as the ordinary Borel map, with strict associated-graded image J_H. | Uniform written deduction for every finite simply connected simple G, normalized trace rho and standard P, using the support/topological filtration. The total index is the product of the old degree-wise indices, but total Smith factors can differ. This is not a gamma-filtration theorem. | [Proof, index and independent checks](OTHER_THEORIES_FINITE.md) |
| IMG-28 | A specified trace-coordinate lift to an even, Z-torsion-free complex-oriented theory has abstract image J_H tensor coefficients; the universal determinant is the old integer index. | Written first-jet/W-invariant proof with integral parabolic descent. The universal MU cokernel has Fitt_0=(D), so finite-flag bad primes do not enlarge under orientation specialization. New modular kernels are Tor_1 of this cokernel; exponents and higher Fitting ideals can change. It uses the original integral invariant source, not all new modular invariants. | [Construction, proof and specialization](OTHER_THEORIES_FINITE.md) |
| IMG-29 | For defining SL_m and every P, the specified oriented source map is the old Borel map after an integral ambient change of Chern coordinates. | Direct deduction from published flag-bundle presentations. K-theory has the same total Smith factors, and modular image ranks are independent of formal-group height. On projective space the characteristic-p rank is m/p^(v_p(m)). This concerns defining rho, not arbitrary representations. | [Proof and scope](OTHER_THEORIES_TYPE_A.md) |
| IMG-30 | For defining Sp_(2r) on P^(2r-1), the characteristic-two height-s image is R[z]/z^ceil(2r/2^s). | Complete kernel and rank deduction for the specified orientation/source, assuming a coefficient domain and unit leading coefficient in the 2-series. Formal-group height/conjugation is known; this is its application to the full Springer source, not a new ambient Morava K-ring. | [Proof and independent elliptic check](OTHER_THEORIES_HEIGHT.md) |
| IMG-31 | The defining Sp_(2n)/P1 ordinary K-image has a complete closed Smith list in every rank. | The earlier inverse-coordinate/Catalan proof gives largest exponent 4(n-1)-s_2(n-1) for n>=2, unit count n and total index 2^(n(2n-1)); n=1 is separate. The subsequent Hankel theorem completes all multiplicities: for rank n=2r+epsilon, the paired exponents are 4+4epsilon+8j+s_2(r-j-1)-s_2(r+j+epsilon), 0<=j<r, plus n units and one extra 2 if n is odd. Euler's finite binomial fraction and known orthogonal Hankel diagonalization over Z_(2) prove it; priority is not established. Independent half blocks reach n=128 and original inclusions n=64. | [Recurrence, exponent and proof](OTHER_THEORIES_HEIGHT.md#5-an-arbitrary-rank-integral-k-theory-consequence), [earlier report](experiments/other-theories-symplectic-k-pilot.json), [closed full Smith proof](SYMPLECTIC_K_ORDINARY_SMITH.md), [independent checks](symplectic-ordinary-verification.json) |
| IMG-32 | Defining SL_m projective quantum images have basis (m/gcd(m,r))h^r over Z[q]; the defining symplectic projective image is Z[Q,z]/(z^(2r)-2^(2r)Q). | Written all-rank deductions for explicitly specified unique graded lifts, with complete image presentations and faithful q=0 specialization. Ambient quantum cohomology is published. No general quantum Springer morphism or general partial-flag flatness theorem follows. | [Proofs and source definitions](OTHER_THEORIES_QUANTUM.md), [independent recurrence](experiments/other-theories-quantum-pilot.json) |
| IMG-33 | Affine A/C primitive divisor contents have closed all-rank valuation formulas, and old finite parabolic factors give an evaluation/level convolution. | For SL_n, v_p(c_(n,d))=v_p(floor(d/p^a)!) with p^a<n<=p^(a+1). For Sp_(2n) use the same odd-prime formula with threshold 2n, while v_2(c)=v_2(d!). These are arithmetic deductions from published Hopf models. The map specifies its extra integer level and extends to finite-Levi affine partial flags. It uses cup cohomology, distinct from Peterson Pontryagin homology, and does not construct the central/rotation extension. | [Proofs and image factors](OTHER_THEORIES_AFFINE.md), [arithmetic report](experiments/other-theories-affine-pilot.json), [independent C2/C3 Chevalley audit](experiments/other-theories-affine-c-audit.json) |
| IMG-34 | For every finite G and P, the rational equivariant K-image determinant ideal is the product of root Cayley quotients J_(rho,a) raised to m_(P,a)=n(1-N_(L,a)/N_a)/2. | Written deformed-source/discriminant/localization deduction. It connects earlier quotient coordinates and the full Cayley root determinant; the Cartan Jacobian is separate. E6/P1 and E7/P7 exponents are 6 and 12. An arbitrary-rank integral Sp/P1 refinement gives Fitt_0=(2^r product_(i<j)(s_i+s_j)^2), with a complete source kernel and faithful augmentation. Tensor powers of defining SL_m have a global cyclic cokernel and all higher Fitting ideals over Q[X], indexed by Schubert lengths. General representations and integral source freeness remain open. | [Proof and integral refinement](OTHER_THEORIES_EQUIVARIANT_K.md), [independent rank-two checks](experiments/other-theories-equivariant-k-pilot.json), [symbolic projective audit](experiments/other-theories-symplectic-equivariant-pilot.json) |
| IMG-35 | Every SL3 representation and standard parabolic has complete literal K-image factors from its lattice sP/sQ and cubic correction c=s(1-A/I)/2. | Written all-representation deduction. With g=gcd(s,c), full-flag factors are (1,g,g,s^3/g,s^3/g,s^3) for sP and (1,g,3g,3s^3/g,3s^3/g,3s^3) for sQ; projective factors are (1,g,s^3/g) and (1,3g,3s^3/g). W-stability classifies the source forms, character differentials give c, and integral block reductions prove the factors. Actual-character Demazure matrices check 41 representations on all three proper flags. The ambient ring and cubic indices are known; priority for this image formulation is not established. | [Proof](OTHER_THEORIES_SL3.md), [independent weight-moment audit](experiments/other-theories-sl3-classification.json) |

| IMG-36 | Defining Sp_(2n)/P1 has a uniform doubled half-size integral cokernel, Schur generators and a single balanced-product formula for every Fitting ideal; complete explicit lists extend through rank nine. | Write P(s)=E(s^2)+sO(s^2). The cokernel is two copies of coker(2H) and one R/(2) in odd rank. H is monic polynomial multiplication. A unimodular coefficient pairing makes it Hankel. Known Hankel product/monic Groebner theorems plus an integer lift prove I_a(H)I_b(H) is contained in its more balanced product, over every coefficient ring. Thus Fitt_i=2^(n-i) I_floor(ell/2)(H) I_ceil(ell/2)(H), ell=n-i-(n mod 2). Initial-column Schur generators give each factor. Explicit quartic lists settle n=8,9, with 70 universal Z identities and 68 original-inclusion checks. The result applies published Hankel theory; priority is not established. Global cyclic decompositions remain limited to n<=3. The closed ordinary binary-digit multiplicities are now proved in IMG-31; primary structure after equivariant moment substitution remains separate. | [Doubled presentation](SYMPLECTIC_K_FITTING.md), [Schur generators](SYMPLECTIC_K_MINORS.md), [integral Hankel proof](SYMPLECTIC_K_BALANCING.md), [checks](symplectic-balancing-verification.json) |

| IMG-37 | The full literal defining SL_m/P1 equivariant K-image specializes faithfully exactly for m=2; for m>=3 its finite defect has exactly the primes dividing m. | Written all-rank deduction. The image contains m^(m-1) times the ambient module. Generic characteristic-p recovery via f_2 or f_2,f_4, together with a local-freeness/determinant obstruction, proves nonvanishing at every p dividing m. Complete integral closure/syzygies give m=2,...,6, including Delta_3=(Z/3)^2 and Delta_4=Z/2 plus (Z/4)^2. Native exact identities and Sage character/Schubert checks corroborate; no external review or priority claim. IMG-39 now supplies the all-rank m-annihilator and exact exponent m for every m>=3. Full multiplicities, sharp bounds at excluded parabolic primes and other representations remain open. | [Proof and scope](TYPE_A_K_SPECIALIZATION.md), [native audit](type-a-k-specialization-audit.json), [verification](type-a-k-specialization-verification.json) |

| IMG-38 | For every prime power m=p^s>=3, the defining SL_m/P1 specialization defect surjects onto the sum of (Z/p^e)^((p-1)p^(e-1)), e=1,...,s. | Uniform p-local coefficient-family theorem: the complete image is spanned by 1, h_j=(m/j)v^j-a v^(j-1), and a^2 v^j in B[v]/(v^m-av^(m-1)-(-1)^m a); its exact defect has the displayed factors. The augmented-image quotient lemma transfers this as a lower bound to the full defect. The full defect has exponent at least m and at least m-1 cyclic factors; no direct summand or full multiplicity formula follows from this quotient alone. IMG-39 now supplies the matching upper bound, so the full prime-power exponent is exactly m. A separate general module family has ordinary exponent p and defect p^r, isolating the need for additional Springer relations. Independent native identities and complete integral slice presentations corroborate; no external-review or priority claim. | [Proof and missing step](TYPE_A_K_PRIMARY_LAYERS.md), [native audit](type-a-k-primary-layers-audit.json), [slice computation](experiments/type_a_k_slices.py) |

| IMG-39 | For every m>=2, m annihilates the full defining SL_m/P1 Springer K-specialization defect; the exponent is exactly m for every m>=3. | Written all-rank integral recurrence. More generally the full jet image of any monic F specializing to (X-a)^m over an augmented Z-algebra has specialization kernel killed by m. Difference trace, integral Hasse translation and known binomial-content periodicity construct all homogeneous lifts. A complete integral ordinary relation list has weights at most 2m-2, also for mixed m. A Z-linear transfer has both composites equal to m. Integral free Artin base change gives the full-flag defect as (m-1)! copies; a parabolic transfer holds at p not dividing the gcd g of Levi block sizes, integrally if g=1, when the defect is (m-1)!/(product n_i!) copies of the projective one. Relative group traces give an m*g annihilator for every parabolic. For prime powers the largest-order quotient (Z/m)^phi(m) splits noncanonically. Independent native integer witnesses, companion-matrix checks and an independently constructed SL3 full-flag control pass. An independent degree-three source relation has order m except m/2 when m=2 mod 4; IMG-37 completes the 2-primary lower bound in that case. A Q/Z functional and a separate maximal-minor calculation certify the order. Full multiplicities, sharp bounds at excluded parabolic primes and other representations remain unresolved; no external-review or priority claim. | [Theorem and recurrence](TYPE_A_K_INTEGRAL_RECURRENCE.md), [integer audit](type-a-k-integral-recurrence-audit.json), [independent trace check](type-a-k-trace-verification.json), [symbolic order audit](type-a-k-degree-three-audit.json) |

| IMG-40 | For every p dividing m and d<=p (also d=p+1 for odd p), the full defining SL_m/P1 K-specialization defect in weight d has exactly a_d copies of Z/p^v_p(m), where a_d=sum_(k>=2) P_k(d-2^k+1). | Written uniform stable-range deduction. The variable-mass moment defect is killed by M; polarization identifies the full source and coefficient ideal with subset-hyperplane spaces. Their duals give partition sectors beginning at 3,7,15,... . Equal characteristic-zero and modular ranks, including a divided-power argument at d=p, prove integral saturation; a first Witt-coordinate comparison retains the elementary source at d=p, including m=p, and nilpotence plus freeness justifies passage to the actual mass-m image. Bilinear gluing and independent Bockstein classes extend the formula to d=p+1 for odd p, including the root boundary, with one Witt-corrected basis class. Dual partition bases and primitive binary-moment classes are explicit. The whole degree-three piece is cyclic of order m, except m/2 for m=2 mod 4. The Newton quadratic identity proves f_1^2 kills the entire defect in every rank and degree; a uniform degree-seven class shows f_1 itself need not kill it. A fixed independently replayed tensor certificate also proves (m/p)[q_1 q_(p+1)-m q_(p+2)]=0 for every odd p|m. Separate elementary-jet and native apolar audits corroborate. The m=10, p=5, d=7 piece has three factors 5 rather than the four predicted outside the range; the existing Artin transfer gives full-flag/good-prime parabolic multiplicities in the same range; full multiplicities beyond it remain open. No external-review or priority claim. | [Proof and scope](TYPE_A_K_STABLE_MULTIPLICITIES.md), [jet verification](type-a-k-stable-multiplicities-verification.json), [native audit](type-a-k-stable-multiplicities-audit.json) |
| IMG-41 | Complete first corrected p-primary Smith formula in weight p+2 for the defining SL_m/P1 K-specialization defect, for every odd p dividing m. | If m>p and s=v_p(m), the group is (Z/p^s)^(a_(p+2)-1) plus Z/p^(s-1); if m=p it is (Z/p)^(a_(p+2)-2). Explicit moment/Witt representatives give a basis. A finite-support tensor lemma extends the three-coordinate certificate to all coefficient degrees, and integral high-degree elimination proves full moment saturation. The exhaustive source/coefficient comparison kills two order-p subgroups and adjoins one Witt generator; the root boundary loses an additional auxiliary-coefficient class, while imposing F removes only the free ordinary summand. Independent actual elementary lattices, moment/Witt comparisons, native symbolic identities and separate tensor matrices corroborate the written uniform proof. No external-review or priority claim; IMG-43 subsequently completes p+3 for p>=5, while general higher degrees and the 2-primary correction remain open. | [Proof and scope](TYPE_A_K_FIRST_CORRECTION.md), [Sage verification](type-a-k-first-correction-verification.json), [native audit](type-a-k-first-correction-audit.json) |
| IMG-42 | In weight p+3 for every p>=5, the universal moment source and coefficient ideal have exactly one common Z/p ambient torsion block, in coefficient degree three, killed by M; it cancels in the relative quotient. | Written uniform deduction from independent fixed full/proper binary tensor certificates, a norm exponent bound, all-weight quadratic saturation, and an arbitrary-excess high-coefficient filling recurrence over Z[1/e!] for e>=2. Actual unrooted mass-m MOMENT defects retain (Z/p^v_p(m))^a_(p+3), despite failure of injective source base change. IMG-43 subsequently completes the actual elementary Springer comparison and its separate root boundary. An explicit exact order-five relative class in coefficient degree three, weight twelve, disproves an all-weight relative-saturation extension; its literal ideal identity and separating functional have independent replays. No external-review or priority claim. | [Proof and limits](TYPE_A_K_NEXT_LAYER_OBSTRUCTION.md), [Sage verification](type-a-k-next-layer-verification.json), [native audit](type-a-k-next-layer-audit.json), [negative control](type-a-k-relative-obstruction-audit.json) |
| IMG-43 | For p>=5 dividing m with m>p, the ACTUAL defining SL_m/P1 K-specialization defect in weight p+3 is (Z/p^v_p(m))^a_(p+3). | Written uniform deduction. Exhaustive weight-three Witt surgery reduces to five independent order-p ambient directions and one old ideal class. A generalized Bockstein argument retains the shared moment torsion; quadratic unit-pivot coordinates turn three detectors into distinct monomials. The old R_3 factor loses an order-p subgroup and is restored by its Witt root. Independent actual elementary lattices, full generator comparisons, formal traces and quadratic reductions corroborate. At m=p, coefficient deletion removes one Z/p and the root equation removes another, giving (Z/p)^(a_(p+3)-2). An exact degree-three source identity supplies membership, while the full root intersection and a Q/Z order detector prove the precise loss. No external-review or priority claim. | [Proof and root boundary](TYPE_A_K_NEXT_ELEMENTARY.md), [Sage verification](type-a-k-next-elementary-verification.json), [native audit](type-a-k-next-elementary-audit.json) |
| IMG-44 | The normalized type B and D square images have a simultaneous explicit integral Smith basis, a multiplicative Smith filtration, and a primitive divided-power corner containing every largest-exponent class. | Constructive deduction from the earlier primitive-prefix and B/D row-equality theorems. Choose one energy-triangular row at each partition entrance level, then dualize. The source basis divided by the prescribed powers of two gives actual saturation classes and integral product coefficients. For smaller head ell and A the other block, monomial symmetric functions with parts in [ceil((A+ell)/2),A] are exactly the dual basis vectors; division by 2^length produces a truncated divided-power subring with exact image intersection. This does not identify individual Schubert classes, settle the entire ring presentation, or establish novelty. Separate native permutation/Pieri/Hermite and Sage symmetric-function checks corroborate. | [Proof and limits](CLASSICAL_ADAPTED_SMITH_BASIS.md), [Sage verification](type-b-adapted-basis-verification.json), [native audit](type-b-adapted-basis-audit.json) |
| IMG-45 | Full normalized type D integral images admit a constructive simultaneous source/saturation basis, including Euler-sector gluing. | Deduction from the earlier exact D row theorem. Retain the B-adapted positive layers and row-reduce only the ordinary zero-level gluing matrix modulo 2, then lift its rows and complete them unimodularly. This determines actual classes and all product coefficients using p^2=e_H(y). It refines the existing complete multiplicity theorem, not its scope or novelty status. Native and Sage constructions agree. A further native Chevalley engine independently reconstructs all 28 actual D embeddings, beyond the first replay sharing BGG input. | [Proof](TYPE_D_EXPLICIT_INTEGRAL_BASIS.md), [Sage check](type-d-adapted-basis-verification.json), [native check](type-d-adapted-basis-audit.json) |
| IMG-46 | The normalized B/D square saturation equals sum_e 2^(-e) K_e, where K_e is the exact restriction kernel for W_(e-1). High monomial ideals J_e lie inside K_e, with equality for e=ell. | Arbitrary-rank deductions from the prefix/defect comparison and injective flag splitting. The stronger presentation J_e=K_e remains conjectural for intermediate e with ell>=3; IMG-47 proves every layer for ell<=2. Finite exact ideal equality does not supply a general integral straightening proof. Existing truncated-symmetric-polynomial and current-algebra results are related inputs, not automatically proofs. A root-cubing counterexample rules out the naive extension to arbitrary Adams powers. | [Theorem, conjecture and limits](CLASSICAL_SATURATION_GENERATORS.md), [finite ideal test](classical-kernel-generator-test.json), [finite saturation test](classical-divided-generator-test.json) |
| IMG-47 | When the smaller block has size two, the entire normalized B/D square saturation is generated over its original image by p_c/2, p_(c+1)/2 and e_2^c/4, for c=ceil(n/2). | Arbitrary-rank integral deduction: the high-monomial kernel ideal equals the full restriction kernel. Two-variable recurrences give a monic Groebner basis over Z; its free quotient has exactly the known defect Hilbert polynomial. The top kernel is (e_2^c). Explicit products include z^2=2t, zw=e_1 t, w^2=2e_2 t, and zt=wt=t^2=0. The three homogeneous generators are necessary in weights c,c+1,2c. The listed product identities are not claimed to form the entire defining ideal. No priority claim. | [Proof](CLASSICAL_TWO_HEAD_GENERATORS.md), [integer audit](classical-two-head-generator-audit.json) |

## General Springer and Cayley geometry

| ID | Statement | Scope and status | Proof or evidence |
| --- | --- | --- | --- |
| GEO-01 | A normalized trace map has identity differential at 1, hence is dominant and generically finite. | General consequence of the published construction with faithful differential in characteristic zero. It does not determine the degree. | [Setup and normalization](SPRINGER_GEOMETRY.md) |
| GEO-02 | The logarithmic torus derivative is J_T=M_rho^(-1) sum_mu m_mu mu mu^t e^mu. | Uniform exact differentiation of Rogers's formula. | [General differential argument](SPRINGER_GEOMETRY.md) |
| GEO-03 | The full determinant is det(J_T) times the product over positive roots of e^alpha (alpha(theta)/(e^alpha-1))^2. | Uniform repository derivation from equivariance. The quotients extend regularly as Laurent polynomials; the root directions cannot be omitted. | [Full differential formula](SPRINGER_GEOMETRY.md) |
| GEO-04 | The quadratic invariant pullback has a tensor-Casimir character formula. | Uniform deduction using the standard tensor-Casimir identity and the specified trace normalization; not a new Casimir identity. | [Formula and attribution](SPRINGER_GEOMETRY.md) |
| GEO-05 | Adjoint-quotient degree equals the full Springer degree; a central isogeny through which the map factors contributes its finite cover degree. | Published quotient-degree comparison plus ordinary multiplicativity of function-field degrees. Used explicitly in the E6/E7 calculations. | [Degree setup](EXCEPTIONAL_DEGREES.md) |
| GEO-06 | For SL_n(C) on exterior^k(C^n), 1<=k<=n-1, torus and global regularity preservation are equivalent and hold exactly for k=1,n-1. | Uniform repository deduction: each root coordinate factors as (z_i-z_j) e_(k-1)(remaining variables)/binomial(n-2,k-1). Every interior case has a rational determinant-one distinct-entry counterexample; endpoint formulas preserve the full centralizer, including nonsemisimple elements. The defining case is published KM Section 6.2; the rest is an elementary deduction with priority unverified. Independent actual-weight trace solves check all 66 representations through n=12 and 45 witnesses; eight direct endpoint matrix checks supplement, not replace, the all-rank proof. | [Proof, scope and attribution](EXTERIOR_REGULARITY.md), [exact report](exterior-regularity-verification.json) |
| GEO-07 | For every nontrivial irreducible representation of SL_n(C), torus and global regularity preservation hold exactly at highest weights omega_1 and omega_(n-1). | Uniform repository deduction: positive monomial pairing in the polynomial Schur lift gives nonnegative divided-root coefficients. If sum_i a_i>=2, a highest-weight pair forces a nonconstant positive witness polynomial, whose algebraic root can be scaled to a distinct-entry determinant-one tuple. GEO-06 settles the remaining fundamental weights. In particular Sym^d and its dual preserve regularity iff d=1. Standard character theory, Rogers's formula and KM's defining case/harmonic criterion are known inputs; priority is unresolved. Independent GT/Jacobi--Trudi character/derivative comparisons and full trace solves cover 149 representations, with 134 exact algebraic-witness polynomials, at n=2..6. No reducible, other-root-system, degree or integral-image classification is asserted. | [All-highest-weight proof](TYPE_A_REGULARITY.md), [exact report](type-a-regularity-verification.json) |
| GEO-08 | Every fundamental Sp_(2n)(C) Springer map fails torus and global regularity preservation for n>=2; the rank-one defining case is positive. | Uniform repository deduction for primitive exterior representations omega_k, 1<=k<=n. Coordinates factor as (z_i-z_i^(-1)) times a lower-rank fundamental character divided by twice the trace index. A positive multiaffine ballot expansion yields a regular character-zero tuple using at most k rational trials, giving y_1=0 for k>=2; the defining case has a rational repeated-coordinate witness. Actual contraction-kernel ranks in 19,676 weight blocks, independent Weyl alternants and exact quadratic-algebra traces check every fundamental representation through rank eight. Classical representation construction, the Part II defining formula and KM harmonic criterion are known inputs; priority remains unverified; GEO-09 now covers arbitrary irreducible highest weights. | [Uniform theorem and proof](TYPE_C_FUNDAMENTAL_REGULARITY.md), [exact report](type-c-fundamental-regularity-verification.json) |
| GEO-09 | No nontrivial irreducible Sp_(2n)(C) representation preserves torus/global regularity for n>=2. The same obstruction covers every representation with one central scalar; all nontrivial PSp representations fail. At n=1 only the defining irreducible is positive. | Uniform repository deduction: one regular tuple (2,-2,3,-3,...), with i appended in odd rank, is sent by a signed permutation to its central -I translate. The central scalar forces y_1=+/-y_2, so a short root vanishes. A second proof uses Sp2 branching positivity and central-character parity to produce long-root zeros for all nonfundamental weights. Independent Weyl-alternant/Freudenthal and trace checks cover 79 irreducibles, 73 universal Q(i) witnesses, 68 polynomial witnesses, 30 direct symmetric-monomial characters and eight same-parity reducible controls. The trace/equivariance, character and complete-reducibility inputs are known; priority, mixed central parities, other root systems, degrees and integral images remain separate. | [Uniform theorem and both proofs](TYPE_C_REGULARITY.md), [exact report](type-c-regularity-verification.json) |
| GEO-10 | No nontrivial irreducible Spin_(2n+1)(C) Springer map preserves torus/global regularity for n>=2, including all spinorial highest weights. Every nontrivial SO_(2n+1) representation fails, even reducibly. | Uniform repository deduction for a single central scalar: auxiliary Spin coordinates (i,2,3,...,n) project to the regular SO tuple (-1,4,9,...,n^2). First-coordinate inversion gives the central -1 translate; parity forces y_1=0 or y_2=...=y_n=0. An independent integer/half-integer character factorization proves the same zeros. Exact Freudenthal/Weyl-alternant and derivative comparisons cover 55 irreducibles, 13 exterior monomial characters, seven spin sign cubes and eight same-parity sums. Trace equivariance and the basic spin calculation have published antecedents in KM; priority is unverified. GEO-11 subsequently resolves mixed-parity Spin sums; Spin3=SL2 defining is the positive rank-one exception. This does not resume the shelved integral Spin-kernel project. | [Uniform theorem and proof](TYPE_B_REGULARITY.md), [exact report](type-b-regularity-verification.json) |
| GEO-11 | Arbitrary representations of Sp_(2n) and Spin_(2n+1), n>=2, never preserve global Springer regularity. Sp torus-positive characters are precisely A det(1+g)^m+B; type B has no torus-positive representation at n>=3, while Spin5=Sp4 is the low-rank exception. | Uniform written deduction without a central-character restriction. Positive-cone derivatives plus hypersurface factorization classify the Sp characters; integrability forces the determinant powers. A regular nonsemisimple element with one J2(-1) block maps to a rank-one nilpotent for m=1 and to zero for m>=2; the exact symplectic good locus is G_reg intersect det(1+g)!=0. For B, even-sign symmetry in half-cover character variables excludes every possible boundary factor of a derivative. Independent exterior/Freudenthal/binomial character checks, 27 torus traces, five boundary centralizer ranks, 31 actual exterior-matrix Lie checks and 18 direct finite-algebra mixed B witnesses corroborate the proofs. Classical Cayley, trace and character theory are known inputs; priority and external review are unverified. | [Classification and full proof](MIXED_REGULARITY.md), [exact report](mixed-regularity-verification.json) |
| GEO-12 | For the Sp_(2n) determinant-family Springer maps, n>=2, multiplication C[G]^G[D^-1] tensor theta_m^*Harm(g) -> C[G][D^-1] is an isomorphism, with D=det(1+g). For nonzero invariant f, it holds after localizing at f iff D divides f. | Explicit corollary of published Kostant separation and the classical Cayley isomorphism: homogeneous harmonics rescale by invariant units. A conjugacy-fiber obstruction proves minimal invariant principal support. The full normalized Jacobian is (D/4^n)^((nm-1)(2n+1)) (1-nm+(m/2)tr(g)); the extra trace factor contains regular critical points whose images remain regular, and need not be inverted for harmonic multiplication. Exact checks include 48 full differentials, 12 independent exterior/tensor trace differentials, 15 conjugacy pairs and genuine Sp4 harmonic kernels through degree three. A further audit proves theta_m^(-1)(g_reg)=G_reg intersect {D!=0} and adds 48 torus centralizer-subspace checks, 36 boundary-stratum checks, nine actual Sp4 boundary traces and three Sp2 controls. Section 8 separates known abstract global complements (Richardson), explicit SL2 differential operators (Agricola--Goodman), GL defining separation and classical Cayley-open complements from Springer-pulled harmonics. No new general separation theorem, established novelty, external review or inverse-vector-field extension is claimed. | [Proof and known-input distinction](SYMPLECTIC_HARMONIC_LOCALIZATION.md), [exact report](symplectic-harmonic-localization-verification.json) |
| GEO-13 | The regularity table is complete for all connected complex simple groups and actual nontrivial finite-dimensional rational representations. Global preservation occurs exactly for SL_N with defining copies or dual defining copies plus trivial summands. Torus preservation has the additional Sp determinant-character families, including SL2; all other simply connected types and nontrivial central quotients are negative. | Uniform written deduction: primitive roots plus positivity on real root walls force normalized binomial root coordinates. Rank-two root strings exclude B/F4/G2; simply laced forks exclude D/E6/E7/E8. In type A, highest-root weight support excludes every non-endpoint summand and every defining/dual mixture at N>=3. The A1/C nonprimitive cases are handled separately; central descent excludes positive cases on nontrivial quotients. Independent checks cover 32 root systems, 1,942 roots, 48 GT/Freudenthal A characters, 30 exact D/exceptional witnesses including E8, four A-mixture witnesses and eight rank-one controls. Known trace/character/root-system inputs and the published defining SL_N positive case are distinguished. No external review or established novelty; general reductive groups, virtual characters and characteristic p are outside scope. | [Complete table, proof and qualifications](REGULARITY_CLASSIFICATION.md), [exact report](regularity-classification-verification.json) |
| GEO-14 | For Sp_(2n), n>=1, every actual nontrivial character F(det(1+g)) has generalized Cayley degree 2n deg(F). In particular total-exterior tensor powers have degree 2nm. | Uniform written deduction using Cayley coordinates and one-variable rational degree. An explicit scalar fiber polynomial proves surjectivity and gives a finite-flat presentation over invertible target matrices. Within this character subring, direct sums take the maximum degree and tensor products add degrees. Exact checks include 80 scalar fibers, 24 independent weight-fiber algebras, ten original Laurent Groebner fibers, 108 singular-target polynomial checks and nine actual Sp4 exterior-matrix fibers. Character/tensor identities and the analogous KM Spin method are published inputs; priority and external review remain unverified. No arbitrary-representation degree law, minimum Cayley degree, global finiteness or runtime API change. | [Uniform proof and fiber equation](SYMPLECTIC_CAYLEY_DEGREES.md), [exact report](symplectic-cayley-degrees-verification.json) |
| GEO-15 | For Spin_N, N>=3, every actual character F(chi_S), with S irreducible spin (odd N) or full spin S+ direct-sum S- (even N), has generalized Cayley degree 2 floor(N/2) deg(F). It descends to SO_N exactly when F is even, with half this degree. | Uniform written deduction from the KM double-cover Cayley chart and character differentiation. The scalar fiber polynomial proves absence of leading cancellation and finite flatness over an explicit open target. Within this family direct sums take the maximum degree and tensor products add degrees. Nonzero roots of F' give collapsed character levels over zero. The polynomial extension adds 48 scalar checks, 24 weight-fiber algebras, 14 original Spin Laurent fibers, five SO fibers and six collapsed-level checks to the tensor benchmark. No single-half-spin or all-representation formula, global finiteness, established priority or external review claimed. | [Polynomial-character proof](SPIN_POLYNOMIAL_CAYLEY_DEGREES.md), [exact report](spin-polynomial-cayley-degrees-verification.json), [tensor benchmark](SPIN_CAYLEY_DEGREES.md) |
| GEO-16 | For polynomial-spin Springer maps, N>=5, the maximal finite target locus is a_r(Y)!=0, independently of F. The N=3,4 base maps are globally finite; their higher-degree polynomial maps are finite precisely off a_r=0. A global normalized Jacobian and corank-one radial critical equation are explicit. | Uniform written deduction: the Clifford exterior-exponential identity bounds the c=0 image rank by two; integral lying over proves maximality of the finite locus. Full differential formulas extend across the boundary with a separate rank-one cancellation. Regular semisimple critical points exist in every rank>=2 for every tensor power. Spin_4 shows why the scalar discriminant can acquire a false branch component outside its chart. Checks: 48 weight/root Jacobians, 33 actual Clifford boundary Jacobians, 32 fiber derivative identities, eight non-finite target witnesses, 42 regular critical invariant tuples and an exact discriminant control. No external review, priority, full exceptional-fiber classification or quotient finite-locus result claimed. | [Structural theorem and proof](SPIN_CAYLEY_GEOMETRY.md), [exact report](spin-cayley-geometry-verification.json) |
| GEO-17 | For either half-spin of Spin_(2r), r>=3, the normalized chart formula is theta_sigma=2c(X+sigma J(X)). The chart zero fiber is smooth: two central points and 2(r-3) semisimple classes, each of dimension r(r-1). For r>=4 a boundary zero family has dimension r(2r-1)-12. | Uniform written deductions from character differentiation, Pfaffian cofactors and the KM full-spin chart. Independent checks use highest-weight characters, actual chiral Clifford matrices, exact cyclotomic zero witnesses and full differential ranks. Spin_10 has four 20-dimensional chart classes with differential rank 25 and a 33-dimensional boundary family; GEO-18 subsequently proves maximality and classifies the underlying global zero fiber. Generic degree and maximal finite target locus remain unresolved. Known Spin_6/Spin_8 identifications give degrees 4/32 as controls. No established priority, external review or runtime API change. | [Proof and qualifications](HALF_SPIN_CAYLEY.md), [exact report](half-spin-cayley-verification.json) |
| GEO-18 | For either half-spin of Spin_(2r), the underlying global zero fiber consists of the four central points, the GEO-17 chart classes, and the Spin inverse image of SO matrices with at least four ordinary eigenvectors at each of +1 and -1. Its dimension is exactly r(2r-1)-12 for r>=4; for r=3 it consists of the center. | Uniform written deduction: contraction to the semisimple part, chiral tensor restriction and a Pfaffian-cofactor rank criterion handle every nonsemisimple boundary point. Standard nilpotent centralizer formulas give the sharp dimension. Actual chiral matrices, original weights and independent centralizer calculations corroborate the proof. All seven Spin_10 boundary Jordan strata are listed, with maximum dimension 33. Collapsed chart classes also obstruct harmonic separation after localizing at the full-spin or half-spin character alone. No boundary reducedness/component classification, generic degree, maximal finite target locus, established priority or external review claimed. | [Full proof, goal and next priority](HALF_SPIN_BOUNDARY.md), [exact report](half-spin-boundary-verification.json) |
| GEO-19 | Either individual half-spin Springer map of Spin_10 has generic degree 148; its torus restriction and adjoint quotient have the same degree. | Characteristic-zero written toric proof in the actual P(D5) lattice: volume 208 minus six simple intersections on each of ten coordinate facets; no other boundary intersections. Independent exact polytopes, rational critical algebra, symbolic local Jacobians and twelve reduced finite-field fibers in two coordinate models corroborate the deduction. Published inputs are standard toric intersection theory and the KM degree reduction. This resolves the Spin_10 generic-degree question left open in GEO-17/18. Higher-rank corrections require positive-dimensional boundary intersection theory; minimum Cayley degree, literature priority and external review remain separate. | [Degree proof and next goal](HALF_SPIN_DEGREE.md), [exact report](half-spin-degree-verification.json) |
| GEO-20 | For either half-spin Springer map of Spin_(2r), r>=3, the group, torus and adjoint-quotient generic degree is 2^(r-1)(r^2-3r-2)+4r. | Written characteristic-zero deformation proof: every facet stratum with k minus signs, l plus signs and f free coordinates contributes f!(k-1)(l-1); a separate order argument rules out deeper-face escapes. Summation gives the formula. Spin_12 has volume 1376, boundary correction 840 and degree 536. Four reduced finite-field fibers in two defining models, exact polytope and local algebra checks corroborate the proof; they do not prove its arbitrary-rank scope. Standard toric intersection and KM reductions are published inputs. Actual Spin lattices and even-rank kernels are retained. Novelty, external review, inverse-fiber presentations, branch loci and maximal finite target loci remain separate. | [Full rank proof and next goal](HALF_SPIN_RANK_DEGREES.md), [exact checks](half-spin-rank-degrees-verification.json) |
| GEO-21 | For a dominant logarithmic character gradient with interior origin, nonsingular proper-face zero sets give degree equal to normalized volume. Isolated Morse facet zeros contribute their reduced normal-equation orders, between one and primitive facet height; height one contributes one. | Explicit deductions from standard toric/local intersection theory, with hypotheses and proofs. Independent E6 orbit and facet enumeration rechecks the existing degree 1080. Five exact generic characteristic-zero rank-two fibers show degrees can differ with identical unweighted support, or with identical polytope and facet characters but different intermediate layers. Half-spin product and deeper-face hypotheses are audited separately; no universal positive-dimensional correction, new exceptional number, priority, external review or runtime API is claimed. | [General criteria, audit and transfer goal](GENERAL_CAYLEY_DEGREE.md), [exact checks](general-cayley-degree-verification.json) |
| GEO-22 | The E6 adjoint boundary correction 1890 equals 810 open-curve branches plus 1080 triple-point branches, with no branches approaching two-facet crossings. This gives root-torus degree 918 and simply connected degree 2754. | Separate written deformation deduction reproducing an existing repository degree, without using the Segre formula as input. Actual Q(E6) root/layer reconstruction verifies a degree-two facet cover and the stationary D5 middle layer. An all-orders unit combination excludes crossing limits. Fresh finite geometry, first-jet and local-algebra checks support the proof. Height-one product-stratum transfer and two-normal exclusion generalize under explicit hypotheses; no universal algorithm, new numerical degree, external review or priority claim. | [Deformation proof, scope and next goal](E6_ADJOINT_DEFORMATION.md), [exact checks](e6-adjoint-deformation-verification.json) |
| GEO-23 | The F4 minimal Springer map V(omega_4) has generic degree 96, equal to its torus and adjoint-quotient degrees. Its torus and quotient maps are finite flat of rank 96; the full group map has a positive-dimensional zero fiber. | Written characteristic-zero proof: 24 octahedral facets have no singular zero, all lower faces are simplices, and normalized volume in Q(F4)=P(F4) is 96. Independent highest-weight weights, determinant cones and four reduced original fibers in two models agree, including their multiplication characteristic polynomials. The odd-crosspolytope criterion has explicit coefficient restrictions. Finite flatness is a deduction from known properness and flatness theorems, not an assertion that all group fibers are finite. A noncentral involution gives a 16-dimensional collapsed conjugacy class. No novelty, external review or runtime API change. | [Proof, general criteria and next family](F4_MINIMAL_DEGREE.md), [exact checks](f4-minimal-degree-verification.json) |
| GEO-24 | For a minimal and b adjoint F4 summands, with nonnegative multiplicities and a+b>0, generic degree is 96 if b=0; for b>0 it is 240 at a=b, 336 at a=5b, and 384 otherwise. | Characteristic-zero written deduction: volume 384; 24 primitive-height-two facets with three or one Morse zeros at the exceptional ratios; stationary first normal layers give local length two and corrections 144 or 48. Every lower face is nondegenerate. Independent highest-weight characters, two lattice-volume constructions and twenty reduced original fibers in two models corroborate the formula; matching multiplication polynomials compare the same normalized targets. The height-two normal-jet lemma generalizes under stated hypotheses. Known toric/KM inputs, no novelty or external-review claim, no runtime API change. | [Family proof, hypotheses and next goal](F4_MIXTURE_DEGREES.md), [exact checks](f4-mixture-degree-verification.json) |
| GEO-25 | For a defining and b adjoint summands, SO_(2n+1) has degree 2^n for b=0; for b>0 its degree is 2^n(2^n-n), minus 2n binomial(n-1,k) when a=(4k-2n+1)b. Sp_(2n) has degree 2^n for b=0 and 4^n otherwise, with no correction. | All-rank characteristic-zero written deduction: height-one crosspolytope Morse zeros give the binomial corrections; every hypersimplex subface is nondegenerate; C face characters h_2 have no singular zeros. Explicit zero-fiber curves prove torus and quotient non-finiteness at every exceptional B ratio; elsewhere both are finite flat. Actual lattices give twice the B degree on Spin and half the pure-adjoint C degree on PSp. Independent highest-weight and geometry checks through rank six, sign counts through rank ten, 68 reduced fibers from two constructions over two primes, plus two isogeny controls corroborate the proof. Published root geometry and KM/toric inputs are separated from these deductions. No arbitrary-representation, novelty, external-review or runtime API claim. | [Full formulas, proof and next goal](BC_MIXTURE_DEGREES.md), [exact checks](bc-mixture-degrees-verification.json) |

| GEO-26 | Defining SL3 and Sp4 Springer maps on B=T U have explicit triangular root-coordinate formulas and complete fixed-t fiber classifications. SL3 never collapses along U. Sp4 collapses precisely on z1 z2=-1 or z1+z2=0, with affine-line fibers except for affine-plane fibers at their crossings with b=0. | Written characteristic-zero deduction and API. The crossing image is not closed; mixed ab terms retain rank three when b!=0. T-equivariance gives the general triangular leading factors q_alpha=e^alpha alpha(theta)/(e^alpha-1), with regular extension and q_alpha(1)=1. Independent all-variable full trace Gram solves in dimensions 8 and 10, symbolic stratum ranks and exact fiber parametrizations verify the implementation. Published trace-projection/equivariance/unipotent inputs are separated from the coordinate deductions. Rational point API; defining representations only. No full B/G differential, target branch-locus, external-review or novelty claim. | [Formulas, proof and API](BOREL_COORDINATES.md), [exact checks](borel-coordinates-verification.json) |

| GEO-27 | A conjugation-equivariant regular map G -> g is reconstructed on B=T U from its torus restriction and positive-root brackets by a height-triangular fixed-vector solve. For genuine Springer maps, the apparent root-character poles cancel. | Uniform characteristic-zero written deduction from equivariance and standard root-space theory, not a novelty claim. The generic recurrence uses N+1 formal coordinates and no matrices of the representation. Ready SL3/Sp4 adapters support named representations, supplied characters and torus maps; nine symbolic full-representation Gram solves and separate SL2/SL4 low-level checks agree. SL3 adjoint has ranks two/one at diag(1,-1,-1) according as b!=0/b=0. Sp4 omega_2 adds z1^2+1 and z2^2+1 to the vertical determinant. Custom-character positivity, arbitrary torus-input extension to G, full singular-fiber classifications and automatic all-type adapters are not certified. | [Theorem, API and exact examples](BOREL_RECONSTRUCTION.md), [independent verification](borel-reconstruction-verification.json) |

| GEO-28 | Automatic Chevalley data and the general character API reconstruct Borel Springer coordinates in finite irreducible types. Exact torus jets of precision H+1, where H is maximum positive-root height, recover every coordinate on root hypertori. | Written characteristic-zero precision proof and a sparse exact rational evaluator, retaining the simply connected weight lattice and simple-coroot output. Symbolic expansion is separately budgeted. Independent classical matrices cover A3/B3/C3/D4, a larger symmetric-square trace solve, fifteen exceptional adjoint traces, four exceptional minimal conjugation checks, and a dense 120-coordinate E8 identity-torus case. Exceptional checks share Sage Chevalley constants; no external-review, separate-CAS or novelty claim. Root factors reuse the geometry API. Singular-fiber/rank-stratum classification, other isogeny-form adapters and affine extensions are not supplied. | [Proof, conventions, API and next goal](ROOT_BOREL_API.md), [exact source-bound audit](root-borel-verification.json) |
| GEO-29 | At a centralizer normal form tz, the vertical Springer rank is dim([u,theta(tz)] + im d(theta restricted to tU_t)). Off all root hypertori it is constant on tU and counts nonzero root factors. Complete G2 minimal/adjoint rank rules follow. | Characteristic-zero written deduction from equivariance and a surjective conjugation/centralizer tangent map. The G2 classification uses full weight coordinates and normalized trace projection; it includes involutions, order-three points, the six extra adjoint zero-toral points, and all single-root curves. Exact symbolic traces in independently built seven-dimensional matrices and full adjoint matrices agree; minor ideals check every normal-form stratum. Shared Chevalley sign conventions are explicit. No novelty claim, full B/G derivative, fiber-scheme or branch-locus classification follows. The regular-torus rule evaluates h(t) without classifying its zero scheme. | [Theorem, full rank rules and next goal](G2_BOREL_RANK.md), [source-bound symbolic audit](g2-borel-rank-verification.json) |
| GEO-30 | Exterior-mixture translated Springer maps on SL_m have explicit central binomial coordinates. For even m at -I their order is m-1 minus the interpolation degree of the multiplicities. Every order 1,...,m-1, and the zero map, occurs in faithful representations. | Written arbitrary-rank proof using determinant differentiation, finite differences and the tensor square of the exterior algebra. General type A centralizer coefficients are twisted primitive trace indices divided by the quadratic index and k!. Published character/index theory supplies the inputs; no novelty claim. Independent wedge matrices check 140 trace moments, 203 cyclotomic central comparisons, 16 every-order witnesses, 45 symbolic SL4 tangent pairings and an explicit SL2 tensor square. Zero maps cannot occur within a nontrivial exterior direct sum itself. Irreducible central representations have order one; proper-centralizer branching remains the next question. | [Theorems, proofs and literature scope](TYPE_A_CHARACTER_DEGENERATION.md), [matrix audit](type-a-character-degeneration-verification.json) |
| GEO-31 | For every m>=2 the fixed irreducible exterior^m representation of SL_(2m) realizes every sl_m-equivariant nilpotent polynomial map, up to nonzero target scalar, as a full translated centralizer map at suitable noncentral semisimple points. | Written all-rank proof: invertible binomial transform and a finite discriminant exclusion give precisely S(GL_m x (C*)^m) centralizers. All orders 1,...,m-1 and the zero map occur. The zero case places a closed translated unipotent variety of dimension m^2-m in a full Springer fiber; component status is not established. The representation has finite kernel mu_m and nondegenerate trace form; faithful on its central quotient. Independent irreducible compound/wedge matrices verify 12 cases with 500 full ambient tangent pairings, plus 35 symbolic SL6 pairings. Published character and KM constructions are inputs; no priority claim, full ambient-fiber classification, generic-degree result or integral-image consequence. | [Realization theorem, proof and limits](IRREDUCIBLE_CENTRALIZER_REALIZATION.md), [independent matrix audit](irreducible-centralizer-realization-verification.json) |
| GEO-32 | In the middle-exterior zero model, the target-centralizer sweep C of t U(H) is a full Springer-fiber component. For even m, C=t U(H), dimension m^2-m, generic multiplicity one. For odd m, C is larger, dimension m^2-1, generic multiplicity two. | Written arbitrary-rank scheme proof: commutation confines the ambient fiber to the target centralizer; cyclic-block coefficient elimination yields the residual equations 1-s^(2m) and (s^m-1)^2. Completed local rings on the regular-unipotent locus are a power-series ring, or that ring with one square-zero variable. Independent actual exterior matrices check 5419 derivative pairings; polynomial ranks through m=6, curve identities through m=8 and cyclotomic collisions through m=16 agree. These are deductions from established inputs with unverified novelty. Other components and the scheme at nonregular points are not classified. | [Component and local-scheme theorem](MIDDLE_EXTERIOR_FIBER_COMPONENT.md), [independent audit](middle-exterior-fiber-component-verification.json) |
| GEO-33 | For each m>=1, the fixed irreducible primitive middle-exterior representation of Sp_(4m) realizes every odd nilpotent polynomial on sp_(2m), up to nonzero scalar, as a translated centralizer map with H=Sp_(2m) x (C*)^m. The zero case gives a closed 2m^2-dimensional subvariety in a Springer fiber. | Written all-rank proof from an invertible reciprocal coefficient pairing and a squarefree zero spectrum. Independent contraction-kernel representation matrices in dimensions 5 and 42 check 174 ambient trace pairings; exact coefficient checks through m=10. Classical character and nilpotent-map inputs are separated from the realization deduction. Novelty is unverified; the zero-model component is now handled separately in GEO-34. | [Symplectic realization proof](SYMPLECTIC_CENTRALIZER_REALIZATION.md), [independent audit](symplectic-centralizer-realization-verification.json) |
| GEO-34 | In the symplectic primitive middle-exterior zero model, C=Z_G(theta(t)).(t U(H)) is a full-fiber component of dimension dim Z_G(theta(t))-2m and generic multiplicity one for every m>=1. At the Sp_4 semisimple point the fiber has embedded nonreduced structure. | Written scheme-theoretic elimination using a unimodular mixed character pairing and known smoothness of the regular adjoint quotient. The theorem allows target collisions; exact checks through m=40 find none. Full ambient derivative ranks through m=4 and 1396 independent primitive trace pairings agree. The exact Sp_4 local ring is C[[x,y,z,w]]/(wx,wy,wz,x^2+yz-w^2), with w^2 nonzero, w^3=0 and reduced support the nilpotent cone. Ten symbolic primitive trace pairings independently confirm its input formula. Higher-rank singular reduced support is conjectural (OPEN-21); novelty is unverified. | [Component and singular-local proof](SYMPLECTIC_FIBER_COMPONENT.md), [independent audit](symplectic-fiber-component-verification.json) |
| GEO-35 | For semisimple target h, the full Springer fiber is the critical scheme on K=Z_G(h) of a character corrected by central logarithms. At a smooth adjoint-quotient point its completed local ring is a smooth factor times the quotient Jacobian algebra. Isolated critical points characterize collapsed quotient-fiber components and their Jacobian lengths give generic multiplicities. | Written type-independent proof from trace differentiation, centralizer containment and regular quotient theory. A linear-in-invariants elimination lemma reproves the A parity and C reducedness formulas. Exact tests include original tensor matrices, symbolic Sp_4 corrected potentials, SL_2 nonregular and PGL_2 ramification controls. The tensor scaling and defining SL_n baselines are already published in KM; arbitrary fixed-group multiplicity via smooth character levels is an elementary corollary using generally reducible representations. Nonsemisimple targets and irreducible-character classification are not settled; novelty is unverified. | [General theorem and criteria](GENERAL_CAYLEY_FIBER_CRITICAL.md), [independent checks](general-cayley-fiber-critical-verification.json) |
| GEO-36 | For every simply connected complex simple group, the regular zero fiber is the pullback of the critical scheme of its character polynomial in fundamental characters. Fundamental representations and their nontrivial direct sums have no regular zero-fiber points. Levi branching supplies explicit necessary target block bounds in A-D and for type A hook Schur modules. | Written deductions from Steinberg and trace differentiation; central isogeny descent requires the representation to descend. Central points of any nontrivial irreducible zero fiber are reduced isolated points. All-rank branching and elimination proofs, independently corroborated by 20 Weyl-character comparisons, 113 block derivatives, 78 hook expansions and endpoint controls. Necessary conditions are not sufficiency or a full-fiber classification; priority is unverified. | [Theorems 1-3 and Corollary 5](SIMPLE_GROUP_CAYLEY_BRANCHING.md), [exact checks](simple-group-cayley-branching-verification.json) |
| GEO-37 | For exterior^k of SL_(2k), over any semisimple target with centralizer S(GL_k x product GL_(r_j)), sum r_j=k, the components meeting the regular locus have dimension k^2-k+sum r_j(r_j-1). There are 2 M components of multiplicity one unless 1+I^2 lambda^2=0, when there are M of multiplicity two; M=k!/(product r_j!), I=binomial(2k-2,k-1), lambda the eigenvalue of multiplicity k. | Written all-rank proof by exact character elimination to D^2+2I lambda D-1=0 and root assignments modulo within-block permutations. Every listed quotient point lifts to a regular fiber point; isolated critical points give full-fiber components. Original exterior matrices check 270 trace pairings in SL_4/SL_6 across both regimes and all remaining target multiplicity partitions. Root assignments are independently enumerated through k=7, with symbolic quadratic checks through k=14. Not a generic-degree formula or a classification of nonregular components or target multiplicities all below k; novelty is unverified. | [Theorem 4 and proof](SIMPLE_GROUP_CAYLEY_BRANCHING.md#4-a-whole-target-stratum-for-middle-exterior-powers), [exact checks](simple-group-cayley-branching-verification.json) |
| GEO-38 | For V_(omega_(2m)) of Sp_(4m), every semisimple target with kernel dimension 2m and centralizer Sp_(2m) x product GL_(r_j) has exactly 2^m m!/(product r_j!) full-fiber components meeting G_reg. Their dimension is 2m^2+sum r_j(r_j-1), and every generic multiplicity is one. | Written all-rank proof: first-block derivatives force the squarefree spectrum Q_0=1+z^2+...+z^(2m); the perfect mixed pairing solves all remaining quotient coordinates, and signed assignments give the count. Includes arbitrary collisions among nonzero target pairs. Original primitive matrices verify all 14 quotient assignments at m=1,2 with 452 Lie trace pairings; signed assignments independently enumerated through m=5. No exceptional double-component parameter within these strata. Nonregular components/embedded structure, PSp component counts and generic degrees are outside scope; novelty unverified. | [Theorem 2 and proof](SYMPLECTIC_TARGET_STRATA.md#2-all-even-rank-equality-strata), [independent checks](symplectic-target-strata-verification.json) |
| GEO-39 | For V_(omega_n) of Sp_(2n), a semisimple image of a regular element has kernel dimension at most 2 floor(n/2). At n=2m+1, kernel dimension 2m and distinct nonzero target pairs, the exact transverse problem is the one-variable potential t-2 I_n sum lambda_i log beta_i(t), with source eigenvalues specified by Q_t. | Written triangular first-block coefficient proof, including the unit ideal when the zero-block rank exceeds the complement rank. Odd-rank elimination leaves one parameter; its critical root counts and multiplicities are not yet classified. 136 exact ideal comparisons, odd/even coefficient identities through m=16, four Weyl-character comparisons and two original Sp_6 primitive checks (42 Lie pairings) corroborate the deductions. Sign convention Q_t(z)=product(1+beta_i z)(1+beta_i^(-1) z) checked independently. No assertion that the kernel bound is sufficient in odd rank; novelty unverified. | [Kernel bound and odd residual equation](SYMPLECTIC_TARGET_STRATA.md), [independent checks](symplectic-target-strata-verification.json) |
| GEO-40 | For the fundamental spin representation of Spin_(2n+1), every nonzero rank-two semisimple vector target has nonempty smooth regular fiber of dimension n(2n-3), with excess n-2 over dim Z_G(h)-n. Thus generic isolated nondegenerate quotient-critical points fail for fundamental, even minuscule, representations when n>=3. | Written all-rank proof: standard Levi branching gives (z+z^(-1))y; the corrected potential has ideal (z^2+1,2y+2^n lambda z), with n-2 free quotient coordinates and normal Hessian determinant -4. A general unused-coordinate criterion explains excess. Original Clifford checks verify 244 trace equations, 9,724 differential entries and centralizers in ranks 2..5; highest-weight characters checked through rank 7. This refutes the dimension assertion, not generic reducedness. No nonregular classification or novelty claim. | [Proof and scope](SPIN_FIBER_EXCESS.md), [independent checks](spin-fiber-excess-verification.json) |
| GEO-41 | If a representation character restricts to a Levi central cover as a(z)+sum x_i f_i(z), jointly affine in all semisimple fundamental characters x_i, the regular Springer fiber over generic central targets is smooth, possibly empty. On a coefficient-zero component of codimension q its dimension is dim K-rank G+ell-q, with ell the semisimple Levi rank. | Written proof: exact gradient incidence, Jacobian dimension bound excluding nonsmooth coefficient points, then classical generic smoothness. The quotient critical locus is Morse-Bott. Neither reducedness nor smoothness of the entire coefficient scheme is assumed. Affinity, actual character lattice and central isogeny must be checked; no claim for all fundamental representations or nonregular strata. Standard tools and logarithmic-critical-point literature are identified; novelty unverified. | [Theorem and proof](AFFINE_BRANCHING_FIBERS.md), [symbolic controls](affine-branching-fibers-verification.json) |
| GEO-42 | Generic regular Springer fibers are empty or smooth of dimension m(m-1) for exterior^k of SL_N over a single repeated eigenvalue block of size m<=min(k,N-k), and of dimension 2p^2 for V_(omega_n) of Sp_(2n) over zero blocks 2p with p<=floor(n/2) and distinct nonzero pairs. | Uniform deduction from GEO-41: coefficient equations have codimension ell using finite symmetric/signed-symmetric torus quotients and the height bound. This adds generic reducedness for arbitrary permitted symplectic zero blocks, including odd-rank boundary strata; all-target counts and exceptional values remain stronger separate results only where already proved. 158 A identities, 78 C ideal checks and 17 independent weight/differential checks. Nonemptiness in all admissible cases, component counts and repeated nonzero pairs are not settled by this argument. | [A/C corollaries](AFFINE_BRANCHING_FIBERS.md#3-uniform-applications), [independent checks](affine-branching-fibers-verification.json) |
| GEO-43 | A representation has jointly affine Levi branching exactly when each derived-Levi constituent is trivial or fundamental on exactly one simple factor. Complete block formulas classify every fundamental representation and proper Levi in types A-D in all ranks, including a D4 half-spin exception. | Written proof from exterior, primitive exterior and spin branching, plus a general extremal-weight obstruction. 2,453 full-character restriction comparisons through rank six support the all-rank argument. The central cover and actual representation are fixed. This classifies the hypothesis of GEO-41, not fiber singularities; standard inputs, novelty unverified. | [Criteria and classical proof](AFFINE_BRANCHING_CLASSIFICATION.md), [verification](affine-branching-classification-verification.json) |
| GEO-44 | Complete affine-branching classification for all exceptional fundamental representations and proper standard Levis: 133 affine and 3,240 nonaffine pairs, out of 3,373. | Finite proof: strict inherited-metric norm gaps for all 106 positive non-torus pairs, automatic 27 torus pairs, and explicit Levi-dominant extremal Weyl-word obstructions for every negative pair. Independent Sage-free rational checks verify every certificate and exhaustive coverage; 1,462 full-character restrictions and three native branching identities corroborate the result. No extrapolation to other highest weights, no novelty claim, and no implication that nonaffine fibers are singular. | [Complete table and proof](AFFINE_BRANCHING_CLASSIFICATION.md), [independent audit](affine-branching-classification-audit.json) |
| GEO-45 | Every restricted character quadratic in semisimple fundamental characters has generic smooth, possibly empty, regular Springer fibers. No constant-rank hypothesis is needed. A contributing incidence component of generic matrix rank k and parameter-image codimension q has dimension dim K-rank G+ell-k-q. | Written proof excludes nonsmooth incidence points by an exact mixed-derivative dimension bound, then applies classical generic smoothness. Includes rank-changing loci and recovers GEO-41 at Q=0. Eight exact scheme controls include contributing rank drops, nonreduced incidence, free directions and a persistent cubic double structure; the cubic control is not an actual character. Characteristic zero, actual central cover and trace normalization are fixed. Novelty unverified. | [Theorem and proof audit](QUADRATIC_BRANCHING_FIBERS.md), [exact scheme checks](quadratic-branching-fibers-verification.json) |
| GEO-46 | For SL_N adjoint and a proper target Levi, the generic regular fiber is nonempty exactly when all eigenvalue blocks have size at most two and at least one singleton. With t double blocks it is smooth of pure dimension 2t. Excluded block patterns have empty regular part for every target with that centralizer. | All-rank proof from chi_Ad=tr(g)tr(g inverse)-1, rank at most two, and an explicit dominant target parametrization. Larger blocks and all-double-block patterns force target zero at regular source points. Independent Ad/ad matrix audit verifies 865 trace-form, 142 Springer trace and 2,882 full differential pairings at eight points, including a nonsemisimple regular source. The adjoint is not fundamental for N>=3; whole-fiber emptiness, counts and exceptional target equations are not claimed. | [All-rank theorem](QUADRATIC_BRANCHING_FIBERS.md), [original matrix audit](type-a-adjoint-fibers-audit.json) |
| GEO-47 | Classical adjoint quadratic branching holds for every type C Levi; in B the only excluded family has residual rank one and a GL block of size at least two; in D it has residual rank two and such a block. Every covered pair has generic smooth or empty regular Springer fibers. | Written tensor-square proof retaining central characters, independently checked by 347 root-restriction polynomials through rank six, including 37 cubic exclusions. Small residual vector characters explain the exceptions. Adjoint is fundamental in B at rank>=3 and D at rank>=4. This quadratic-coverage checkpoint is extended geometrically by GEO-48/49; cubic exclusions are not singularity counterexamples. | [Classical transfer](QUADRATIC_BRANCHING_FIBERS.md), [root character checks](quadratic-branching-fibers-verification.json) |
| GEO-48 | For every classical simple simply connected G, its adjoint Springer map and every proper Levi K, the regular fiber over generic central targets is smooth or empty, including the residual B1 and D2 cubic families. More generally, a potential P(x,z)+sum A_i(x,z)y_i^2, with P quadratic and A_i affine in x, has this property when the critical locus with y_i=A_i=0 has nondense target image. | Written square-substitution proof retains the scheme and treats ramification explicitly. The adjoint cubic bad loci force defining trace T=+/-2; the quartic spectral lemma and trace identity rule out dominant bad components in every rank. Bounded checks include a persistent nonreduced counterexample when the branch condition fails and independent torus-weight character identities. Not an arbitrary-representation or exceptional-group theorem; novelty unverified. | [Criterion and all-rank proof](CLASSICAL_ADJOINT_FIBERS.md), [source-bound audit](classical-adjoint-fibers-verification.json) |
| GEO-49 | Every nonempty generic regular classical adjoint Springer fiber has pure dimension dim K-rank G. In B/C/D generic nonemptiness is equivalent to all GL blocks having size <=4 and residual rank m<=2/1/3, respectively (D_n, n>=4; absorb SO2 into GL1). A failed bound excludes regular points for every target in that centralizer stratum. Together with GEO-46 this completes all classical adjoint cases. | Written quartic spectral proof excludes positive-dimensional generic quotient fibers. Necessary residual bounds have independent Jordan-form and character proofs. A zero-target deformation with nonzero trace derivative proves sufficiency for every allowed mixed block pattern; low-rank D3 exceptions are handled in type A. Four independent tensor-square matrix controls check 1,425 trace-form, 69 Springer trace and 1,425 differential pairings, including a regular unipotent input. Symbolic deformation identities replace a rank sweep. Whole fibers, special targets, orbit counts and originality remain separate. | [Theorems and deformation proof](CLASSICAL_ADJOINT_FIBERS.md), [independent matrix and symbolic audit](classical-adjoint-fibers-verification.json) |
| GEO-50 | If a simple factor S of a Levi K has a fundamental adjoint highest root of maximal ambient root length, then the adjoint Springer fiber has no regular points over any target with centralizer K. In simply laced G this excludes every Levi containing D_m (m>=4) or an E-type factor, including disconnected derived Levis. | Written projection-norm and triangular character proof: external S-constituents cannot involve its adjoint fundamental coordinate, whose derivative is therefore 1. Applies also to ambient-long B_m (m>=3) factors, including B3 in F4. Sufficient obstruction, not a classification of the remaining A-type factors or a whole-fiber emptiness assertion. Standard root/character inputs; priority unverified. | [Root-length obstruction](EXCEPTIONAL_ADJOINT_CONTACT_FIBERS.md#2-a-root-length-obstruction-for-levi-factors) |
| GEO-51 | Linear coupling P(v)+a(z)y+q(z), with simple nonzero roots of a, transfers Crit(P) exactly to the quotient-critical scheme. Applied to the published contact gradings, E6/A5 has actual quotient scheme A^2 and nonempty smooth regular fibers of dimension 32 for every nonzero central target; F4/C3, E7/D6 and E8/E7 have empty regular parts. G2/A1 has nonempty smooth generic regular fibers of dimension two. | Written scheme elimination retains multiplicities and performs the central mu2 descent. The E6 dimension exceeds dim K-rank G by two, refuting an unchanged exceptional extension of GEO-49, not generic smoothness. Five graded module decompositions independently reconstructed from Cartan reflections and exterior/spin/minuscule models; two exact root-basis evaluations give E6 differential rank 46 and kernel 32. Generic G2 assertions have exact ideal checks. No all-Levi exceptional classification, component count for G2, whole-fiber assertion or priority claim. | [Transfer and contact-fiber theorems](EXCEPTIONAL_ADJOINT_CONTACT_FIBERS.md), [Sage verification](exceptional-adjoint-contact-verification.json), [independent native audit](exceptional-adjoint-contact-audit.json) |
| GEO-52 | Every monomial in a central-charge coefficient satisfies norm(mu)^2+norm(gamma)^2<=R^2. In simply laced groups R^2<3/2 forces all Levi restrictions to be jointly quadratic, hence generic regular fibers are smooth or empty. This applies to both E6 minimal 27-dimensional representations. | Written weight-convexity and triangular-inversion deduction extending the earlier affine norm gap. The all-Levi consequence uses the quadratic theorem, not a 63-case table. Nonemptiness and excess remain separate; the E7 minimal norm equals 3/2, so the strict criterion does not decide it. Novelty unverified. | [Norm budget and minimal-representation corollary](BRANCHING_NORM_FIBERS.md#2-a-charge-sensitive-character-degree-bound) |
| GEO-53 | For simply laced adjoint maps with all-A derived Levi, every external character term uses distinct factors and has degree at most three; a cubic term must involve A1. Thus at most two factors, or no A1, implies quadraticity and generic regular-fiber smoothness. | Written root-norm proof with the explicit all-rank A fundamental-weight Gram formula. Combined with GEO-50, the remaining simply laced adjoint smoothness question concerns actual cubic couplings on at least three A-factors including A1. This is not a nonemptiness/dimension classification. Three E6 mechanism tests retain central charges; the two initially unresolved cubic mechanisms are now settled by GEO-55/56. | [Branching shape theorem](BRANCHING_NORM_FIBERS.md#3-the-adjoint-cubic-obstruction-has-a-restricted-shape), [exact checks](branching-norm-fibers-verification.json) |
| GEO-54 | A potential sum a_i b_i+(y^2+S(z)y)(1-sum u_j v_j), with free coordinates allowed, reduces exactly over nonzero targets to D(-S^2/4)=c. Positive Laurent coefficients with spanning exponents ensure dominance. E6/A2+A1+A2 satisfies this form and has two generic regular K-orbits of dimension 14. | Written scheme elimination, including possible free directions; no radicals or discarded rank-drop locus. The actual E6 central quotient is 3w^2+2cw-3=0, c=144t, after mu6 descent. At c^2+9=0 it is nonreduced. Independent original-root trace calculation gives rank 64 and kernel 14; native character reconstruction and an F_1009 point corroborate. Nonzero-target and regular-source restrictions are essential. No whole-fiber, all-exceptional, or priority claim. | [Suspension and E6 application](BRANCHING_NORM_FIBERS.md#4-an-exact-suspension-transfer-beyond-quadratic-characters), [native audit](branching-norm-fibers-audit.json) |
| GEO-55 | A product of quadratic character factors x_i(x_i+S_i(z_i)) reduces exactly, over targets with every block nonzero, to the torus potential kappa*(-1/4)^m product S_i^2. Applied to the specified E6 A1^2+A2 refinement, generic regular fibers are nonempty smooth of pure dimension 10. | Written scheme elimination by units, with no radicals. A positive-coefficient spanning-support criterion for the full product gives dominance; separate support tests on individual factors would not suffice. The original character matches the common three-pair polynomial charge by charge. Finite central cover degree 12 is retained. Independent native exact ideals and original-root differentials corroborate; no generic orbit count, whole-fiber or priority claim. | [Product transfer and E6 application](CUBIC_LEVI_REFINEMENTS.md#2-exact-transfer-for-products-of-quadratic-factors), [verification](cubic-levi-refinements-verification.json) |
| GEO-56 | A Fricke relative critical algebra with controlled boundary gives generic smooth finite quotient fibers. The specified E6 A1^3 refinement satisfies the criterion, so its generic regular adjoint Springer fibers are nonempty smooth of pure dimension 6. | Universal monic Groebner basis proves rank-five freeness over central parameters, not a Springer degree. At the vanishing cubic coefficient, the rank-two critical value is constant and its target image lies in a line; rank-one strata have total dimension two. A full Hessian witness proves dominance in characteristic zero. Independent S-pair checks and root evaluation give differential rank 72, kernel 6. Finite central cover degree 24 is retained. This closes all three original cubic mechanism tests, not all exceptional embeddings; novelty unverified. | [Fricke criterion and boundary proof](CUBIC_LEVI_REFINEMENTS.md#3-a-finite-fricke-critical-algebra-and-a-boundary-criterion), [native audit](cubic-levi-refinements-audit.json) |
| GEO-57 | For g(x,z)+u^t(A(z)+xB(z))v, semisimple spectral splitting, nonpersistent stationary-eigenvalue collisions and a nondominant boundary image imply smooth generic critical fibers. Dominant scalar branches give quotient dimensions zero or 2d-1 for an eigenvalue block of rank d; free variables add their dimension. | Written arbitrary-size scheme proof, including collision-image exclusion and exact original target derivatives. A charge-preserving bipartite support test recognizes the shape but does not certify all hypotheses. Applied to the existing E6 A2+A1+A2 case, the two eigenvalue critical values are constant and the boundary target is zero; no new exceptional embedding is claimed. Independent Sage/SymPy exact ideals corroborate. Actual group fibers add dim K-rank G and descend through the central cover. Novelty unverified. | [Spectral theorem and proof](SPECTRAL_BRANCHING_FIBERS.md#2-spectral-theorem-and-its-exact-hypotheses), [independent audit](spectral-branching-audit.json) |
| GEO-58 | For simply laced simple G, an all-A proper Levi with a distinguished A1 and another derived factor has the original-fundamental-coordinate pair-pencil adjoint shape only for E6 omitting node 4. | Written omitted-node incidence argument across A/D in every rank and the three E diagrams. The ambient highest root forces a forbidden lone leaf character in the E7/E8 candidates. This class therefore inherits the known E6 noncollision and boundary result; it is not a new broad family. Arbitrary affine changes and other representations are not classified. Independent diagram/root checks corroborate. Priority unverified. | [Scope theorem](ADJOINT_PENCIL_SCOPE.md#1-the-original-coordinate-pencil-is-more-restrictive-than-expected), [audit](adjoint-pencil-scope-audit.json) |
| GEO-59 | A Laurent-unit linear multiplier can be eliminated with its paired variable, preserving the exact critical scheme. An anchored product (x^2-delta)(y^2+Sy) reduces on nonzero targets to D(delta*S^2/4)=c. For E7 adjoint, Levi omitting node 4, these give the actual quotient 3W^2-cW-3=0 with c=432t. | Written chain-rule and unit-cancellation proof. For c!=0 and c^2+36!=0 there are two regular K-orbits, each smooth of dimension 20; at c^2+36=0 the quotient is a double point. Full charge reconstruction, the central mu12 action and original derivatives are independently checked. A finite-field original-root point has rank 113 and kernel 20 and only corroborates the characteristic-zero proof. No whole-fiber, full-map generic-degree, all-exceptional or priority claim. | [Multiplier and E7 theorem](ADJOINT_PENCIL_SCOPE.md#2-linear-character-terms-can-impose-useful-constraints), [verification](adjoint-pencil-scope-verification.json) |
| GEO-60 | Simultaneous linear multipliers with a Laurent-unit constraint determinant admit exact critical-scheme elimination, including original central target derivatives and compatible finite central descent. Single-monomial coefficient matrices with a unique perfect matching satisfy this condition. | Written arbitrary-size chain-rule and determinant proof. The research helper checks the shape and Laurent-unit condition and rejects nonunit determinants rather than remove their boundary. This is sufficient, not a classification of all possible eliminations. The residual potential still determines geometry. | [Theorem 1 and branching criterion](MULTIPLIER_BRANCHING_FIBERS.md#1-exact-simultaneous-elimination), [verification](multiplier-branching-verification.json) |
| GEO-61 | For residual potential A(x^2)+x B(x^2)(z^m+z^-m), B squarefree with B(0)!=0 and gcd(A',B+2YB')=1, the nonzero-target critical quotient by the specified mu_(2m) action has an explicit polynomial presentation, finite flat of degree max(2 deg A+2 deg B,4 deg B+1), and is generically etale. | Written scheme inverse and finite-etale torsor proof; A is nonconstant. The representation application requires an exact reduction and identification of the full central action. Arbitrary A,B are not claimed to be characters. The degree counts regular Levi orbits when applicable, not full-map Springer degree. | [Theorem 2](MULTIPLIER_BRANCHING_FIBERS.md#2-a-general-one-variable-quotient-theorem), [native audit](multiplier-branching-audit.json) |
| GEO-62 | For E8 adjoint, Levi omitting Bourbaki node 4 (A2+A1+A4), every nonzero central target has the exact length-six critical quotient of Theorem 3, c=1800t. Generic targets have six smooth regular K-orbits of dimension 28. Exactly ten nonzero targets have one double and four simple quotient points. | Two unit constraints and paired elimination prove the residual quartic. Both root reconstruction routes agree; universal nonzero-target ideal equality retains the exceptional nilpotents. A 240-root finite-field check gives rank 220 and kernel 28. No zero-target, whole-fiber, all-Levi, full-map degree or priority claim. | [E8 theorem](MULTIPLIER_BRANCHING_FIBERS.md#3-the-e8-adjoint-application), [verification](multiplier-branching-verification.json), [audit](multiplier-branching-audit.json) |
| GEO-63 | For simply laced adjoint branching to an all-A Levi, any A_m factor of rank at least two has a globally eliminable endpoint-character pair; A1 admits square completion. The residual has degree at most four with quartic part a product of two quadratics, or a square. | Uniform written consequence of GEO-53 and the chain rule, retaining all central targets and central descent. Middle characters of the selected A_m factor remain linear. A nonempty original-coordinate unit-multiplier system exists exactly when a rank-at-least-two A-factor is present. Residual smoothness does not follow from this reduction alone. | [Uniform reduction](EXCEPTIONAL_QUARTIC_REDUCTION.md#1-setup-and-the-uniform-reduction) |
| GEO-64 | Complete first-step unit-multiplier classification for all 136 cubic all-A standard Levis in E6/E7/E8. Maximal system sizes are 0 in 45 cases, 1 in 85, and 2 in 6; the size-two cases have type A1+A2+A3 or A1+A2+A4. Canonical reductions leave quartics in at most four affine variables. | Exhaustive finite proof over all 445 proper standard subsets: 420 all-A, of which 284 quadratic and 136 cubic. Independent root/subset reconstruction, symbolic determinants and original-derivative checks cover every case. No assertion about arbitrary coordinate changes, maximal recursive elimination or generic smoothness of all residuals. | [Finite classification](EXCEPTIONAL_QUARTIC_REDUCTION.md#2-complete-first-step-classification-in-e6-e7-and-e8), [verification](unit-constraint-classification-verification.json), [audit](unit-constraint-classification-audit.json) |
| GEO-65 | For simply connected complex E6, theta_Ad has smooth, possibly empty, regular-source fibers over a dense open subset of the central targets with any specified proper Levi centralizer. The cubic A1^3, A1^2+A2 and A1+A2^2 cases are nonempty of dimensions 6, 10 and 14. | Combines GEO-45, the D-factor obstruction and GEO-54/55/56 with explicit checked Weyl words covering all eleven cubic embeddings. Thus all 63 proper standard Levis, and their conjugates, are covered. Genericity is per centralizer stratum; zero target, whole fibers, universal nonemptiness, other groups and priority remain separate. | [E6 completion](EXCEPTIONAL_QUARTIC_REDUCTION.md#3-all-proper-e6-adjoint-levi-strata-a-geometric-consequence), [Weyl certificates](unit-constraint-classification-verification.json) |
| GEO-66 | The 32 cubic all-A standard E7 Levis form exactly seven Weyl classes, each with a representative refining the node-4 maximal Levi A2+A1+A3. | Full root-subsystem orbit enumeration and 32 explicit words, independently rechecked in different root coordinates. Class sizes among standard embeddings are 10,12,3,2,1,3,1. Equal abstract types are justified by actual conjugacy certificates here; refinement does not automatically transfer smoothness. | [Complete grouping](E7_MULTIPLIER_BOUNDARY.md#1-precise-progress), [verification](e7-multiplier-boundary-verification.json), [audit](e7-multiplier-boundary-audit.json) |
| GEO-67 | For psi=(1-y^2)Q(x,z)+v(Ax+B)+C on a torus of dimension at least two, a controlled nonunit multiplier reduces generic critical fibers to D K=c, with K=Q(-B/A,z). They are smooth finite, possibly empty, and nonempty if D K is dominant. | A is nonzero, C constant, K nonzero; every component of its zero divisor off A=0 must be a translated codimension-one subtorus, and the full relative-critical boundary over A=0 must have nondense target image. Exact scheme elimination and fixed annihilator lines exclude the two boundaries. An invertible logarithmic Hessian proves dominance. Conditional theorem; no unrestricted quartic or global finiteness claim, and priority unverified. | [Theorem 2 and proof](E7_MULTIPLIER_BOUNDARY.md#2-a-general-transfer-with-a-nonunit-multiplier) |
| GEO-68 | For E7 adjoint and Levi type A3+A1+A1, generic central targets with that centralizer have nonempty smooth regular-source Springer fibers of pure dimension 16. | Applies GEO-67 with K=(R^2-1)(R^2-S^2)/R^2, R=r+r^-1, S=t+t^-1. The nonunit boundary has dimension one against two target parameters; the zero divisor has fixed subtorus normals. Exact logarithmic Hessian determinant -9125752/16875 proves dominance. Weyl transfer covers all three embeddings. E7 coverage becomes 99/127, with five cubic classes (28 embeddings) still open. No orbit count, full-map degree or novelty claim. | [E7 application and normalization](E7_MULTIPLIER_BOUNDARY.md#3-the-e7-character-and-exact-reduction), [independent audit](e7-multiplier-boundary-audit.json) |
| GEO-69 | Symmetric quadratic character pencils g(x,z)+(1/2)u^t Q(x,z)u have smooth finite generic critical fibers under explicit collision and lower-rank dimension bounds. | Q is symmetric affine in x; g is quadratic in x with unit leading coefficient. With d=det Q and e=g_x, require dim V(d,e)<s, dim V(d,d_x,e)+1<s, and dimension of the full low-rank critical locus <s. Scheme-preserving congruence controls corank one, and the bounds exclude every other bad target image. No invertible Q_1 or global eigensplitting is needed. Dominance of the ordinary gradient gives nonemptiness. This is a conditional general criterion, not an unrestricted pencil theorem; priority unverified. | [Theorem 1 and proof](E7_SYMMETRIC_PENCIL.md#1-a-criterion-retaining-all-rank-strata) |
| GEO-70 | For E7 adjoint and Levi type A1^4, generic central targets with that centralizer have nonempty smooth regular-source fibers of pure dimension 8. | Both standard embeddings 1257 and 2357 are covered. The full character has a symmetric three-by-three pencil over three independent trace parameters. Exact collision-polynomial coprimality and a four-curve description of the normalized rank-one base prove GEO-69's bounds. The ordinary logarithmic Hessian is -24 times the identity. Independent root, polynomial and normalization audits pass. E7 coverage at that stage was 101/127, leaving four cubic families with 26 embeddings. No generic-degree or novelty claim. | [E7 theorem](E7_SYMMETRIC_PENCIL.md#2-the-complete-a14-e7-family), [verification](e7-symmetric-pencil-verification.json), [native audit](e7-symmetric-pencil-audit.json) |
| GEO-71 | A relative-critical scheme for phi=a(y,z)x^2+b(y,z)x+c(y,z) has smooth finite generic fibers over any s-dimensional affine target if a,b are coprime, P=4a^2 c_y-2ab b_y+b^2 a_y is nonzero and squarefree off a=0, and dim V(a,b,a_y,b_y,c_y)<=s-2. | The base is a product of affine spaces and tori of dimension s>=2 over C. Exact elimination identifies the a-nonzero locus with a reduced hypersurface; the boundary has dimension at most s-1. Dominance is additional for nonemptiness. Finite trace covers require a separate nondense-image proof for their ramification locus. Standard hypersurface and generic-smoothness inputs; sufficient criterion, not an unrestricted character classification or novelty claim. | [Theorem 1 and proof](BINARY_BRANCHING_FIBERS.md#1-a-common-criterion) |
| GEO-72 | For the E7 adjoint Springer map, the cubic A1^3 and A2+A1^2 Weyl families have nonempty smooth generic regular-source fibers of pure dimensions 6 and 10. | Simply connected complex E7, trace normalization, generic central targets with the stated Levi centralizer. Seeds 125 and 1235 cover ten and twelve standard embeddings, respectively. Root characters, primitive squarefree degree-five elimination polynomials, all boundary bounds, original central derivatives and logarithmic Hessians verify GEO-71. Independent Sage and native Cartan/SymPy audits pass. Coverage becomes 123/127; A2^2+A1 (three) and A2+A1^3 (one) remain. No claim about nonregular fibers, full-map degree, the all-simple conjecture or literature priority. | [Theorems 2 and 3](BINARY_BRANCHING_FIBERS.md), [verification](binary-branching-verification.json), [native audit](binary-branching-audit.json) |
| GEO-73 | Uniform central rigidity: the representation character is constant on every reduced irreducible component of a semisimple Springer fiber, and its Levi-abelianization image lies in a coset of the subtorus defined by integer target relations. Outside finitely many rational target hyperplanes that image is finite; in central dimension one it is finite for every nonzero target. The finite Artinian image splits the actual fiber into finitely many pieces retaining nilpotents. | Connected complex reductive G, rational rho with nondegenerate trace form, semisimple h with fixed Levi centralizer K; actual character/cocharacter lattices of K/[K,K]. Includes nonregular source points. Written residue/constructibility proof, independent generic isotropic-image proof, exact controls. Constancy is only on reductions; finite scheme images do not imply finite morphisms, reducedness, smoothness or effective hyperplane lists. Standard-input deduction; no novelty claim and no new Levi coverage. | [Theorem and two proof routes](CENTRAL_RIGIDITY_FIBERS.md), [exact audit](central-rigidity-audit.json) |
| GEO-74 | Uniform adjoint cubic coefficients: mixed-factor cubics have one Laurent-unit coefficient; A1-triple cubics have primitive independent coefficients q+q^(-1), attached to D4 subsystems and isolated A1 factors of the derived-Levi centralizer. The full character has a unit quadratic term in each u=q+q^(-1). On centralizer-exact fibers, the corresponding q-to-u maps are etale and the target equations admit an explicit inverse-preserving scheme elimination. | Simply laced simple simply connected G, adjoint representation, proper all-A Levi. Written root-length/string/integrality proof in arbitrary rank; direct root reconstruction corroborates the existing 136 exceptional cubic records independently of character-polynomial inversion. Retains finite central descent and nilpotents. G2/F4 and generic smoothness of the remaining coupled equations are not established. No new Levi coverage or priority claim. | [Uniform theorem and proof](UNIFORM_ADJOINT_PROOF_TARGET.md), [direct-root audit](cubic-root-coefficients-audit.json) |
| GEO-75 | Every external nonlinear adjoint coefficient for a proper all-A Levi in simply laced G is a standard A-type character with a central twist, a D-type vector character, a unit or an inverse-character pair. Their root factors are isolated in the derived-Levi centralizer. Centralizer root functions e^beta-1 are units on actual centralizer-exact fibers. In common centralizer character coordinates all nonlinear coefficients are units times coordinates, squarefree two-coordinate products or central binomials. Every simultaneous nonlinear-coefficient zero scheme on this open is reduced, etale locally a coordinate-subspace union over a smooth torus coset. | Uniform root-pairing/equivariance proof using Steinberg's quotient and squarefree monomial ideals. Native root reconstruction checks 1,036 coefficient weight sets in 136 existing records and common coordinate frames. A subsequent exact control doubles only an actual model's linear coefficient: identical nonlinear data then coexist with generic nonreduced fibers for an honest reductive-Levi representation. This is not an adjoint counterexample. The mod-2 nonresonance lemma has restricted pencil hypotheses. No general rank bound, new coverage, integral splitting or priority claim follows. | [Theorem, failed rank inference and remaining gap](UNIFORM_ADJOINT_PROOF_TARGET.md), [root and local-algebra audit](cubic-root-coefficients-audit.json) |
| GEO-76 | Every external cubic in a simply laced adjoint restriction to a proper all-A Levi uses endpoint weights on A1,A1,A_m or A1,A2,A_m (2<=m<=4). The coupled simple roots together with minus a constituent-highest ambient root form D_(m+3) or E_(m+4), respectively. Every carrier root occurs once in the full adjoint character. | Arbitrary-rank deduction from the earlier norm budget and standard root-subsystem/Dynkin theory. Native weight and Sage root-lattice checks agree on 386 highest roots in the existing 136 records. Does not decompose overlapping carriers, force squarefree Schur pencils, prove a new smoothness family, or establish novelty. | [Proof and exact remaining implication](UNIFORM_ADJOINT_PROOF_TARGET.md#path-1-the-root-subsystem-supporting-each-cubic-interaction), [native audit](adjoint-proof-paths-audit.json), [Sage check](adjoint-proof-paths-verification.json) |
| GEO-77 | For every Laurent-polynomial potential on A^ell times (C*)^s, singular incidence points that are smooth in their actual fixed-central-parameter critical fiber have target image of dimension less than s. Thus generic nonsmooth target fibers can occur only at points singular both in the incidence and in the relative critical fiber. | Written rank proof using flatness stratification, symmetry of the affine Hessian, and characteristic-zero image dimensions. Covers positive and varying excess without assuming a regular sequence or deleting coefficient-zero source strata. Exact E6 excess, Sp4 special-target, altered-Levi nilpotent and reduced three-axis controls. The remaining adjoint-specific bad-image bound is unproved; standard-input deduction, no novelty or new Levi coverage claim. | [Theorem and proof](UNIFORM_ADJOINT_PROOF_TARGET.md#paths-2-and-3-smooth-relative-critical-fibers-cannot-cause-a-dominant-bad-image), [native audit](adjoint-proof-paths-audit.json), [Sage check](adjoint-proof-paths-verification.json) |
| GEO-78 | For f=(1-sum u_i v_i)(x^2-delta(z))+Q(z), delta a nonzero Laurent polynomial on an s-dimensional torus, the entire singular-incidence image is contained in DQ(V(delta)) union (DQ-Ddelta)(V(delta)); its closure has dimension at most s-1. Actual generic target fibers are smooth, allowing emptiness and positive excess. | Written arbitrary-m,s chart proof, retaining repeated factors and nilpotents. The existing E6 coefficient identity is forced by an omitted-root reflection and fits this form; the altered Levi character does not. Native and Sage/Singular checks corroborate root identities, full coefficient changes and original chart ideals. No proof that general overlapping adjoint carriers admit this form; no new Levi coverage or novelty claim. Rank-two directional syzygies and a proper-centralizer SL4 cancellation control identify failed shortcuts. | [Theorem, proof and exact overlap gap](UNIFORM_ADJOINT_PROOF_TARGET.md#theorem-the-singular-image-for-an-aligned-quadratic-coupling), [native audit](adjoint-proof-paths-audit.json), [Sage check](adjoint-proof-paths-verification.json) |
| GEO-79 | For every proper Levi of SL_n with full adjoint character, the relative critical algebra on its finite central cover has nilradical N satisfying N^2=0 and mu_j N=0 for every central target coordinate. N is nonzero exactly for all-two-block partitions with at least two blocks; there N=(L)/(LD), Ann(N)=D, and the generic nonzero target fiber is empty. Other partitions have reduced relative incidence. | Written all-rank proof from End(V)=1+Ad, Laurent unit elimination and radical ideal intersections. Independent SymPy and Sage/Singular checks include a defining-matrix adjoint trace, original Laurent ideals, radicals and annihilators. The actual SL4 incidence is nonreduced. Type A generic smoothness already followed from the quadratic theorem: no new coverage or literature-priority claim. Exceptional generic-target nilpotent annihilation remains unproved. | [Full proof and limits](UNIFORM_ADJOINT_PROOF_TARGET.md#25-october-an-explicit-nilradical-certificate-in-every-type-a-levi), [native audit](type-a-incidence-nilradical-audit.json), [independent verification](type-a-incidence-nilradical-verification.json) |
| GEO-80 | For f=w(x^2-delta)+Q, w=1-sum u_i v_i and nonzero Laurent delta, the full critical ideal J equals (x,u,v) intersect (x^2-delta,w) intersect (x,delta). If d is the squarefree part of delta and a=delta/d, its entire nilradical is generated by d*w*u_i,d*w*v_i and (J:sqrt(J))=(x,a). The exact target annihilator is (a,c-DQ) intersect C[c], a nonzero ideal retaining multiplicities. | Written arbitrary-pair and arbitrary-central-dimension proof with explicit generator-membership identities and no boundary inversion. Full E6 A2+A1+A2 root character gives nonzero N with N^2=0 and mu*N=0. Independent root reconstructions and original Laurent ideal radicals/colons agree. Delta=0 admits dominant embedded nilpotents and is excluded; the altered linear coefficient also violates the form. GEO-78 already proved generic smoothness for this family: no new coverage or priority claim. No normal form or annihilator is established for all exceptional couplings. | [Theorem, membership certificates and gap](UNIFORM_ADJOINT_PROOF_TARGET.md#26-october-a-direct-generator-relation-annihilator-for-aligned-couplings), [native audit](aligned-critical-annihilator-audit.json), [independent verification](aligned-critical-annihilator-verification.json) |
| GEO-81 | For f=sum_i (1-sum_a u_ia v_ia)(x^2-delta_i(z))+Q(z), with any number of blocks sharing x, actual generic target fibers are smooth if each delta_i is nonzero and d(delta_i) vanishes on V(delta_i), in particular for squares. | Written all-size proof reduces x!=0 and sum w_i!=0 to the quadratic theorem. On the remaining boundary the target equals D(Q-sum delta_i) and factors through a proper central divisor. Includes embedded structure, positive excess and mixed component dimensions. Separate SymPy and original-ideal Sage/Singular checks over QQ(c) agree. Opposite simple-zero coefficients produce persistent embedded nilpotents, so individual one-block results do not glue freely. No recognition of all exceptional root-derived potentials, new group coverage, sharp multi-block annihilator or priority claim. | [Theorem and boundary proof](SHARED_SQUARE_COUPLINGS.md), [native audit](shared-square-couplings-audit.json), [independent check](shared-square-couplings-verification.json) |
| GEO-82 | For E7 adjoint and Levi type A2+A2+A1, generic centralizer-exact targets have nonempty smooth actual regular-source fibers of pure dimension 14. | Three Weyl-conjugate standard embeddings are covered. An exact quadratic-block elimination gives a degree-nine numerator with Laurent-unit leading coefficient and squarefree degree-preserving specialization. All rank-one determinant strata have critical dimension at most one; the rank-zero stratum maps to one target line. Independent native root/SymPy and Sage checks include full characters, original target derivatives and a nonzero central Schur determinant. E7 coverage is 126/127; A2+A1^3 remains pending. No all-exceptional completion or literature-priority claim. | [Proof and boundary audit](E7_FINAL_FAMILIES.md), [verification](e7-final-families-verification.json), [independent audit](e7-final-families-audit.json) |
| GEO-83 | For complex simply connected G2 and its adjoint Springer map, every proper Levi has nonempty smooth actual regular-source fibers over a dense open of its centralizer-exact central targets. | All three proper standard Levi subsets are covered. Both A1 incidence curves are smooth everywhere; full characters and nonzero logarithmic Hessians prove dominance, giving regular-fiber dimension two. The torus case has dimension zero and nondegenerate Killing Hessian. Independent root-coordinate enumerations and exact Laurent singular-ideal checks pass. No full-map degree or literature-priority claim. | [Complete proof](G2_ADJOINT_FIBERS.md), [exact verification](g2-adjoint-fibers-verification.json) |
| GEO-84 | For complex simply connected F4 and its adjoint Springer map, every proper Levi has smooth actual regular-source fibers over a dense open of its centralizer-exact central targets, allowing emptiness. | All fifteen proper standard subsets are covered. Ten full characters are quadratic; five cubic subsets reduce to three explicit models. Laurent primitivity and degree-preserving squarefree specializations prove reduced hypersurfaces; the remaining quadratic-block boundary has finite support, with no consistent double determinant root. Native Cartan reflections and exterior/spin fundamental-character models independently reconstruct all fifteen full characters and audit the symbolic identities. Nonemptiness classification, E8 completion and literature priority are not claimed. | [Complete case proof](F4_ADJOINT_FIBERS.md), [verification](f4-adjoint-fibers-verification.json), [independent audit](f4-adjoint-fibers-audit.json) |
| GEO-85 | Every proper Levi of complex simply connected E7 satisfies generic smoothness of the actual adjoint Springer fiber on the regular source, allowing emptiness. The final A2+A1^3 family has nonempty generic regular fibers of pure dimension 12. | All 127 proper standard subsets are now covered. The final six memberships in the original Jacobian-minor ideal are certified by homogenizing its generators, exact rational Buchberger checks, and a Hilbert-function sandwich with direct modular reverse inclusions at two primes using different algorithms. Native root/Jacobian/torus-map audits establish the dimension-one bad-image bound and dominance witness. The old exploratory false flag is retained as historical provenance and superseded here. E8 remains unfinished; no all-simple completion or literature-priority claim. | [Final theorem and full certificate argument](E7_FINAL_FAMILIES.md#2-the-a2a1a1a1-family-and-all-levi-e7-completion), [membership verification](e7-companion-membership-verification.json), [independent geometric audit](e7-companion-geometry-audit.json) |
| GEO-86 | The 93 cubic proper standard E8 Levi subsets form exactly ten Weyl-conjugacy classes. Three existing adjoint generic regular-fiber proofs transfer to three classes containing seven subsets; together with quadratic and non-A obstruction results, coverage is 169/255. | Seven genuinely distinct classes remain, representing 86 standard subsets. Exhaustive Sage root-line and independent native Euclidean full-root orbits agree on 3,729,600 subsystems and replay all 93 standard-target words. The written equivariance argument transfers the actual schemes, nilpotents, regular nonsemisimple source points and centralizer-exact target opens. This adds four proved standard subsets by conjugacy, not a new seed critical-ideal calculation. No all-E8 theorem or literature-priority claim. | [Class table and transfer proof](E8_WEYL_TRANSFERS.md), [explicit words and verification](e8-weyl-transfers-verification.json), [independent audit](e8-weyl-transfers-audit.json) |
| GEO-87 | For E8 adjoint and every Levi in the 21-member cubic A1^3 class, generic centralizer-exact central targets have nonempty smooth actual regular-source fibers of pure dimension six. E8 coverage is now 190/255, leaving six classes and 65 subsets. | An orthogonal A1^8 root decomposition gives the full character, including all linear coefficients. A five-parameter binary proposition holds for any polynomial central summand Q: the quintic critical polynomial is primitive and squarefree, and the exact boundary ideal (alpha,alpha_y)=(t,B^2-4) gives the required dimension bound with all intersections retained. Torus ramification maps to target coordinate hyperplanes. A relative Hessian of determinant 224 and central logarithmic Hessian of determinant -870912 prove dominance for the actual adjoint Q. Independent Euclidean roots and SymPy audit the full character and exact identities. No generic degree, all-E8 completion or literature-priority claim. | [Theorem and complete boundary proof](E8_A1_TRIPLE.md), [verification](e8-a1-triple-verification.json), [independent audit](e8-a1-triple-audit.json) |
| GEO-88 | For E8 adjoint and every Levi in the 28-member A2+A1^2 class, generic centralizer-exact central targets have nonempty smooth actual regular-source fibers of pure dimension ten. E8 coverage is 218/255, leaving five classes and 37 subsets. | Constant-unit paired A2 elimination gives a binary potential with primitive squarefree quintic over C[u,u^-1,S,T,V]. Both complex determinant-boundary components, their k=0 subloci and all intersections are retained in a dimension-three boundary bound. The six SL4 torus-quotient walls are identified with actual commuting E8 roots and mapped to forbidden target hyperplanes by exact derivative factorizations. A central Schur determinant of 48384 proves dominance. Independent native roots/SymPy and Sage check the full adjoint character, all boundary identities, root/coroot pairings, Vandermonde and Hessian certificates. No generic degree, all-special-target theorem, all-E8 completion or literature-priority claim. | [Theorem and every boundary](E8_A2_A1_PAIR.md), [verification](e8-a2-a1-pair-verification.json), [independent audit](e8-a2-a1-pair-audit.json) |
| GEO-89 | For E8 adjoint and the four Levi types A1^4, A2^2+A1, A3+A1^2, and A3+A2+A1, actual regular-source fibers are generically smooth, allowing emptiness. They add 29 standard subsets, giving coverage 247/255; only A2+A1^3 (eight subsets) remains. | Exact full-character reconstruction and scheme-preserving unit eliminations; a primitive squarefree septic with finite binary exceptional boundary; a nonic Schur polynomial with both rank-one charts and all rank-zero strata bounded by dimension two; two homogeneous Jacobian certificates with characteristic-zero bounds justified by degreewise Hilbert-function specialization. Independent native roots and SymPy check the algebra; A1^4 leading supports are replayed at two primes. All central ramification walls have justified target exclusions. No derived discriminant is removed, no radical replaces the critical ideal, and no generic nonemptiness, full-map degree, all-E8 completion or priority claim is made. | [Case theorems and exact remaining obstruction](E8_FINAL_CASES.md), [verification](e8-final-cases-verification.json), [independent audit](e8-final-cases-audit.json) |
| GEO-90 | For every simple, simply connected complex G and proper Levi K, the actual adjoint Springer fiber on G_reg is smooth over a dense open of the centralizer-exact central targets, allowing emptiness. The final E8 A2+A1^3 class adds eight subsets, giving E8 coverage 255/255 and completing the theorem by cases. | The original four-equation residual critical scheme and full Jacobian-minor ideal have a characteristic-zero singular-locus dimension bound two. Its homogenization has dimension four and degree at most 21, certified by 59 original-ideal members at each of two primes plus an explicit rational degree-30 member. Three irreducible sextics and a linear component of generic multiplicity at least three account for all degree 21 at infinity. Homogeneous Hilbert specialization, exact normal jets, and the actual central ramification targets complete the transfer. Native arithmetic independently checks residual/jet identities and monomial-local degree counts; exact F4 memberships are replayed at both primes. No radical, generic-parameter shortcut, new nonemptiness claim or literature-priority claim. | [Complete last-case proof and all-simple statement](E8_LAST_ADJOINT_FIBER.md), [32003 replay](e8-last-32003-verification.json), [32009 replay](e8-last-32009-verification.json), [native audit](e8-last-case-audit.json) |
| GEO-91 | Consolidated and audited the completed all-simple adjoint generic regular-fiber theorem, including its smooth-family formulation after shrinking the target open. | Internal review found no additional gap in scheme containment, the regular quotient, finite central descent, case coverage, or the characteristic-zero certificate implications. A fresh native root implementation enumerates 445 proper E-type subsets and replays all 136 cubic standard-subset transfers against full root subsystems. Exact controls detect embedded nilpotents, retain smooth excess and reject the affine modular-dimension shortcut. Eight decisive saved reports have current dependency bindings checked; the heavy historical ideal calculations are not rerun or claimed independently reimplemented. No external peer review, uniform root-theoretic proof, nonemptiness classification or novelty claim. | [Consolidated theorem and dependency map](ADJOINT_GENERIC_FIBER_THEOREM.md), [fresh audit](adjoint-theorem-audit.json), [auditor](tools/audit_adjoint_theorem.py) |
| GEO-92 | Fresh audit of the final E8 degree proof and actual-group transfer; exact infinity multiplicities and central-isogeny corollary. | A separate rational implementation rebuilds all 38 original generators, proves generic local algebra F[[h]]/(h^3) at the linear infinity component, and checks rank-four smooth points on all three sextics. No fatal gap found in the degree budget or scheme transfer, provided the bad trace locus is pulled back to the original torus before taking its target image. The completed theorem descends to every connected complex group with simple Lie algebra. General semisimple products with a full simple-factor Levi still require zero-target analysis. Finite-prime memberships retain one-engine dependency; no new nonemptiness, Springer-map degree, uniform root-theoretic proof or external-review claim. | [Focused audit and extensions](E8_DEGREE_TRANSFER_AUDIT.md), [rational report](e8-degree-transfer-audit.json), [fresh auditor](tools/audit_e8_degree_transfer.py) |
| GEO-93 | Structural generic-nonemptiness and excess criterion through critical-value torus symmetries. | For each component generically smooth in the actual relative critical scheme, the central image closure is the rational linear annihilator of the connected horizontal stabilizer of its critical-value variety. Two proofs audit the exact torus lemma. With the completed adjoint smoothness theorem, finite stabilizer is equivalent to generic nonemptiness; excess is dim Y_i minus central rank. Root Morse witnesses give all simply laced A1 Levis and all A1^k Levis in E7/E8. The previously smooth-or-empty E8 A1^4 and A2+A1^3 families now have nonempty pure dimensions 8 and 12. Native full-root and independent Sage checks corroborate the identities. Full root-data classification, special targets and map degrees remain open; no novelty or external-review claim. | [Proof and limits](ADJOINT_NONEMPTINESS_CRITICAL_VALUES.md), [native audit](critical-value-symmetry-audit.json), [Sage check](critical-value-symmetry-verification.json) |
| GEO-94 | Adjoint generic regular-fiber smoothness for connected complex semisimple groups and all Levis, including full factors. | For a simple full factor, the actual regular zero fiber is smooth: in type A it is nonempty, of dimension 2 for A1 and dim G-2 otherwise; in every other simple type it is empty. Standard fundamental-character identities prove this uniformly. Combine with the proper-Levi theorem, products and finite central descent. This resolves the zero-target caveat at GEO-92; it does not assert smoothness outside the regular source or extend to reductive groups with a degenerate adjoint trace form. | [Zero-target proof and product extension](ADJOINT_NONEMPTINESS_CRITICAL_VALUES.md#9-zero-targets-and-the-extension-to-semisimple-groups), [independent Weyl-character checks](critical-value-symmetry-verification.json) |
| GEO-95 | Polynomial composition preserves proper-Levi generic smoothness and has an exact nonemptiness survival rule. | For Psi=f(Phi), nonzero target equations make f'(Phi) a unit in the actual fiber. Residue rigidity preserves image dimension of every subvariety, including the nonsmooth locus. Thus every actual f(chi_Ad) with nondegenerate trace form inherits the proper-Levi theorem. A dominating component is lost exactly when its constant value b satisfies f'(b)=0; excess survives otherwise. The entire type A nonemptiness/dimension classification survives in all ranks. In E6, pure adjoint tensor powers retain contact excess two, but (Ad plus two trivials) tensor-powered m>=2 erases that stratum, with a target-power original-ideal certificate. Nonconstant bad-value components of LIMIT-20 persist under every polynomial composition. The trace chain rule is published; these fiber consequences are deductions, not a priority claim. | [Theorem, type A proof and E6 control](CHARACTER_COMPOSITION_FIBERS.md), [native audit](critical-value-symmetry-audit.json), [Sage check](critical-value-symmetry-verification.json) |
| GEO-96 | Exact constant critical values and tensor erasure for GL4^q Levis in B_(4q), C_(4q), D_(4q), all q>=1. | On every actual regular fiber over the centralizer-exact stratum, chi_Ad equals -q/(2q-1), 0, 0 respectively. A cyclic-block quartic and Vieta identities prove this even at repeated eigenvalues. For actual f(chi_Ad), f'(b)=0 gives empty regular fibers; otherwise they equal the old fibers after the constant normalization f'(b)/f'(dim G). The adjoint generic fibers have pure dimension 12q. C/D pure adjoint tensor powers m>=2 erase the stratum; in B use the m-th tensor power of (2q-1) copies of Ad plus q trivial summands. Independent companion-matrix and reciprocal-Newton computations check the identities. This is a uniform family, not the classification of all B/C/D Levis or a new generic map degree. | [All-rank four-block theorem](CHARACTER_COMPOSITION_FIBERS.md#6-four-dimensional-blocks-a-uniform-bcd-contrast), [native audit](critical-value-symmetry-audit.json), [Sage check](critical-value-symmetry-verification.json) |
| GEO-97 | Complete all-rank classical generic nonemptiness and zero-excess classification for actual polynomial-adjoint characters. | Uses the already completed adjoint GEO-49 theorem, the full-character block reduction A*T=B, and GEO-95 survival. Only all-four-block families and B3/GL1 SO5, D4/GL1 SO6 lack a dominant nonconstant component; explicit constant sets determine nonemptiness by f'. Nonempty actual generic regular fibers are smooth of dimension dim K-rank G. Singular A=B=0 components are classified; zero two-block denominators and residual collisions have nondominant image. The D5/GL2 SO6 double-zero boundary is nonreduced with zero target image. Independent companion/Newton and full-root/Singular checks corroborate the written argument; no external-review, arbitrary-representation, special-target, orbit-count or priority claim. | [Theorem and boundary audit](CLASSICAL_POLYNOMIAL_ADJOINT_BLOCKS.md), [native audit](classical-polynomial-blocks-audit.json), [independent Sage check](classical-polynomial-blocks-verification.json) |

GEO-07 also implies that no nontrivial irreducible representation of a
nontrivial central quotient SL_n/C preserves torus regularity: the only
positive simply connected representations do not descend. Regularity and
trace projection transfer along the central isogeny. This is a consequence
of that theorem, with the same originality qualification.


## Exact exceptional cases and checks

These entries have finite scope even when every degree of a fixed space has
been computed. They are useful tests and examples for SRC, IMG and GEO, not
substitutes for a uniform theorem.

| ID | Completed result | Scope and status | Record |
| --- | --- | --- | --- |
| CASE-01 | Independently reconstructed minimal-representation Springer coordinates for F4/E6/E7; proposed E6 denominator correction from 6 to 18. | Exact checks of the specified formulas. The correction note is a proposed correction, not a published erratum. F4/E7 coordinate checks agree with the printed formulas. | [Article verification and note for Shrawan](../articles/README.md) |
| CASE-02 | Complete selected integral-image tables for every maximal parabolic of G2/F4. | Exact finite results for two specified generator forms, with independent ordinary-ring checks; not a general exceptional Smith classification. | [Scope](EXCEPTIONAL_INTEGRAL.md), [tables](EXCEPTIONAL_INTEGRAL_TABLES.md) |
| CASE-03 | G2 minimal character-source and both maximal-parabolic image presentations; G2 adjoint torus form; F4 minimal/adjoint source forms and maximal-parabolic images. | Source identifications are written deductions; the specified complete image calculations are finite cases. An adjoint torus identification alone is not a table of all its Levi images. | [G2](G2_CHARACTER_FORM.md), [F4](F4_CHARACTER_FORM.md), [F4 comparison](F4_REPRESENTATION_COMPARISON.md) |
| CASE-04 | Complete E6/P1 and E7/P7 selected-image tables and primitive-generator subalgebras Z[h,16s] and Z[h,81s,19683t]. | Exact descriptions inside the published integral cohomology rings, with inherited relations. The algebras are not free polynomial rings. | [Structure and verification](EXCEPTIONAL_MINUSCULE.md) |
| CASE-05 | Complete E6/P1 and E7/P7 literal-character images, including minimal/adjoint embedded comparisons. | Exact finite image calculations supporting the all-Levi source/comparison statements; this is not coverage of every exceptional parabolic. | [E6 form](E6_CHARACTER_FORM.md), [E7 form](E7_CHARACTER_FORM.md), [API](MINUSCULE_CHARACTER_API.md) |
| CASE-06 | Complete G2 minimal/adjoint quotient maps, full determinants, degrees 6 and 18, and regular-to-nonregular witnesses. | Exact calculations and written degree arguments. The witnesses establish the localization obstruction for these two maps using the published criterion. | [G2 geometry](SPRINGER_GEOMETRY.md) |
| CASE-07 | Complete E6/E7 minimal/adjoint quotient coordinates and full determinant products. | Exact character formulas with support/unisolvence certificates and independent representation matrices. The determinants are explicit products rather than single expanded character polynomials. | [E6](E6_GEOMETRY.md), [E7](E7_GEOMETRY.md) |
| CASE-08 | Generic degrees E6 1080/2754 and E7 7272/33664, in minimal/adjoint order on simply connected groups. | Repository geometric deductions with explicit boundary contributions. Seven exact specialized-fiber reports corroborate them: two primes each for the first three cases, one for E7 adjoint. Finite-field agreement is not the characteristic-zero proof. | [Proof and coverage](EXCEPTIONAL_DEGREES.md), [release audit](release-0.20-verification.json) |
| CASE-09 | Complete literal G2/B minimal/adjoint images, integral kernel and absolute Smith factors in every degree. | Exact finite result: J7 is Z[X,Y]/(X^2-3XY+3Y^2,Y^6), free of rank twelve; factors by degree are (1), (2,6), (12,12), (24,144), (288,288), (576,1728), (3456). Monic relations and twelve independent basis images prove the full integral kernel. A native audit independently reconstructs all 72 minimal/adjoint columns by Chevalley multiplication and minor gcds. The adjoint image scales by 4^d; the earlier classification supplies other irreducible scales. Together with CASE-03 this covers all proper G2 parabolics. Shared source theorems are identified; priority is unresolved. | [Theorem and API](G2_FULL_FLAG.md), [independent audit](experiments/g2-full-flag-audit.json) |
| CASE-10 | Complete K-image checks for A2 standard/adjoint, C2 standard, G2 minimal/adjoint and A3 standard, and exceptional normalized cotangent checks. | Laurent Demazure matrices and independent native Todd/BGG matrices agree columnwise, with common source kernels and total indices. The G2 adjoint K-image is not contained in the minimal one despite the old graded cohomological containment. Cotangent recursion checks are separate representation calculations, not exceptional K Smith tables. | [Finite audit](experiments/other-theories-k-audit.json), [scope](OTHER_THEORIES_COTANGENT.md) |

## Counterexamples and limits that a general theorem must respect

| ID | Stronger statement ruled out or restricted | Verified obstruction | Record |
| --- | --- | --- | --- |
| LIMIT-01 | Primitive individual generators force a saturated generated algebra. | E6/P1 and E7/P7 primitive-generator algebras still have nontrivial saturation quotients. | [Explicit subalgebras](EXCEPTIONAL_MINUSCULE.md) |
| LIMIT-02 | Changing from minimal to adjoint always gives containment or scalar rescaling. | E6/P1 and E7/P7 minimal/adjoint images are incomparable already in divisor degree. | [E6](E6_REPRESENTATION_COMPARISON.md), [E7](E7_REPRESENTATION_COMPARISON.md) |
| LIMIT-03 | Trace index and central character classify the source for reducible representations. | Three F4 minimal modules and the adjoint both have index 18, but their linear lattices are 6Q_long and 18Q_long. Irreducibility in SRC-02 matters. | [Counterexample](IRREDUCIBLE_CHARACTER_LATTICES.md) |
| LIMIT-04 | Type C joint saturation extends unchanged to B/D. | B3 with blocks (1,1,1) has degree-three factors (1,2); D4 with (1,1,2) has degree-four factors (1,1,2,2,2). | [Joint theorem and examples](ORTHOGONAL_JOINT_IMAGES.md) |
| LIMIT-05 | Equal rational kernels, abstract image rings or Smith lists identify embedded integer images. | B/C joint rings can be isomorphic with different ambient Smith factors. Embedded comparison needs actual Schubert lattices. | [Orthogonal joint images](ORTHOGONAL_JOINT_IMAGES.md), [comparison methods](INTEGRAL_COMPARISONS.md) |
| LIMIT-06 | An integral equivariant Springer image always specializes faithfully to its ordinary image. | False for the defining SL4 map on P3 with the full literal source Sym_Z(Q)^(S3). For J_T=S[4h,2h^2,4h^3+2ah], the degree-five specialization kernel is exactly Z/2, witnessed by nu=2a^2h. Polynomial degree five means cohomology ten. Lower degrees specialize faithfully; higher defects are not classified. | [Integral proof](EQUIVARIANT_IMAGE_PILOT.md), [audit](LOCAL_IMAGE_AUDIT.md), [independent rank-52 lattice check](experiments/local-image-independent.json) |
| LIMIT-07 | Six rational E6 basic invariants can be normalized to generate the whole 2-local invariant ring in the common E7 complement. | False: complete source components in degrees 2,5,6,8,9,12 force the displayed six-generator subalgebra, but an integral degree-16 Chern invariant has odd value at a common mod-2 zero of those generators. Independently checked with integer multinomial expansions. This obstructs a source-basis shortcut, not the proposed Borel-image multiplicities. | [Explicit obstruction](E7_REFINEMENT_MULTIPLICITIES.md#5-a-concrete-obstruction-to-a-polynomial-source-basis-shortcut), [independent audit](experiments/e7-refinement-invariant-obstruction-audit.json) |
| LIMIT-08 | Every mod-two Weyl-subgroup invariant in the common E7 complement lifts to an integral invariant. | False already for the cubic G3=sum a_j^2 partial(B)/partial(a_j), on E6, both retained D5 diagrams and D4 inside E6. There is no basic invariant cubic in the reflection factor, so an integral cubic must lie in the saturated ideal of fixed linear forms. G3 restricts nontrivially modulo that ideal in all four cases. Thus the degree-11 half-sum coset cannot occur in their invariant kernel. This is a precise low-degree lifting obstruction, not an obstruction to the derivative mechanism or to the known image formulas. | [Cubic nonlifting proof](E7_DEGREE11_LIFTING.md#4-why-the-half-sum-is-absent-on-the-four-exceptional-levis), [independent restrictions](experiments/e7-degree11-lifting-audit.json) |
| LIMIT-09 | Index-two root quotient, W-equivariance and a fixed odd weight suffice for central-parity stability of the entire integral Borel kernel. | False on Spin7/B in polynomial degree four. An explicit integral quartic F lies in the rational invariant ideal, but its derivative has nonzero remainder v^3 modulo the entire primitive cubic kernel. Integer BGG kernels and independent exact polynomial identities prove the failure. The derivative vanishes after reduction in ambient H/2H but not in the actual N/2N, exposing the saturation obstruction. The example lacks a unit quadratic lift, so it does not refute a stronger conjecture imposing one. | [Actual flag-variety counterexample](CENTRAL_PARITY_KERNEL.md#5-a-genuine-failure-spin7b-in-degree-four), [independent polynomial proof](experiments/central-parity-kernel-audit.json) |
| LIMIT-10 | The Spin7 failure persists for every odd spin full flag of rank at least 3, or disappears for every rank at least 4. | Both are false. Spin9/B has an explicit derivative-stable entire kernel, independently certified by a torsion-free rank-16 symmetric-source presentation. Spin15/B and Spin17/B have actual integral relations with derivative remainders c3*c7 and c7*c8 outside the whole reduced kernel. Their first failure degrees are 11 and 16. These are complete finite-rank proofs, not a congruence classification. | [Stable presentation and later obstructions](SPIN_PARITY_EXTENSION.md), [independent audit](experiments/spin-parity-extension-audit.json) |
| LIMIT-11 | The full linear lattice alone classifies the K-image, or old ambient Smith factors transfer automatically. | False. For a=6k+4, the SL3 modules aV+Sym^2(V) and aV+Sym^2(V*) have identical full source I*Q, I=a+5, and identical ordinary images on P2. Their positive K factors are (3,3I^3) and (9,I^3), versus ordinary (3I,3I^2). This is a proved infinite family. | [Proof and exact first pair](OTHER_THEORIES_FINITE.md) |
| LIMIT-12 | An ordinarily integral rationally normalized generator automatically gives an integral K/character source. | False. On Sp4/P1 the normalized coordinate epsilon_1 maps to h in H, but its associated rational K-class is v-v^2/2+v^3/2. The literal generator 2epsilon_1 is integral. The full-source hypothesis of IMG-27/28 cannot be dropped on that basis. | [Normalization counterexample](OTHER_THEORIES_FINITE.md#1-a-direct-k-theory-map-already-exists) |
| LIMIT-13 | All fixed-t Springer fibers are affine spaces, or a vanishing centralizer linear term forces the translated map to vanish. | Both are false. For standard plus dual on SL_(4k), t=iI gives a translated map polynomially equivalent to (i/2)Y^2. In SL4 the zero fiber is reduced with two four-dimensional components meeting in dimension three. Full 8-dimensional trace projection and exact ideal decomposition agree. The accompanying literature assessment identifies KM 4.12/4.13 and established nilpotent-map/square-zero theory; the general fiber reduction and type A normal form are written deductions, not novelty claims. Further rank tables are paused pending a substantive representation-realization question. | [Assessment, proofs and revised research gate](CAYLEY_FIBER_ASSESSMENT.md), [symbolic check](cayley-fiber-assessment-verification.json) |
| LIMIT-14 | A bipartite cubic coupling graph, or even full monomial support and a simple pencil spectrum, forces smooth generic target fibers. | False: x^2+x+z+(x+1)uv has smooth fibers, while x^2+2x+z+(x+1)uv has identical support and a persistent nonzero nilpotent uv. The latter is the character of an explicit 36-dimensional representation of SL2 x SL3 x Gm. Its regular Springer fiber is nonreduced at a regular semisimple point over every nonzero central target; local dimension 9, tangent dimension 10. Independent weight traces give rank two. The group is reductive, not simple, and the representation is not adjoint; the simple-adjoint conjecture remains open. | [Persistent-collision obstruction](SPECTRAL_BRANCHING_FIBERS.md#3-a-sharp-obstruction-the-graph-alone-is-insufficient) |
| LIMIT-15 | For every actual adjoint quadratic reduction, the scalar term or completed Schur scalar is determined algebraically by the block determinant and central parameters alone. | False for the existing E8 block q=(a,b): over C(t,r), dS wedge dD has value 515/6 at (t,r,x,y)=(2,3,1,0), proving algebraic independence; dQ wedge dD is also nonzero. At (2,3,-1/2,0), D=0, D_x=6 and N=12, giving a genuine Schur pole, invariant under regular invertible affine changes of this block. The quadratic equations are inconsistent there. No adjoint-fiber counterexample, new coverage, or exclusion of other blocks is claimed. | [Precise obstruction](UNIFORM_ADJOINT_PROOF_TARGET.md#the-determinant-alone-does-not-determine-the-residual-scalar), [native audit](adjoint-radial-schur-audit.json), [Sage verification](adjoint-radial-schur-verification.json) |
| LIMIT-16 | The scalar radial affine eigenidentity, its derivatives, and a logarithmic-gradient central coefficient force the singular quadratic-block incidence image to be nondense. | False for an abstract cubic Laurent potential: with s=z+z^(-1), u=z-z^(-1), f=s(1+yq^2)-c/kappa and V=(kappa*s/u)D_z, one has V(f)=kappa*f+c but the actual ideal is (q^2,qy). Its embedded nilpotent component q=y=0 lies on H=0 and maps dominantly by mu=u; the generic target fiber remains nonreduced. For positive even kappa the drift is the logarithmic derivative of the inversion-invariant unit u^kappa. Written proof with independent SymPy and Sage/Singular checks. This is NOT an adjoint character or a counterexample to the group conjecture; compatibility with the full ambient root discriminant remains unexploited. | [Singular-block identities and obstruction](UNIFORM_ADJOINT_PROOF_TARGET.md#25-october-applying-the-radial-equation-on-the-singular-quadratic-block), [native audit](adjoint-singular-radial-audit.json), [independent verification](adjoint-singular-radial-verification.json) |
| LIMIT-17 | Derived criticality of the actual adjoint character propagates to the higher Adams characters after the external-root discriminant is inverted. | False on the generic critical incidence for SL3 with derived Levi SL2: Phi=x^2+Sx, S=z^3+z^(-3), R=z^3-z^(-3). At x=-S/2, partial_x Phi_2=-3*S*R^2/2, mu=-3*S*R/2, and E_ext=9*S^2/4 are generically nonzero. Adding the second Adams gradient gives the unit ideal over C(z). Independent root-product/Newton and defining-matrix/ideal checks. This disproves a proposed spectral inference, not the adjoint smoothness conjecture, and adds no Levi coverage. | [Full-character attempt and precise gap](UNIFORM_ADJOINT_PROOF_TARGET.md#25-october-the-full-character-and-its-root-discriminant), [native audit](adjoint-character-discriminant-audit.json), [independent verification](adjoint-character-discriminant-verification.json) |
| LIMIT-18 | The full root-discriminant radial field descends to the adjoint critical algebra after multiplying or localizing by some nonzero target polynomial. | False for the actual E6 adjoint character and existing A2+A1+A2 Levi: on a=b=u=v=0, x=-S/2, the target mu=-3SR/2 is dominant and V(Phi_x)=2*(S^2+320)/(3*S) is nonzero. The full external discriminant is nonzero generically and the source is regular semisimple. Hence every nonzero p(mu)V has a nonzero critical-generator remainder on this branch. Independent root reconstruction and Sage ambient-root evaluation give 1647/52 at z=2. This excludes the proposed radial descent, not the existence of a different nilradical annihilator. Central norms also require missing module information. No new positive theorem, coverage or novelty claim. | [Proof and remaining annihilator gap](UNIFORM_ADJOINT_PROOF_TARGET.md#25-october-target-annihilator-attempt-and-an-exceptional-radial-obstruction), [native audit](adjoint-annihilator-routes-audit.json), [independent verification](adjoint-annihilator-routes-verification.json) |
| LIMIT-19 | All residual adjoint potentials admit an affine shared-variable aligned normal form, possibly after adding independent quadratic or free variables. | False for the existing E8 A2+A1+A2+A1 residual potential: its quartic highest form is a product of two distinct rank-four quadrics and is squarefree over C(t,r), while every shared-x aligned form has a repeated linear factor. Invertible affine changes preserve this distinction. Independent exact factor and Hessian checks use the previously audited full root-derived potential. Nonlinear changes, further eliminations and local forms are not excluded. This is an obstruction to a uniform proof route, not an adjoint counterexample or a new Levi calculation. | [Exact affine-normal-form obstruction](SHARED_SQUARE_COUPLINGS.md#6-an-existing-adjoint-model-obstructs-a-universal-affine-normal-form), [independent audit](shared-square-couplings-verification.json) |
| LIMIT-20 | Full ambient Weyl symmetry and an actual representation of a simple simply connected group force smooth or reduced generic regular-source fibers in every proper-Levi-central stratum. | False. For SL3, P=(a^3+b^3-3ab+5)^2-6(ab-1)^2 is the character of a positive 640-dimensional reducible representation. On the GL2 central cover, P=S^4+2S(S^2-6)x^3+3x^4+6Sx^5+S^2x^6. The generic target chart is exactly (x^2,12S^3R-c), with nonzero nilpotent x, at regular semisimple sources. Normalized group fibers have completed local ring C[[o1,o2,x]]/(x^2); the same holds for every tensor power. Native weight enumeration and independent Sage character/original-ideal computations agree. This is not adjoint, not irreducible, and not a claim about generic targets in the whole Lie algebra. Elementary long-root jet projectors distinguish actual adjoint support, but no singular-image bound follows yet. | [Proof, normalization and precise limitation](WEYL_JET_OBSTRUCTION.md), [native audit](weyl-jet-obstruction-audit.json), [independent verification](weyl-jet-obstruction-verification.json) |

## Partial results and conditional routes

| ID | Available result | Missing step or restriction | Record |
| --- | --- | --- | --- |
| PART-01 | A stronger unweighted typed-prefix criterion would imply type D gluing. | The lattice implication is proved, but its stronger strictness hypotheses are not proved for arbitrary parameters. IMG-05 is already proved by a different route and does not require them. | [Conditional criterion](TYPE_D_GLUING_FILTRATION.md) |
| PART-02 | F4 root duality compares the selected image algebras at paired maximal parabolics and their odd-primary quotients. | It does not identify ambient integer lattices or their 2-primary quotients. | [Scope in the audit](PROOF_STATUS.md) |
| PART-03 | Rational joint-image kernels and integral C/B/D two-step structural theorems are available. | Closed ambient B/D joint Smith multiplicities and a general many-block theory are not supplied by the single-tail formulas. | [Rational derivation](experiments/TWO_STEP_DERIVATION.md), [joint theorem](ORTHOGONAL_JOINT_IMAGES.md) |
| PART-04 | Exact square-completion and quadratic-module presentations preserve the E7 adjoint specialized fiber, including nilpotents. | The supplementary module/shifted and second-prime runs did not yield completed counts before finalization. Only the completed original-chart count is numerical evidence for CASE-08's E7 adjoint check. | [Methods and completed-count scope](EXCEPTIONAL_DEGREES.md), [attempt history](experiments/exceptional-degree-bounded-attempts.json) |
| PART-05 | The canonical E7 central-parity derivative respects the actual full-flag kernel through degree 13; IMG-22 now gives a structural proof through degree 11 on all 112 odd-fixed-weight parabolics and common-fiber descent through 13 on 108. | The first rank-one half-sum is handled without assuming modular invariant lifting; LIMIT-08 explains its absence on the other four Levis. Independent moment and kernel arithmetic uses no Smith table. The next gap is the invariant-compatible degree-12 correction module on E6, the two D5 cases and D4; an all-degree procedure remains missing. The existing all-degree formula still implies quadratic freeness by dimensions, but that implication would be circular as a new explanation. | [Initial structural criterion](E7_QUADRATIC_DERIVATION.md), [degree-eleven proof and next gap](E7_DEGREE11_LIFTING.md), [independent E7 audit](experiments/e7-degree11-lifting-audit.json) |
| PART-06 | The closed arbitrary-rank odd-spin kernel classification and closed first-failure formula remain unresolved in the classes n=0,3 modulo 4. | IMG-25 supplies an exact recursive decision criterion in every rank, all-degree stability for n=1,2 modulo 4, and a universal stable range through degree n. Complete independently checked finite results give stable rank 11 and failure first at degree 34 in rank 12, in addition to IMG-24. Thus neither remaining congruence class is uniformly failing. IMG-26 now isolates the obstruction in an adjacent-rank boundary lattice, gives a total even-source index criterion and exact first-failure formulas, and adds independently checked first failure at degree 37 in rank 15. Their closed evaluation in n is still missing. Dividing the lowering operator by two does not by itself give the desired derivative. | [Boundary criterion](SPIN_PARITY_BOUNDARY.md), [precise remaining gap](SPIN_PARITY_RECURSION.md), [complete rank 1--12 certificate](experiments/spin-parity-recursion.json) |
| PART-07 | Historical six-membership gap for the E7 A2+A1^3 quartic model: now closed by GEO-85. | The exploratory archive and its false promotion flag remain unchanged as provenance. A new homogeneous Hilbert-function certificate proves all six memberships in the original Jacobian-minor ideal over Q, with a second-prime/different-algorithm replay and native geometric audit. This establishes the dimension-one bound, nonempty smooth generic regular fibers of dimension 12, and completes E7 coverage. | [Completed proof](E7_FINAL_FAMILIES.md#2-the-a2a1a1a1-family-and-all-levi-e7-completion), [exact verification](e7-companion-membership-verification.json), [historical exploration](e7-quartic-boundary-exploration.json) |


## Implemented general methods

| ID | Capability | Scope and mathematical role | Documentation |
| --- | --- | --- | --- |
| API-01 | Exact Borel/BGG evaluation for arbitrary standard parabolics in supported finite crystallographic types. | A single omitted node is not a restriction of the general map API. Classical coinvariant normal forms avoid many expensive Schubert expansions. | [Framework](MATHEMATICS.md), [methods](METHODS.md) |
| API-02 | Complete rational kernels, quotient bases and Hilbert series for chosen homogeneous generators. | Finite-border completeness certificates distinguish a full kernel from a guessed bounded-degree list. | [Presentations](PRESENTATIONS.md) |
| API-03 | Arbitrary Schubert multiplication, powers, intersections and inverse Borel lifts. | General exact calculations; inverse Borel returns a polynomial representative of a cohomology class. | [Schubert calculus](SCHUBERT_CALCULUS.md) |
| API-04 | Integral images, nonzero Smith factors, saturation, membership and integer preimages. | Computes the embedded image for explicitly integral generator images, preserving source normalization. | [Integral images](INTEGRAL_IMAGES.md) |
| API-05 | Image containment, equality, sums, intersections and quotient groups; compressed all-rank B/D formulas. | Embedded comparisons retain directions, while the closed orthogonal calculator avoids constructing enormous Schubert matrices. | [Comparisons](INTEGRAL_COMPARISONS.md), [orthogonal API](ORTHOGONAL_API.md) |
| API-06 | Representation sources, highest-weight-only irreducible lattices, quotient coordinates and determinant evaluation. | The general constructors and the packaged exceptional cases have different computational costs and guards. A packaged degree certificate is bound to its actual map. | [Lattice API](IRREDUCIBLE_CHARACTER_LATTICES.md), [geometry API](SPRINGER_GEOMETRY.md), [degree API](EXCEPTIONAL_DEGREES.md) |
| API-07 | Compressed relative Smith factors for all 63 E6 and 127 E7 proper parabolics and G/G, scaled root/weight-source comparisons and minimal/adjoint comparisons. | E7 was implemented in version 0.21; version 0.22 adds E6, preserving separate factors 3,9,27. Independent formula arithmetic, transformed integer lattices, fresh E6/P1 and E7/P7 overlaps and a fresh A5 integer invariant-kernel check verify the implementation. It packages IMG-12/20 and the source/scaling theorems, returning abstract relative groups with provenance; absolute H/N and explicit Schubert embeddings remain separate. | [E6 API](E6_RELATIVE_IMAGE_API.md), [E7 API](E7_RELATIVE_IMAGE_API.md), [API audit](relative-image-verification.json), [release audit](release-0.22-verification.json) |

| API-08 | Classical equivariant H/K maps for defining SL_m on arbitrary standard parabolics, and a defining symplectic projective K-cokernel backend. | Type A uses minimal cosets, literal source membership, restriction/Schubert conversion and specialization; complete source generators are automatic only on G/B and P1. Type C exposes rank-n, doubled half-size and Hankel presentations, initial-column half_minor_generators and one balanced product for every Fitting ideal. Explicit lists are proved through rank nine. Equal-factor products are enumerated without ordered duplicates. Ordinary Smith now uses the proved binary-digit formula with no matrix construction. Global cyclic factors remain limited to ranks 1-3. Full type A image modules and B/D backends are not claimed. | [Mathematics and API](CLASSICAL_EQUIVARIANT.md), [Hankel proof](SYMPLECTIC_K_BALANCING.md), [verification](equivariant-verification.json) |

## Open questions organized by generalization

These are questions for the program. A fresh literature check is required
before presenting any as an unsolved problem in the wider literature.
The E6/E7 relative comparison benchmarks in OPEN-05 are complete.
The [post-completion roadmap](../articles/research-program-proposal/README.md#next-milestones-after-the-e7-completion)
prioritizes a compressed relative-comparison API, then a structural
mod-two image/lifting theorem in OPEN-02/09 and the folding test in
OPEN-13. An absolute E7/P1 benchmark follows an inventory of the existing
minuscule embedded-image tables. OPEN-14 remains a bounded exploratory
project. OPEN-01 remains
the principal separate geometric direction. Row order is not a priority
ranking, and partial progress below does not close an entire question.

| ID | Question | What would constitute progress | Existing starting point |
| --- | --- | --- | --- |
| OPEN-01 | Can generic Springer degrees be computed uniformly from representation/root data, including face degeneracies? | A theorem or certified algorithm specifying the Newton lattice, all contributing face schemes and boundary multiplicities. A raw volume alone is insufficient. GEO-14/15 give polynomial-character families; GEO-20 gives all-rank half-spin degrees. GEO-21 states general boundary criteria, GEO-22 transfers deformation to E6 adjoint, GEO-23 proves F4 minimal degree 96, and GEO-24 completes all F4 minimal/adjoint mixtures with two exceptional ratios and exact corrections. GEO-25 proves arbitrary-rank B/C defining-adjoint formulas with exact exceptional ratios and corrections. Remaining targets include non-finite target loci, other representation families, E8 and effective inverse presentations. No general algorithm for arbitrary boundary singularities is established. | GEO-05/14/15/20/21/22/23/24/25, CASE-08; [boundary calculations](EXCEPTIONAL_DEGREES.md), [half-spin rank proof](HALF_SPIN_RANK_DEGREES.md), [F4 family](F4_MIXTURE_DEGREES.md) |
| OPEN-02 | Which structural conditions control the primes and exponents in integral Springer/Borel images? | IMG-10 proves full-source good-prime surjectivity and an exponent bound; IMG-11 gives sharp projective factors. IMG-12 completes the relative E6 comparison on all 63 proper parabolics, and IMG-20 completes E7 on all 127: every nonunit relative E7 factor is two. The next target is a structural explanation from root/lattice data, extensions beyond these finite groups, and separate criteria for selected generator algebras. | SRC-01/02/08/09, IMG-03/05/09/10/11/12/20, CASE-02/04 |
| OPEN-03 | Can Hiller-type chain models explain the Smith filtration structurally? | Specify the exact chain model and source statement; construct an integral comparison to the coefficient-row prefixes and prove the necessary primitivity. Matching Betti numbers alone will not determine Smith factors. | IMG-07; [primitive B prefixes](TYPE_B_GENERAL_SMITH.md) |
| OPEN-04 | What replaces the irreducible closed source-lattice formula for arbitrary direct sums? | A formula from the summands' highest-weight data that handles overlapping weight spaces, beyond the existing exact combined coefficient-lattice calculation. | SRC-01/02/05, LIMIT-03 |
| OPEN-05 | Can representation-image sums and intersections be classified when the scaling and lattice exponent are not coprime? | IMG-12 resolves the E6 root/weight comparison on all 63 proper parabolics; IMG-20 now gives all 127 E7 comparisons, hence the minimal/adjoint normalized sum quotient in every degree. The E7/P6 and D4+A1 formulas have 366 and 3618 factors two. The twelve A5-family diagrams satisfy a common even-block formula. All are relative full-source comparisons; arbitrary direct sums, other root data and absolute ambient image lattices remain separate. | SRC-04/07, IMG-12/18/19/20, LIMIT-02/05 |
| OPEN-06 | Can the full critical divisor and its irreducible factors be described uniformly across representations? | A structural analysis of the Cartan determinant and root factors beyond the universal product identity; identify representation-theoretic causes of components and multiplicities. GEO-16 gives the entire normalized Jacobian for the polynomial-spin family, including its boundary and regular corank-one critical points. It does not classify all irreducible factors or arbitrary representations. | GEO-02/03/16, CASE-06/07 |
| OPEN-07 | What are the complete ambient B/D joint-image Smith multiplicities on two-step flags? | Closed formulas with an integral proof accounting for mixed generators. The single-tail B/D theorem does not settle this embedding. | IMG-09, PART-03, LIMIT-04 |
| OPEN-08 | Which joint-image results extend to arbitrary numbers of Levi blocks? | Precisely stated generators and an integral compatible-basis, saturation or torsion theorem for many-step flags. | IMG-08/09; [extension notes](EXTENSIONS.md) |
| OPEN-09 | Can full integral Levi invariant rings and their Borel images be computed uniformly from Lambda_rho? | SRC-08 justifies integral images, and IMG-10 bounds their cokernels. IMG-12 completes the relative E6 comparison; IMG-20 completes E7 on all proper parabolics. SRC-09 supplies a reusable leading-monoid Hilbert criterion and complete D5+A1/D4+A1 sources with 25/18 generators. IMG-19 supplies an involution source lemma and finite modules for even blocks. These are effective exact methods in the stated cases; a uniform algorithm with proved termination, structural image formulas and ambient weight-image cokernels remain goals. | SRC-01/03/08/09, IMG-10/11/12/19/20, API-02/04 |
| OPEN-10 | Which parts of the source classification extend to other isogeny forms or reductive groups? | A theorem using the actual character lattice and all trace-nondegeneracy hypotheses, including central torus directions where relevant. | SRC-01/02, GEO-05; [scope audit](TRACE_SOURCE_AUDIT.md) |
| OPEN-11 | What are the target branch loci and nonproperness loci of the explicit Springer quotient maps? | Compute the images/closures of critical loci and account for fibers escaping to the boundary. GEO-16 determines the maximal finite target locus of the full polynomial-spin group map and gives the branch criterion on its finite presentation. Equality of generic degrees does not transfer this finite-locus theorem to the adjoint quotient. A Spin_4 example explicitly separates genuine branching from a scalar-model artifact. | GEO-03/16, CASE-07/08 |
| OPEN-12 | Which invariant localizations suffice for the fixed Springer-pulled harmonic space of a generalized Cayley map? | GEO-13 supplies the written simple-group global-regularity classification, with external review and priority still unverified. KM already equates global harmonic separation with global regularity preservation and gives full-Jacobian localization. GEO-12 gives the sharp determinant localization for the Sp determinant-power family. The remaining question here is minimal localization for other generalized Cayley maps and extension across critical points that preserve regularity. Arbitrary alternative harmonic complements are outside the user-selected scope; no new global positive case is claimed by localization. | BASE-04, GEO-12/13; [classification](REGULARITY_CLASSIFICATION.md), [sharp symplectic localization](SYMPLECTIC_HARMONIC_LOCALIZATION.md), [source audit](CAYLEY_LITERATURE_AUDIT.md) |
| OPEN-13 | Which uniform exceptional image patterns survive beyond the currently checked parabolics? | The finite relative E7 classification is complete: IMG-20 covers all 127 proper parabolics, with the original uniform polynomial on 112 and separate formulas on fifteen. IMG-19 proves a common even-block formula with a halved-block correction, also expressible using C3 Weyl polynomials. A geometric folding explanation, structural proofs of the equal index corrections and first-gap pattern, and extensions to other root data remain open here. In F4/E8 the root and weight lattices agree, so the meaningful next comparison concerns ambient or representation-scaled images rather than a nontrivial Q/X quotient. No arbitrary-rank or literature-priority claim follows from the completed E7 table. LIMIT-07 still blocks the earlier six-generator E6 source shortcut. | CASE-02/04/05, IMG-13/19/20, SRC-09; [complete E7 theorem](E7_ALL_PARABOLICS.md) |
| OPEN-14 | What are the higher equivariant image/Fitting invariants and faithful-specialization criteria? | IMG-10/LIMIT-06 settle a cohomological defect benchmark; IMG-34 gives rational determinants and a type A tensor-scalar family. IMG-36 gives all-rank doubled blocks, Schur generators and integral balanced-product Fitting formulas; API-08 implements these. IMG-31 completes the ordinary symplectic multiplicities. IMG-37 classifies faithful defining SL_m/P1 K-specialization: exactly m=2; otherwise the defect has precisely the primes dividing m. IMG-38 supplies prime-power quotient factors. IMG-39 now proves m Delta_m=0 by an all-rank integral trace recurrence, exact exponent m for every m>=3, and a full-flag/parabolic free-source transfer, with an m*gcd(n_i) bound for all parabolics. IMG-40 determines the complete p-primary pieces in weights d<=p (and d=p+1 for odd p) by a partition formula, and proves f_1^2 Delta_m=0 in every weight. IMG-41 completes the first corrected formula in weight p+2 for all odd p, including the distinct root boundary m=p. IMG-42 proves relative moment cancellation in weight p+3 for p>=5 and a uniform high-coefficient recurrence, and its weight-twelve counterexample rules out blanket relative saturation. IMG-43 completes both actual elementary formulas in p+3 for p>=5, including the root boundary. Still open are full type A defect multiplicities/presentations beyond that range and the higher 2-primary pieces, sharp bounds at excluded parabolic primes, arithmetic primary structure after equivariant moment substitution, general representations and larger flags. Generic Hankel primary decompositions have not been carried through arbitrary specialization. | [Classical API](CLASSICAL_EQUIVARIANT.md), [Hankel proof](SYMPLECTIC_K_BALANCING.md), [rational theorem](OTHER_THEORIES_EQUIVARIANT_K.md), [uniform annihilator](TYPE_A_K_INTEGRAL_RECURRENCE.md) |
| OPEN-15 | Which quantum image lifts beyond the projective benchmarks are geometrically justified and flat? | IMG-32 completes defining SL/Sp projective families, with complete kernels and faithful q=0 specialization. The free full-flag source has a divisor lift. Partial flags with relations or generators at quantum degrees need specified compatible lifts; neither uniqueness nor flatness follows from the benchmarks. | [Source choices and proofs](OTHER_THEORIES_QUANTUM.md) |
| OPEN-16 | How do these representation-map degrees compare with minimum Cayley degrees? | Identify applicable published minima/bounds and clarify what varying rho can achieve. CASE-08 gives degrees of particular maps, not minima over all equivariant rational maps. The 22 October audit verifies Popov's historical Problems 2.2-2.4 but does not verify their 2026 openness; later stable/real Cayley classifications address different questions. | [Degree scope](EXCEPTIONAL_DEGREES.md), [literature-status audit](CAYLEY_LITERATURE_AUDIT.md) |
| OPEN-17 | Can embedded K Smith factors and CK Fitting ideals be classified from (Lambda_rho,tau_rho)? | IMG-27 settles the common kernel, support filtration and total index. IMG-35 gives complete SL3 formulas; IMG-31 now gives the complete ordinary symplectic projective Smith list in every rank. Larger symplectic flags, other representations and other groups remain. LIMIT-11 disproves a lattice-only classification. | [Finite comparison](OTHER_THEORIES_FINITE.md), [SL3 completion](OTHER_THEORIES_SL3.md), [closed symplectic projective formula](SYMPLECTIC_K_ORDINARY_SMITH.md) |
| OPEN-18 | Which modular oriented-image kernels and ranks occur for multigenerator sources? | IMG-28 defines the specified universal lift and proves the torsion-free comparison, with extra modular relations measured by Tor_1. IMG-29 resolves defining type A and IMG-30 resolves the symplectic projective height family. Larger Levi/exceptional height formulas and higher universal Fitting ideals remain; no assertion is made about all possible formal-group source constructions. | [Universal image and specialization](OTHER_THEORIES_FINITE.md), [height theorem](OTHER_THEORIES_HEIGHT.md) |
| OPEN-19 | What unlocalized affine image lattice is recovered from a specified quantum lift under Peterson? | IMG-32 now supplies two quantum families. Their localized transport follows from the published cohomological/K-theoretic correspondences; explicit unlocalized recovery and localization losses need separate arguments. This is distinct from IMG-33's ordinary affine cup-cohomology construction. | [Quantum/Peterson scope](OTHER_THEORIES_QUANTUM.md), [direct affine route](OTHER_THEORIES_AFFINE.md) |
| OPEN-20 | How far do loop characteristic images extend, including central/rotation directions and affine-flag sources? | IMG-33 gives closed A/C contents and finite-parabolic convolution. Plain and twisted pointwise loop Springer maps already follow by base change of finite theta; an explicit constant-loop counterexample blocks naive right-Iwahori descent. Higher loop generators, other groups, central/rotation extensions and a compatible affine-flag polynomial-character source remain. Ordinary infinite matrix traces are unnecessary for the raw loop map. | [Affine image theorems and pointwise loop distinction](OTHER_THEORIES_AFFINE.md), [folding compatibility](OTHER_THEORIES_FOLDING.md) |
| OPEN-21 | In the symplectic primitive middle-exterior zero model, does the reduced completed local fiber equal the component C at every point of C? | Conjectured: no extra reduced branches meet C, while singular infinitesimal thickening is allowed. GEO-34 proves this on the regular-unipotent locus in every rank and at all points for m=1; higher-rank singular strata remain unresolved. Local isolation of t in the torus fiber is a sufficient route. First test the m=2 singular strata. The separate all-rank noncollision question would simplify C to t U(H); finite exact checks through m=40 are not a proof. | [Precise conjecture and test](SYMPLECTIC_FIBER_COMPONENT.md#6-conjecture-and-a-concrete-test) |
| OPEN-22 | What additional information can the full branching character give about generic regular fibers and critical values? | Generic nonemptiness and every excess dimension for the adjoint map are settled. The [finite root-data count](ADJOINT_ORBIT_COUNT_RECURRENCE.md) settles generic regular-orbit counting at the level of a recurrence, with a [closed block formula in type A](SL_ADJOINT_REGULAR_ORBIT_COUNTS.md). Finding effective block formulas in the other classical families, determining special critical values, and treating other representations remain open in general. A generic target for the torus Levi gives the generic degree problem. | [Closed classification](ADJOINT_GENERIC_EXCESS_CLASSIFICATION.md), [Partial traces](ADJOINT_PARTIAL_TRACES_AND_EXCESS.md), [Critical-value stabilizers](ADJOINT_NONEMPTINESS_CRITICAL_VALUES.md) |
| OPEN-23 | Do the high-monomial ideals J_e give every integral defect-restriction kernel K_e, and hence short generators for the whole normalized B/D square saturation? | IMG-46 proves J_e subset K_e uniformly and K_ell=(e_ell^c). IMG-47 proves equality for all layers when ell<=2. In general the candidate ring has at most binom(2ell,ell) R-module generators independent of the larger block. The remaining case ell>=3, 1<=e<ell requires integral straightening or a counterexample. An exact exterior-power Toeplitz model isolates the missing primitivity/rank statement. Finite tests and characteristic-zero current-algebra analogies do not close the integral gap. | [Precise theorem and conjecture](CLASSICAL_SATURATION_GENERATORS.md), [two-head proof](CLASSICAL_TWO_HEAD_GENERATORS.md) |

## Resolved questions and earlier routes

| Earlier question | Current resolution | Remaining distinction |
| --- | --- | --- |
| Is the full torus character source always generated in degree one? | SRC-01. | This does not imply degree-one generation after Levi invariants or saturation after the Borel map. |
| Can irreducible exceptional source lattices be classified uniformly? | SRC-02, in fact in every finite simple type. | Direct sums require OPEN-04. |
| Is the general normalized type B partition formula only conjectural? | IMG-03 and its integral prefix proof close the gap. | The historical file name TYPE_B_CLOSED_CONJECTURE.md is retained; it no longer denotes a current conjecture. |
| Does the full normalized type D formula still have an even-tail gluing gap? | IMG-05 closes it in the stated range. | PART-01's stronger conditional route remains a separate question. |
| Are type C two-step joint saturation and primitive sums only experimental? | IMG-08 supplies the arbitrary-rank argument. | B/D ambient joint saturation is false; OPEN-07 asks for its factors. |
| Is the E7 adjoint degree missing a full exact fiber check? | CASE-08 includes a completed prime-32003 count, independently recounted. | The characteristic-zero proof is geometric; a second-prime E7 adjoint count is not recorded. |
| Is full literal-source Borel integrality still an extra unproved hypothesis in the normalized source-theorem scope? | SRC-08 proves it. | Arbitrary selected rationally normalized sources still require separate checks. |
| Must a conservative good-prime theorem exclude primes dividing the Levi Weyl-group order? | IMG-10 uses integral divided-difference lifts and does not require that exclusion. | Bad-prime exponents are not classified by this bound. |
| Does every equivariant image specialize faithfully to its ordinary image? | LIMIT-06 supplies an SL4/P1 counterexample, with first kernel Z/2 in degree five. | Conditions eliminating or controlling the kernel remain OPEN-14. |

## How to choose the next calculation

Start with a precise general question above and the obstruction that prevents
a proof. Choose a case that discriminates between competing mechanisms, and
retain its exact source lattice and normalization. Record the result as a
finite test until a separate argument establishes the general statement.
F4, E8, additional representations and more parabolics are useful test cases
for this purpose, not automatic substitutes for a structural result.

The full-paper project remains on hold. This ledger, the supporting proof
notes and the API can develop independently of writing a new paper.
