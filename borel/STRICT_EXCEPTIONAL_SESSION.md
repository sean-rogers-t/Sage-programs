# Strictly dominant exceptional monodromy research record

## Contract

Run 3 December 2026, 15:55:53–18:55:53 UTC. Work locally. Main question is the geometric inverse permutation group of the trace-normalized Springer–Cayley map in **each** irreducible strictly dominant representation of simply connected E6, E7 and E8. Include all lifts and all three bases. Separate project deductions from published inputs. Independently check critical steps. Use any remaining time for deeper audits and consequences. Earlier entry points are the [classification guide](IRREDUCIBLE_MONODROMY_CLASSIFICATION.md) and [review](IRREDUCIBLE_MONODROMY_REVIEW.md).

## First checkpoint

Candidate uniform E6 argument. Use the two-dimensional fixed torus of D4 even sign changes, with ordinary conjugation. At a projected vertex there is a real fold. Any other invariant contribution must have the same target and normal. Edge competitors can be excluded by explicit D5 divided differences and a valuation argument including the parallel case. Proof split between [main argument](E6_SIGNED_SESSION.md), [edge multiplicities](E6_AXIS_SESSION.md) and [parallel case](E6_PARALLEL_EDGE.md), under construction and audit. Odd critical degree suffices because of the earlier alternating theorem. It remains weaker than a single critical inverse. A triple-lift total in the central-trivial non-self-dual case has a terminating norm test. Seek a sharper structural description.

Proposed stronger comparison. If two nonconical branches coincide, specialize both over the vertex arc of the larger projected height. Compare all real fixed contributions, forcing equal ordered projected vertices. Vary the four transverse outputs. The first asymptotic coefficient is a positive analytic function on the interior of the D4 weight polytope, diverging at its boundary. Recovering that function from the branch would recover the remaining labels and separate every E6 pair. Check this in detail, including resonant edge orders and transfer of the whole germ.


## Second checkpoint, 16:20 UTC

Full individual E6 proof assembled and cross-read. Repaired an order comparison at 7q<h in the parallel case, using mixed and angular Hessian entries first. [Joint E6](E6_JOINT_BRANCH.md) succeeds even for incomparable highest weights. The [independent review](E6_BRANCH_GEOMETRY_SESSION.md) recovers the transverse character also by Taylor series. [E7](E7_SIGNED_PLANE.md) has an analogous all-list theorem, now needing final cross-review. [Central total](E6_TOTAL_SESSION.md) supplies actual full-wreath examples including (9,1,3,1,1,1), independently checked in [a second derivation](E6_TOTAL_AUDIT.md). A general boundary Euler formula and smooth-face stretches are in progress. This goes beyond an exact but unwieldy norm decision. Prior individual E7 and E8 groups remain as stated. The strictly dominant **individual** goal appears mathematically met, subject to audit. Keep working until the timed deadline.

Joint E8 is stronger. In the D6 plane the [D7 edges](E8_D7_EDGE_SESSION.md) and [E7 pin](E8_E7_PIN.md) have candidate exclusions. Remaining is a possible high-order real negative zero of an E7 character on its highest-root torus, away from the pin. We are trying to use the ambient Casimir and the entire smooth image sheet instead of classifying these zeros. [Harmonic boundary tool](E8_HARMONIC_BOUNDARY.md) gives arithmetic specialization, preservation of repeated factors, and a real obstruction if a repeated factor dominates transverse parameters. Current difficulty involves a purely transverse leading harmonic term and a possibly vertical repeated factor. This has no bearing on individual E8.

Before cutoff update all high-level status/ledger and guides, independently test the assembled results, check documentation and relevant release audit, preserve all local work. No commits or external communication. Session deadline 18:55:53 UTC.


## Third checkpoint, 16:29 UTC

There is now a proposed **all-list theorem** including E8. [Synthesis](E8_JOINT_BRANCH.md), [scaling](E8_SCALE_SESSION.md), [real boundary argument](E8_HARMONIC_BOUNDARY.md), [pin check](E8_E7_PIN.md). High angular vanishing can be treated by the Casimir equation combined with a repeated-divisor obstruction for a limiting harmonic polynomial and the positive convex transverse vertex profile. This is the most demanding extra argument and is under separate audit. Neither it nor the E7 joint proof is needed for the individual classification.

[Oriented Euler theorem](BOUNDARY_EULER_ROTATIONS.md) gives two finite tests for the remaining E6 total. [Full volume](E6_FULL_VOLUME.md) and [stretch theorem](E6_STRETCH_TOTALS.md) explain additional zero-total families. Work now includes independent validation, literature comparison, structural consequences and consolidation. Do not confuse the full-volume condition for the seed with the degree of the strictly dominant stretched representation.


## Fourth checkpoint, 16:40 UTC

An independent audit of the difficult E8 scaling argument is [here](E8_SCALE_INDEPENDENT_AUDIT.md). [Fixed rotation congruences](FIXED_EULER_ROTATIONS.md) reduce the remaining E6 tests with an adjacent tied pair to dimension four. All full-volume seeds in [E7 and E8](E78_FULL_VOLUME.md) also have a proposed classification.

Separate breakthrough for a related family. The [projection theorem](SCALAR_PROJECTION_THEOREM.md) proves a common polarization and an exact degree-drop formula for division by the shifted trace. The [tropical pencil](ADDITIVE_TROPICAL_PENCIL.md) recovers the degree and rotation tests independently (corrected the parameter infinity at the deleted level). This leads to a [simultaneous theorem](SHIFTED_TRACE_MONODROMY.md) for all simple groups and all nontrivial irreducibles with a common general shift. It does **not** establish the same classification for the original additive projection. The connection does give a precise comparison of rotations from the original map and its leading scalar norm. Further checks and consequences in progress. Time left roughly 135 minutes, deadline unchanged.


## Fifth checkpoint, 17:10 UTC

[Main theorem](STRICT_EXCEPTIONAL_MONODROMY.md) now covers finite lists on all three bases. The independent E8 review passed with an alternative to an approximation step. A first batch of 24 new checks passed. Running the full suite afresh. See the main proof guide for what is deductive and what can be mechanically replayed.

A second route gives [one critical packet](FINITE_EXCEPTION_MONODROMY.md) in every fixed simple type of rank at least three outside finitely many strictly dominant weights. The [independent review](SINGLE_FOLD_INDEPENDENT_REVIEW.md) supplies a route to bounds in principle. The finite exceptional set remains uncontrolled in practice. This stronger local result is not needed for the exceptional theorem. Further work is testing extensions to walls, generic degree on arbitrary stretches, and the other classical types. Distinguish parity of the number of critical packets from uniqueness, and both from the alternating subgroup and total rotations required to compute actual permutations.



## Sixth checkpoint, 17:34 UTC

The stronger [stretch degree and period theorem](STRETCH_QUASIPOLYNOMIAL.md) now uses a single fixed resolution at **every** integer by the [log adjunction equality rule](STRETCH_ALL_LEVELS.md). A [uniform congruence](STRETCH_UNIFORM_CONGRUENCE.md) removes all additive E6 totals whenever six divides all shifted labels, with no smoothness or size hypothesis. Three alone restricts every list to one possible common vector of sums. The [odd-stretch calculation](E6_ODD_STRETCH.md) proves that this one vector can be nonzero. I checked its local mechanism by a separate [projected Newton formula](NEWTON_PIN_FORMULA.md). A stronger [parity rule](E6_PARITY_CHAMBERS.md) is under audit, including the [same-parity corner](E6_S_PIN_CORNERS.md).

There is also a candidate unrestricted B,C determinant theorem. The [special end](BC_SPECIAL_END.md) and [main-chain proof](BC_MAIN_CHAIN_UNRESTRICTED.md) have cross-checks, including independent reviews. The new exact C4/C5 determinant tests passed. The [mixed integer](INTEGER_MIXED_PLANE.md) and spin proofs give odd meridians. Together these cover all strict B,C,D packet permutations subject to the final dependency review. [Inactive chains](INDEPENDENT_ZERO_SINGLE_FOLD.md) extend the finite-exception geometry onto many chamber walls.

The first 113-entry full run exited successfully, but WSL cleared its temporary cache on shutdown. Regenerate the durable report with all later tests. Finish the proof guides, ledger and release review. The deadline remains 18:55:53 UTC. Everything is local.


## Seventh checkpoint, 18:02 UTC

The all-list geometric classification is now accompanied by a [split arithmetic theorem](STRICT_ARITHMETIC_MONODROMY.md), [prescribed cubic specializations](PRESCRIBED_CUBIC_SPECIALIZATION.md) and a [one-parameter theorem](STRICT_LINE_MONODROMY.md). In E6 on the shifted three-sublattice, the [27 integers](E6_HEIGHT_RULE.md) give the exact common column. One minuscule determinant accounts for the shared field. Its generic specialization can retain a fully independent Weyl field. Separate checks cover the corner, threshold table, density, Kummer descent, Jacobians and line restrictions.

The [weight convolution rule](WEIGHT_MOMENT_ROTATIONS.md) computes **all** degrees and all strict E6 rotation constraints by finite integer matrices and gcds. This is mainly a structural formula because of the sizes involved. The [degree loss theorem](DEGREE_DEFICIT.md) and [forced inertia](STRETCH_FACET_INERTIA.md) explain what valuation tests can detect. Separate checks included a direct inverse algebra of size 96 and two-sided cancellation. A full 132-entry exact replay completed with no failed commands. More documentation and tests have arrived since, so rerun before closing. Remaining time includes independent review of extensions, simplification and updating the proof guide and ledger.


## Eighth checkpoint, 18:28 UTC

For the strict groups the [highest invariant line](INVARIANT_LINE_MONODROMY.md) gives a single parameter carrying **everything**, including the full independent marking action. The new [low-genus theorem](LOW_GENUS_INVERSE_THEOREM.md) computes every subfield of genus at most one. Its proof uses degeneration, keeping the marking curve fixed and recognizing families of packets by their torus orders. A [second proof](HIGHEST_LINE_PULLBACK_AUDIT.md) avoids the extra permutation classification and reaches the first possible genus of a marking loss. Over number fields this permits a Faltings argument giving the full group outside a **finite** set of numerical values subject to a single exact cubic test. Preserve the scalar in the determinant. Work on sharper genus bounds remains separate.

Ongoing checks include a larger replay with additional graph calculations, final documentation and the release audit. The all-support single-fold and classical realizations go beyond the requested theorem and have a different review status. No files have been published.


## Ninth checkpoint, 18:43 UTC

The [specialization guide](INVERSE_SPECIALIZATION_GUIDE.md) now connects the theorem to **single numerical targets**. On ordinary Lie lines there are only finitely many exceptional algebraic parameters through degrees 6, 9, 15. The [ramification comparison](GENERAL_LIE_LINE_SPECIALIZATION.md) uses the grading on invariants and the published Song–Tucker theorem. On the ordered Cartan itself there is an independent [geometric argument](ORDERED_CARTAN_SPECIALIZATION.md), strengthened by [sectional genus](ORDERED_SECTIONAL_GENUS.md) and by [log forms](ORDERED_LOG_RAMIFICATION.md). The latter gives degrees 3, 3, 4 even with every inverse problem inside the one fixed torus. The [count distribution](INVERSE_POINT_STATISTICS.md) expresses image frequencies after reduction, including the effect of dependencies between E6 entries. The finite-field conclusions use standard Chebotarev after spreading, with the family fixed.

A 151-command replay completed. More checks have since been added. The final pass must include those checks, documentation, release bookkeeping, and review of scope. The strict classification needs none of the arithmetic or sectional genus deductions.


## Closing synthesis and resumption point

**The requested individual classification has a written proof for the entire open chamber in all three types.** Read [the theorem and degree/rotation rules](STRICT_EXCEPTIONAL_MONODROMY.md) and [the proof review](STRICT_EXCEPTIONAL_REVIEW.md). The decisive change was to count fixed contributions to the ambient critical cycle modulo two, including parallel and high-order edges. A real fold on a fixed plane alone was insufficient. This resolves the missing E6 sign. Central rotations require additional arithmetic and both answers occur. The stronger simultaneous comparison also works for any fixed finite list in one type, with possible linear dependencies between E6 sums. It uses a separate separation argument, especially delicate in E8.

The [numerical guide](INVERSE_SPECIALIZATION_GUIDE.md) explains the difference between varying the Lie element, moving within one Cartan, and varying just the highest invariant. The [density formulas](INVERSE_POINT_STATISTICS.md) describe how often actual rational inverse points occur after reduction, with an exact independence test. Two separate additions bring this back to adjoint maps. The [adjoint specialization proof](ADJOINT_ORDERED_SPECIALIZATION.md) determines the smallest nontrivial intermediate genus on a general ordered line in **every exceptional type**. The [mixed comparison](ADJOINT_STRICT_COMPARISON.md) proves independence of the adjoint entry from strict E8 lists and from non-self-dual strict E6 lists. Limits in that comparison come from base points and opposition.

**Best next research target.** Prove primitivity of the ordered action on packets on chamber walls, or exhibit a genuine intermediate field there. An intermediate field means a factorization of the generic packet problem of two degrees greater than one. The [reduction](PRIMITIVITY_SUFFICES_E.md) explains precisely why excluding one would suffice once a single exchange is secure. Start by auditing the uniform nonstrict [single-fold input](ALL_SUPPORT_SINGLE_FOLD.md), especially the phase comparison. Then test an intermediate field by tracing logarithmic forms over a putative block, with their orders at infinity. The new [ramification proof](ORDERED_LOG_RAMIFICATION.md) relies on already knowing full symmetric action to prevent subset cancellation. Reusing that very step to prove primitivity would be circular. The task is to rule out cancellation directly from the weight layers or show where it is forced. Even a proof for large weights leaves an unenumerated finite set requiring another argument. This goal has higher priority than tabulating more specializations.

**Verification and scope.** The full replay includes exact univariate and root computations, graph tests, independent enumerations and older controls. It uses a session-local content-keyed cache for previously passed commands with unchanged listed inputs. Read the [155-command report](irreducible-monodromy-verification.json) and [documentation report](irreducible-monodromy-documentation.json) for what actually ran. A superseded exploratory high-precision classical series computation was stopped after the optimized exact version passed the required orders in all four tests. The older release verifier also passed after refreshing the program records. This binds the legacy release and has no bearing on correctness of the new prose proofs. No numerical check amounts to a formal proof of the geometric or arithmetic arguments. Review was internal. No claim of publication priority, independent external acceptance or effective specialization exceptions is made. This session stayed local with no commit, push or contact.


### Closing cross-checks

At the end of the window I rechecked two E6 weights with different rotation groups on a single shifted ray. The ordinary labels \((50,2,5,2,2,2)\) give full rotations and \((101,5,11,5,5,5)\) give only total zero. I also rechecked the five adjoint infinity profiles by constructing all root facets and comparing normalized volumes, using the previous angular computations for the two types with base points. The [ordered ramification argument](ORDERED_LOG_RAMIFICATION.md) now includes strict finite bounds for polynomial paths in every type. The [ordinary Lie path result](GENERAL_LIE_LINE_SPECIALIZATION.md) gives the exact minimum genus for geometric loss when including the marking. A loss of marking need not affect the inverse permutations. The proof guide ends with a prioritized list for checking the individual, joint and arithmetic claims separately.

The saved reports include the complete registered check set and documentation set for this run, with hashes. The working branch remains at the previous commit. The new research files and updates are local working-tree material.

