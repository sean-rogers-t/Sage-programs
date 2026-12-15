# E6 inverse monodromy research record

13 December 2026, 18:45–21:45 UTC (12:45–3:45 pm Chicago).
The goal was to remove the finite-exception clause of
[the earlier E6 result](WALL_FIELD_E6_COMPLETE.md) for each
nonzero dominant integral highest weight of the simply connected
complex group, including actual inverse points and simultaneous lists.

## Starting point

The six fundamental rays and twelve simple tangent supports have
effective proofs. This leaves 45 mixed supports, 27 modulo diagram
symmetry. The [sign theorem](WALL_E6_JOINT.md) would close the
joint classification as soon as the individual packet action
contains the alternating group. The first question is whether the
critical factor through the vertex fold is large enough for the
[adjunction argument](WALL_ADJUNCTION.md). One needs no assertion
that a meridian exchanges exactly one pair. A second question is
how the orbital and finite permutation arguments extend beyond
independent tangent letters.

## Outcome of the three-hour session

**The E6 geometric monodromy classification is complete within
the project proofs.** Start with the [reader's guide](E6_ALL_GUIDE.md)
and [theorem with its decision procedure](E6_ALL_CLASSIFICATION.md).
The theorem quantifies over every nonzero dominant integral
highest weight, on the simply connected complex group, and
over every finite list with one target and the actual trace
normalizations. There is no exceptional finite set in this
group assertion. The older large-label proof is unnecessary
for it. No extra permutation obstruction or counterexample
was found. The condition on the vector of total rotations
is necessary even when the packet permutations are independent.

**Separate questions.** The theorem computes the group from
the representation by finite algebra. No short formula in
the six labels for all its numerical inputs is claimed.
For a single transposition as actual local inertia, the
[asymptotic theorem](ALL_SUPPORT_SINGLE_FOLD.md) still has
possible finite exceptions. A generic critical value could
come from several critical points. None of the finite
calculations below disposes of this last possibility in
every weight. The all-types conjecture remains open.

### What was independently checked

| Obligation | Primary argument | Second check and its scope |
|---|---|---|
| 45 mixed supports and a simple distinguished factor | [First layers](E6_ALL_VERTEX.md) | [Cofactors and polytope adjacency](E6_ALL_VERTEX_REVIEW.md), together with exact layer checks |
| Possible edge zeros in unbounded labels | [Two scales](E6_ALL_EDGES.md) and the four rows of §3B of the theorem | [Edge audit](E6_ALL_EDGES_REVIEW.md), [free nodes](E6_ALL_FREE_REVIEW.md), [retained faces](E6_ALL_BRANCH_TOUCH.md). The 829 numerical pencils are controls on the symbolic proof |
| A required width in at least one end direction | [Alternant and coefficient exclusions](E6_ALL_SIEVE.md) | [Demazure and whole-product gcd](E6_ALL_SIEVE_REVIEW.md). Both searches exhaust a derived finite obstruction |
| From leading sheets to the alternating group | [Radial slices and orbitals](E6_ALL_BRANCH.md) | [Leading equations](E6_ALL_BRANCH_REVIEW.md), [labels, adjunction and balanced D5](E6_ALL_GLOBAL_REVIEW.md) |
| Joint signs and actual lifts | [Triangular signs](WALL_E6_JOINT.md) and [cubic descent](E6_ALL_JOINT.md) | [Weighted sign audit](E6_ALL_SIGN_AUDIT.md) and [independent end-to-end review of the implications](E6_ALL_FINAL_REVIEW.md) |

In the first width search the numbers of partial assignments
are \(23,24,300,1192,1668,257,0\). The alternate primes check
the same code. The independent implementation gives
\(23,214,731,652,19,2,0\) with stronger edge input, a different
order of variables and different necessary divisibilities.
Four of the 27 representatives already fail the individual
bounds. The terminal zeros are the conclusion. A numerical
check on a box of Dynkin labels would not establish this.

The new review uses the six one-node and twelve simple tangent
cases from the earlier project. It checks applicability of
those results. It does not rederive every inherited proof or
the external classifications. For the published construction
and character equation see [Kostant–Michor](https://arxiv.org/pdf/math/0109066)
and [Rogers, Theorem 1](https://arxiv.org/pdf/1701.01538).
The varieties of minimal degree input is discussed in
[adjunction](WALL_ADJUNCTION.md), compare
[Eisenbud et al., Theorem 0.1](https://arxiv.org/pdf/math/0404517).
For the doubly transitive list compare
[Buekenhout et al., Table 4](https://cage.ugent.be/~hvm/artikels/36.pdf#page=16).
These references do not supply the new mixed-support deduction.
There is no claim of a comprehensive priority determination,
external review or formal proof verification.

### Last research phase

The [specialization result](E6_ALL_SPECIALIZATION.md) explains
what happens over a number field, with a different quantifier
from the geometric theorem. For a fixed list and general path
of pole degree \(m\), the set of exceptional closed points of
degree below \(18m\) is finite. At equality the minuscule cubic
can cause infinitely many losses. Its
[section criterion](E6_ALL_LIE_REVIEW.md), §5, and the
[plane obstruction](E6_ALL_PLANE.md) distinguish the ordered and
Lie paths. The sharper bounds concern the original isogeny.

Several attempted shortcuts fail. A full symmetric group on
the zeros of the degree-\(27m\) determinant cannot be assumed
for ordered paths, where it is a product of 27 sections.
[Triple twists](E6_ALL_CUBIC.md) give a different proof on
a rational base. The arithmetic argument on arbitrary bases
uses the [residual divisor](E6_ALL_PATH_PENCILS.md), §7.
The degree-27 ternary determinant of a general Lie plane
cannot be treated as an arbitrary ternary form. Even before
quotienting by conjugation there are only 234 input parameters
against 406 coefficients. Instead the
[dualizing calculation](E6_ALL_PLANE_REVIEW.md) handles
nonreduced intersections, and [a separate matrix rank proof](E6_ALL_PLANE_AUDIT.md)
of the high-support case gives rank 212 against a bound 197.
The specialization argument was reviewed separately with the
ground-field involution, relative degree after constant
extension, marking subgroups and the index-three conclusion.

### Final check of the joint statement

The [field corollaries](E6_ALL_CLASSIFICATION.md), §4, are
geometric and use a common target. As a check on the component
count, take \(k_i\) occupied packets in each triple entry.
In the group of independent rotations fixing all packet labels,
the space of rotations has dimension
\(\sum_i(p_i-1)+\dim B\). Its kernel on the prescribed packets
has dimension
\[
   \sum_{i\notin D}(p_i-k_i-1)+\dim B-\dim\operatorname{pr}_D B ,
\]
with the sum over incomplete triple entries and \(D\) the
complete ones. Subtraction gives codimension
\(|D|-\dim\operatorname{pr}_D B\) in the possible
\(\sum_i k_i\) translations. Permutations fixing the tuple of
packet labels contribute no further identifications. This
agrees with the orbit argument. Over arithmetic constants
one must first account for the possible common cyclotomic
field. The marked versions also share the marking.

### Reproduction

From the directory containing this file, with Sage, GAP and the
dependencies of the existing project installed, run

~~~sh
PYTHONPATH=src:tools python3 tools/replay_irreducible_monodromy.py --full -j 4 --out irreducible-monodromy-verification.json
PYTHONPATH=src:tools sage -python tools/verify_irreducible_notes.py
PYTHONPATH=src:tools sage -python tools/verify_exceptional_degree_release.py
~~~

The [calculation record](irreducible-monodromy-verification.json)
includes commands, normalized source hashes, return codes and
output tails. All 314 commands passed, including 45 added for
this E6 proof suite. The session used the optional content-keyed
cache for unchanged successful runs. The command printed above
omits the cache for independent replay. The [documentation record](irreducible-monodromy-documentation.json)
checks local references, executable examples where marked and
source hashes. There are 431 documents in that manifest,
including 70 new E6 notes. The [release audit](release-0.22-verification.json)
binds the modified research ledger and proof status. These
checks have different scopes. Passing them does not decide
the correctness of mathematical prose.

**Next target.** For E7 examine the leading determinants for
the remaining supports and seek the uniform width and pair
criterion in the [guide](E6_ALL_GUIDE.md). The exact joint
signs and lift results are available there already, making
alternating containment the key new input.

## Earlier checkpoints, newest first

The entries below describe the state at their respective times.

## Checkpoint, 21:08 UTC

Two independent approaches now give [uniform degree growth](E6_ALL_GROWTH.md)
and the [minimum theorem](E6_ALL_MINIMUM.md). They show that
the E6 adjoint minimizes packets, but the minuscule pair minimizes
the actual degree. The [sign estimate](E6_ALL_SHARP_AUDIT.md)
also separates the second smallest sign degree. The
[asymptotic irreducibility proof](E6_ALL_RIGIDITY.md) has a
[second derivation](E6_ALL_RIGIDITY_REVIEW.md), including the
preservation of the distinguished prime under arbitrary isogeny.
A [determinant formula](E6_ALL_CYCLE.md) tests the local
single-transposition question for a fixed input. The earlier
asymptotic single-fold theorem still has possible exceptions.
The four new scripts in the fourth cached replay all passed.
The [final group review](E6_ALL_FINAL_REVIEW.md) found no
structural defect. Follow-up arithmetic arguments under review
remain separate from the group and degree conclusions.

## Checkpoint, 20:45 UTC

The [five full-volume cases](E6_ALL_FULL_FOLDS.md) have
a separate single-fold proof. The fixed-degree line arguments
now have a [second Hessian check](E6_ALL_HESSIAN.md) and a
[review of the equality case](E6_ALL_ENDPOINT_AUDIT.md).
The [finite field distributions](E6_ALL_FINITE.md) have an
[independent extension-field calculation](E6_ALL_FINITE_REVIEW.md).
The most recent cached replay passed, including the fold,
Hessian, marking and skew tests. The final review is checking
the actual packet theorem again and independently bounding
branch degrees. The remaining hour also allows testing the
sharpness of these bounds. These are working results.

## Extension check, 20:26 UTC

The two arithmetic arguments started with the index bounds on
lines and extended through [interpolation](E6_ALL_INTERPOLATION.md)
to \(d<5m\) on general paths with pole degree \(m\). The
[orthogonal wall argument](E6_ALL_SKEW.md) gives \(d<20m\)
on Lie paths when a packet projection is intransitive. Its
finite nonvanishing checks pass at two primes. The
[marking and cubic review](E6_ALL_LIE_REVIEW.md) explains the
additional limitations coming from other subfields. The ordered
endpoint \(d=5m\), the comparison to highest invariant lines
and further independent audits are in progress. These extensions
are separate from the already established geometric group.

## First hour, 19:45 UTC

[The consolidated classification](E6_ALL_CLASSIFICATION.md)
now gives the full individual and joint geometric actions on
actual inverse points. Its proof uses the original effective
packet maps, on all 63 supports and with no bound on positive
labels. It replaces the older asymptotic result for the group.
The existence of a **single-fold meridian** in every weight is
a stronger question and remains separate.

The decisive finite test in the [width calculation](E6_ALL_SIEVE.md)
and its [independent reconstruction](E6_ALL_SIEVE_REVIEW.md)
leaves zero admissible assignments. The second uses Demazure
strings, a different prime, a different choice of line, entire
products in place of factor assignments and a fourth coefficient.
The vertex and free-node reviews found two mistakes during
development. One must impose a zero mass component before
diagonalization at a one-mass coincidence, and keep the angular
multiplier when comparing shared components. Both are included
in the saved proofs. A later correction in the last-pair
Schur complement has degree \(2m\) and leaves the degree
\(m+1\) obstruction unchanged. See the
[free-node audit](E6_ALL_FREE_REVIEW.md). The
[global audit](E6_ALL_GLOBAL_REVIEW.md) supplies a different
balanced-16 certificate, including the direct degree \(208-60=148\),
and an analytic comparison of the actual labels.
The [independent sign audit](E6_ALL_SIGN_AUDIT.md) constructs
a different invariant valuation and a separate calculation for
the final plane entries. No gap in the geometric group conclusion
is known from these checks.

Additional work in progress concerns
[finite torus covers and integral logarithms](E6_ALL_ISOGENIES.md),
[restrictions in the target](E6_ALL_RESTRICTIONS.md),
[sign degrees](E6_ALL_SIGN_DEGREE.md) and
[arithmetic specialization](E6_ALL_ARITHMETIC.md).
The finite computations for the new proof suite are being
integrated in the project verifier. Next check the affine
comparison of packet fields and the stronger movement bounds,
and complete the independent checks of the additional results.

## Intermediate record, 19:09 UTC

The [vertex proof](E6_ALL_VERTEX.md) isolates a distinguished
prime on every mixed support. For all mixed supports the
[permutation reduction](E6_ALL_BRANCH.md) now asks for a
single direction in which its width is at least five times
the width of the orbit hull, or a proof that the remaining
factors cannot give other nonconical ramification.

* [Curvature and shorter strings](E6_ALL_EDGES.md) use the
  different scales one and two on the neighbors and the other
  active nodes. The [independent review](E6_ALL_EDGES_REVIEW.md)
  detected collisions with the only mass root. The proof now
  imposes the height equation before diagonalizing in that case.
* [Incident inactive edges](E6_ALL_TOUCH.md) use a retained
  character zero and two shared-direction tests. The additional
  term in the last-pair calculation matters because an inactive
  predecessor can increase a shifted deficit by one.
* [The outer cases](E6_ALL_OUTER.md) and
  [the bridge at consecutive free nodes](E6_ALL_BRIDGE.md)
  address some remaining nonreal string roots. The free-edge
  proof at a junction, the finite width proof and independent
  verification of the whole argument are still pending here.
* [The joint action](E6_ALL_JOINT.md) uses the existing
  independent signs with an additional cubic-field argument.

This is a checkpoint, not a declaration of completion.
