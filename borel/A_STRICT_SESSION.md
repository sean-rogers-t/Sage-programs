# Type A inverse monodromy, December 14, 2026

## Objective

Work from 17:33:15 to 21:33:15 UTC, 11:33 am to 3:33 pm
in Chicago. The problem is to classify the geometric inverse
permutation group of the trace-normalized Springer–Cayley
maps on strictly dominant irreducibles of \(\mathrm{SL}_n\)
in arbitrary rank, including finite lists over one common
moving target. Audit the proofs and then move to chamber
walls on success. This work stays local.

Write \(r=n-1\), \(P=X^*(T)\), \(Q\) for the root lattice
and \(\lambda=\sum d_i\omega_i\), \(d_i\ge1\).
The [Kostant–Michor construction](https://arxiv.org/abs/math/0109066)
and [Rogers's formula](https://arxiv.org/abs/1701.01538)
give \(F_\lambda=D\chi_\lambda/c_\lambda\) in a common
invariant metric, with \(c_\lambda\) the trace scalar.
Group solutions over a general regular semisimple target
lie on its centralizing torus. The target bases are the
ordered Cartan, its simultaneous Weyl quotient and the Lie
algebra. The character lattice on the effective torus is
\(Q+\mathbb Z\lambda\).

## At the start

The [guide](IRREDUCIBLE_MONODROMY_CLASSIFICATION.md) and
[simultaneous reduction](REGULAR_LIFT_AND_SIGN.md)
give the individual and simultaneous alternating lower
bounds in rank at least four. They also give an exact
abelian test. Lower ranks have individual and joint
results. Remove repetitions and dual copies identified by
a central minus sign. The questions are as follows.

1. Is there always an odd permutation on the orbits of
   the generic deck group, called packets? Do all these
   signs occur independently with zero lift totals?
2. Which remaining abelian totals occur on each base?
3. Is a generic critical value on a selected nonconical
   branch the image of one ordinary fold modulo deck?
   This would be stronger than the group conclusion.

The [real argument](REGULAR_REAL_ODDNESS.md) needs
additional hypotheses. The [asymptotic argument](FINITE_EXCEPTION_MONODROMY.md)
leaves finitely many unenumerated exceptions per fixed
root system. The [common perturbation theorem](COMMON_QUADRATIC_PERTURBATION.md)
does not imply the result on specializing the multiplicities
back to an irreducible character. These gaps guide the
initial choice of paths. The proof target is uniform in
both the rank and the labels.

## First checkpoint

The [two singleton theorem](A_STRICT_CONTACT.md) and
[review](A_STRICT_CONTACT_REVIEW.md) prove the joint packet
assertion when \(n=2^k+2,\ k\ge2\), including twisted packets.
The [angular argument](A_STRICT_CONTACT_HEIGHT.md) addresses
equal heights on the ridge. The [one-letter test](A_STRICT_LIFTS.md),
[congruence](A_STRICT_LIFT_REDUCTION.md) and
[translation family](A_STRICT_LIFT_FAMILY.md) concern the lifts.

The [first scale](A_STRICT_PARITY.md) led to the
[transverse estimate](A_STRICT_TRANSVERSE_SCALE.md) and
[review](A_STRICT_TRANSVERSE_REVIEW.md). Two smaller letters
give a reciprocal monomial. The [harmonic theorem](A_STRICT_HARMONIC_CONE.md)
leaves a [tangency](A_STRICT_PARITY_VERTICAL.md). The
[cycle expansion](A_STRICT_CYCLES.md) gives degree and support
constraints. Anisotropic changes can lose harmonicity in one
variable. The [pole test](A_STRICT_CONTACT_POLES.md) and
[shape theorem](A_STRICT_PARITY_NEWTON.md) constrain that
case, with [further corrections](A_STRICT_PARITY_CORRECTION.md).
The [exact tests](tools/check_a_strict_transverse.py) check
67 pairs by Schur branching, differentiate the wall drift
and include negative controls.

## Classification checkpoint

See the [theorem and proof map](A_STRICT_GUIDE.md) for the
hypotheses, bases, deck groups and the remaining restrictions
on joint lists. The new all-rank results treat every entirely
self-dual list and every list of inputs each having at most
three odd labels or having all labels odd. For \(4\nmid n\)
these two list families can be combined freely. The proof
for all labels at \(n=2^k+2\) is independent. Together with
the earlier small-rank work this settles every strict list
through \(n=6\). Actual inverse groups in these ranges are
obtained from the joint abelian totals. An odd fold count
suffices for a packet sign. This does not prove that the
generic local count is always one.

The independent reviews required corrections. A shifted
exponent in the ridge argument needed the remaining
displacement term. The equality count for the two-pair
method needed a curvature argument. In the arbitrary-label
route a quartic estimate cannot be extrapolated to larger
faces, since a five-letter block already permits order six.
The checks on the [cycle expansion](tools/check_a_strict_cycles.py)
and [pinned cycles](tools/check_a_strict_pinned_cycles.py)
test necessary conditions. Bounded relations can hold and
these algorithms do not eliminate every positive angular rank.

## Last checkpoint and audit

For the adjusted radial line with \(q=0,\ C<\rho,\ p<\rho\),
the polynomial degree is two. This statement concerns the
projected output, not the degree of a Springer map. The
[latest proof](A_STRICT_RADIAL_ZEROS.md) gives \(N\ge4\),
\(2\le g\le N-2\), \(n\ge N+6\) for the residual curve.
It uses a logarithmic differential, an endpoint evaluation
argument and an obstruction from a real rational subcover.

The [normal-level review](A_STRICT_CONTACT_RADIAL_VARIATION_REVIEW.md)
caught a dimension error. The unit constraint alone gives
\(k\ge1\), not \(k\ge2\), because the equation involving
the exposing direction may already follow from a repeated
slope. Two independent equalities are now forced by
incidence, justifying the stronger numerical bound separately.
The [residue approach](A_STRICT_PARITY_RESIDUE.md) is a
parallel restriction on deformations. Its genus-one
inequality only needs \(r\ge N+5,\ k_b\ge2\) when applied
with the later incidence result. The variation inequality
alone would not supply those two bounds. The independent
genus-two argument there uses the unique double cover.
The proof via zeros excludes both extreme genera without
relying on the residue calculation.

The replay recorded 464 passing commands, including 34
strict type A checks, with cached results for unchanged
inputs. The Sage environment required explicit polynomial
substitution and pivot counts from row reduction in place
of newer SymPy interfaces. The code checks exact identities
and finite controls. None is an automatic proof of geometric
monodromy. Reviews are internal, with no external review
or priority claim.

## Stop and next step

The session was interrupted just before the scheduled end.
The final save and verification were completed after resumption.
No chamber-wall work was started. The all-rank sign and
independence theorem is open for the remaining strict inputs.
One test outside the new uniform coverage is \(\mathrm{SL}_7\)
with labels \((1,1,1,1,2,2)\). This is a gap in coverage,
not a counterexample or a claim of individual undecidability.

First try to exclude a split common line with *unequal*
constant terms and changing bounded class. Two letters with
both linear and constant differences nonzero agree at a real
nonzero parameter, so their signs must agree along every real
sheet on that half-axis. The fixed-class case was exactly
what supplied the cubic obstruction. Even success on this
route leaves the larger pin and positive angular cases in
the guide, plus the outstanding mixed-list comparisons.
