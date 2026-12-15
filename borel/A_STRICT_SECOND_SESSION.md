# Strict type A, second research window

The run starts after the confirmed push of the
[previous checkpoint](A_STRICT_SESSION.md), commit
`6fdaffb3a49eed93be64104545c17c3290255e75`.
The time window is 02:27:13 to 06:27:13 UTC on 15 December 2026,
8:27 pm on December 14 through 12:27 am December 15 in Chicago.
Keep the new work local. All research results below are project
deductions. No external review or priority is claimed.

## Fixed target

For \(G=\mathrm{SL}_n(\mathbb C)\), all Dynkin labels positive,
character lattice \(P\) and effective lattice \(Q+\mathbb Z\lambda\),
use the trace-normalized Springer map
\(F_\lambda=c_\lambda^{-1}D_{\log}\chi_\lambda\).
See the [program guide](A_STRICT_GUIDE.md) for the published
inputs, packet symmetries and earlier proofs. Seek a uniform
answer over the ordered Cartan, common Weyl quotient and Lie
algebra for every finite list, after true identifications. This
includes independence of the packet signs and the lift to
actual inverse points, where joint totals are retained.
An algorithmic decision for each fixed input is available.
It does not establish uniform symmetric packet monodromy.

## Starting obstruction

Start with the changing class of bounded slots in
[the previous endpoint proof](A_STRICT_RADIAL_ZEROS.md).
Then return to the other real comparisons, including the
large pin, early angular and positive angular rank cases.
A proof only for one radial line will leave the parent
classification open. Use exact checks to challenge steps and
obtain independent mathematical audits before promoting results.

## First result

The [two-function sign count](A_STRICT_SECOND_SIGN.md)
closes changing incidence. On a totally real cover the ratios
of two slots differing by a nonconstant affine polynomial with
nonzero constant term have matched parity counts at the ends.
The zero count would exceed the degree if any common double pole
occurred. This closes the residual quadratic radial line,
including arbitrary genus. See the independent
[sign review](A_STRICT_CHANGE_REVIEW.md) and
[grid proof](A_STRICT_DEFORM_GRID.md). Together with the previous
exclusions this settles \(j=0,\ c=1+\rho>1,\ p<\rho\).
The positive angular rank and the other pin ranges need
separate arguments.

## Positive angular rank

The [logarithmic projection proof](A_STRICT_ROUTE_LOG.md)
keeps the normal in the old differential argument. Its
polynomial numerator has such low degree that applying the
Jacobian gives zero identically when \(d\le m\) in full
angular rank. One free radial parameter changes the threshold
by one, with an additional dimension loss at equality.

The [cycle proof](A_STRICT_SECOND_CYCLES.md)
gives the contradictory dimension bound in every degree
at least four, including low chords. Cubic maps are covered
by the same argument or by the harmonic binary corollary
of the logarithmic proof, except for a
[borderline quartic potential](A_STRICT_SECOND_BINARY.md).
The mixed fourth derivatives of that potential force a
single block of at most six letters. Its real face order
would have to be both at most three and at least five.
See the independent [cycle audit](A_STRICT_ROUTE_CYCLES.md)
and [binary audit](A_STRICT_ROUTE_BINARY.md).

Consequently a real higher-height competitor must have
\(\lambda(w)=0\) and \(j=0\) in the joint velocity test.
There is no parity or face-multiplicity restriction in this
conclusion. Both the pure radial \(c=1\) and the large pin
\(c>1,\ p\ge\rho\) comparisons need further work.

## The unit radial order

For \(c=1\) the earlier equality case of the angular
test is excluded in the previous checkpoint. For the
earlier angular response, use the
[weighted moving-matrix identity](A_STRICT_DEFORM_PIN.md).
The first and second powers of the velocity give a
zero real variance on the nonzero letters whenever
the three-jet pin test applies and \(0<\gamma\le p\).
If there is one inactive slot it must therefore carry
all the exceptional growth. The
[minor exchange argument](A_STRICT_DEFORM_HEIGHT.md)
then contradicts the marked height choice, since the
largest angular order is below one here. This last
argument suffices on the tie as well, replacing the
longer [translated Euler calculation](A_STRICT_DEFORM_OMITTED.md).
For \(\gamma>p\) the earlier pin and omitted-slot proofs
apply directly.

## The remaining orders

Use the adjusted notation
\(c=1+\rho>1,\ C=\max C_i,\ q=\max_i(C_i-\nu a_i)\).
The large pin and the equal pin are excluded by the
[strict](A_STRICT_CHANGE_PIN.md) and
[equality](A_STRICT_CHANGE_EQUAL.md) proofs with
[independent review](A_STRICT_DEFORM_PIN_REVIEW.md).
For \(\rho\le p<C\), put \(\alpha=C-\rho,\ \delta=C-p\).
The [first variation bound](A_STRICT_SECOND_EARLY.md)
and its [Schur lemma](A_STRICT_SECOND_SCHUR.md), also
[independently checked](A_STRICT_DEFORM_EARLY_REVIEW.md),
give \(\delta\le a\le\min(\alpha,2\delta)\).

When \(q\le\alpha\) the
[joint motion](A_STRICT_SECOND_AUGMENT.md) uses
[a variable affine slope](A_STRICT_SECOND_PENCIL.md)
and a [projected gradient](A_STRICT_SECOND_GRAPH.md).
A crucial point is the
[repeated-factor exclusion](A_STRICT_SECOND_SQUARE.md)
for a stationary value of the top form, including
a value different from zero. The argument allows the
extra radial motion to change the first target outside
the original angular plane. It leaves a pin-scale
quadratic and cubic with a common square factor \(L^2\).

The weighted calculation in
[the transverse cubic transition](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md),
§5, forces the growth to isolate an inactive letter.
The [large and equal scalar-order argument](A_STRICT_DEFORM_TIE.md)
addresses \(\gamma\ge p\). When \(0<\gamma<p\), the
[first active velocity calculation](A_STRICT_SECOND_LARGE.md)
limits the possible first motion, including a tie
\(\gamma=1\) and a possible obstruction from the
orders of internal matrix entries when the quadratic
vanishes. These latest reductions still require a final
audit. Work is also in progress on the range \(q>\alpha\).

## The isolated letter

The [balanced graph proof](A_STRICT_DEFORM_BLOCK.md) and
[directed moment identity](A_STRICT_ROUTE_MOMENT.md)
reduce the remaining comparison to \(\gamma=1<p\) and
\(\Delta Y_o=(1-A)\Gamma\). The [cluster transfer](A_STRICT_SECOND_FINAL_PIN.md)
excludes every pure cubic pin jet with a nonzero pin quadratic
in \(0<\gamma<p\), and supplies a common objective
for the two remaining orders of the Hessian. It suffices to
show that an angular derivative moving \(Y_o\), corrected
to hold the isolated-to-active letter ratio fixed, has
logarithmic velocity of order at least \(p\).
The interpolation proof uses the transpose differentiation
matrix. An independent audit identified the convention
error in the first draft. The corrected kernel gives a
reciprocal Laplacian sum that still excludes size at
least three. [Exact controls](tools/check_a_strict_second_transfer.py)
reconstruct the matrix directly from evaluation columns
and check the sign, kernel, two-point determinant and
the summation rule.

## Completion and independent checks

The entries above record the order in which the obstacles arose.
The [current theorem and complete dependency guide](A_STRICT_SECOND_GUIDE.md)
supersedes their provisional status. The angular-rank cases
and the unscaled radial obstruction are closed, including the
cases of changing bounded slots. The
[angular](A_STRICT_DEFORM_ANGULAR_REVIEW.md) and
[radial](A_STRICT_DEFORM_RADIAL_REVIEW.md) reviews check the
actual changes of parameters. In particular a gain in the
rank-one cycle estimate need only be strictly positive. The
corrected calculation is retained in
[the cycle audit](A_STRICT_ROUTE_CYCLES.md).

In the range \(q>\alpha\), separate tangency from
transversality before comparing orders. The
[interface argument](A_STRICT_CHANGE_INTERFACES.md) and the
[short tangent proof](A_STRICT_CHANGE_SHORT.md) establish
the branch of the comparison that cannot use an independent
transverse motion. The [transverse variation](A_STRICT_ROUTE_TRANSVERSE.md)
gives another check away from tangency. The jet common to
these cases is stated in §4 of the current guide. No bound
on the whole Taylor series at the contact order is assumed.

The [two moments](A_STRICT_SECOND_MOMENTS.md) and
[full matrix check](A_STRICT_ROUTE_SKEW.md) retain the
isolated diagonal terms. The [fixed ratio proof](A_STRICT_SECOND_CLOSE.md)
and [singleton argument](A_STRICT_SECOND_SINGLETON.md)
give the required order of the corrected motion in the
two cases of the pin quadratic. This supplies the input
of the corrected transpose interpolation argument above.

The [global audit](A_STRICT_CHANGE_GLOBAL.md) checks real
packets, the return from moving normals to general
meridians, deck totals and all three bases. It also
derives the joint group using supported commutators.
Thus no additional hypothesis of independence on actual
inverse points has been inserted. Only parity was proved
for the number of critical packets, and the proof does
not count nonreal pairs.

## Extension after strict completion

In [the interval theorem](A_WALL_INTERVAL_GUIDE.md), each
support is one consecutive interval of at least two nodes.
Strict entries need no new determinant proof. For actual
walls the [determinant](A_WALL_COMPLEX.md), [even centers](A_WALL_MIXED_CENTER.md)
and [odd centers](A_WALL_ODD.md) give one reduced irreducible
log Hessian divisor. The orbital argument uses the actual
ordinary and paired permutation representations. The
[size argument](A_WALL_SIZE_MORE.md) and [configuration bounds](A_WALL_CONFIGURATION.md)
supply alternating containment, checked with two different
enumerations below the uniform cutoff. There is no parity
restriction here. The joint group on actual points is
determined by the finite prescription for signs and
totals, with one polynomial per input.

Two comparisons advance the uniform sign problem.

* At equal height the [face argument](A_WALL_EQUAL.md)
  applies to a marked interval and an **arbitrary**
  competing representation. If one cancels a vertex
  monomial, the new Newton polytope is cut at the first
  integral level. Its new edges are primitive binomials.
  This closes the parallel-ray case. At a nonzero
  evaluation, the weighted sign identity in
  [the Schur proof](A_WALL_JET.md), §8, excludes the
  simultaneous vanishing of the second and third log
  derivatives, even with arbitrary repeated letters.
  The earlier bounds on the number of distinct letters
  are unnecessary. [The independent rearrangement](A_WALL_UNIFORM_REVIEW.md)
  gives a sum of nonnegative terms.
* At greater height [the rank test](A_WALL_RANK_TWO.md)
  forces vanishing through order two. When the competitor
  has at most three odd labels [the cubic argument](A_WALL_CUBIC.md)
  leaves one quartic. The [exchange proof](A_WALL_TRANSFER.md)
  handles simultaneous exchanges, vanishing exterior terms
  and the tie of Hessian orders. The remaining proportional
  case has [one exterior letter](A_WALL_EXTERIOR.md).
  The [independent audit](A_WALL_CUBIC_REVIEW.md) also
  gives a shorter elementary symmetric test of the cubic.
  A preliminary differentiation in the three-by-three
  quartic omitted the centered square term. The corrected
  calculation in [the alternate proof](A_WALL_QUARTIC.md)
  uses the coefficient of \(z^2\) and the primary proof
  avoids that section altogether.

Together these imply [the joint sign theorem](A_WALL_THREE.md).
All signs can be dropped if **every genuine wall** has at most
three odd labels, with no restriction on the strict inputs.
In an arbitrary interval list the signs of all entries with
at most three odd labels are still free. Always keep the
deck totals. With a genuine wall and a strict member
both having at least four odd labels, their individual
sign decisions alone would not determine independence.

## Reproduction and limits

Run from this directory in the Sage environment.

    PYTHONPATH=src:tools python3 tools/replay_irreducible_monodromy.py --full -j 4 --out irreducible-monodromy-verification.json
    PYTHONPATH=src:tools sage -python tools/verify_irreducible_notes.py
    PYTHONPATH=src:tools sage -python tools/verify_documentation.py
    PYTHONPATH=src:tools sage -python tools/verify_exceptional_degree_release.py

The [replay](irreducible-monodromy-verification.json) records
505 successful commands with input hashes. This session added
24 strict and 17 interval checkers. Unchanged checks were
reused through the command and input hash cache. The
[document report](irreducible-monodromy-documentation.json)
checks local links and example execution. Neither automates
the proofs in prose.

* Two size reductions searched 1,148,033 and 9,210,843
  choices with different cutoffs. Both recovered the same
  26 residual lists handled in the proof.
* The weighted sign identity was checked on all eight
  four-node patterns by exact polynomial interpolation at
  5,880 evaluations. This is independent of the number
  of letters because each expanded term involves at most
  four nodes.
* [Independent confluent minors](tools/check_a_wall_exterior.py)
  give 162 exchange checks. [Direct weight enumeration](tools/check_a_wall_transfer.py)
  tests seven local situations, including opposing gradients
  and vanishing exterior value. [The five-letter controls](tools/check_a_wall_five.py)
  check 54 charts and 26 smaller Hessian tests.
* [Products of root differences](A_WALL_PRODUCTS.md)
  give two necessary upper bounds on when a change in the
  exponent assignment must intervene. The [exact controls](tools/check_a_wall_products.py)
  cover 100 product Hessians, 56,320 cut inequalities and
  56 changed alternants.

**Six-letter extension.** The first sixth-order case is
resolved for all intervals of the stated kind in
\(\mathrm{SL}_6\). The [proof](A_WALL_SIX.md) uses the
first changed quadratic, the rank of the combined Hessian
and the [gradient dimension theorem](A_WALL_SIX_DIMENSION.md).
The movable coefficient normalizes by a fourth root.
The remaining power \(-A/D\) is nonzero, so this scaling
does not absorb an angular variable. The independently
checked critical point list includes a second family at
\(x=0,\ t\ne0\), with invertible Hessian.

**Next question.** For unrestricted interval inputs only
greater-height competition can obstruct this comparison.
From \(n=7\) onward try to control first exchanges on
both sides of a sixth-order block. The one-exterior
normalization no longer controls all leading ratios.
The [scale inequality](A_WALL_SCALE.md) and finite
derivative version of the independent rearrangement require
proportional tensors. Establishing those hypotheses or
finding a more general kernel obstruction would address the
competition itself. A high-order face zero alone gives no
inverse with the required target and conormal.
