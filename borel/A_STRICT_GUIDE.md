# Strict type A Springer–Cayley monodromy

**Historical guide, first window on 14 December 2026.** See
[the completed strict proof](A_STRICT_SECOND_GUIDE.md) for
the current theorem in every rank. This earlier guide records
the starting point and the proofs used in that argument.
The program asks whether, after accounting for the symmetries of
a representation, the inverse solutions of a Springer–Cayley map
can be permuted arbitrarily by analytic continuation of a general
target. The question includes different representations evaluated
at the **same** target. The all-rank assertion was open at this stage.

## What has been proved

For \(G=\mathrm{SL}_n(\mathbb C)\) take
\(\lambda=\sum_{i=1}^{n-1}d_i\omega_i\), all \(d_i>0\).
Use the [Kostant–Michor trace construction](https://arxiv.org/abs/math/0109066)
with derivative the identity. In a common invariant metric its
restriction to the torus is the character formula of
[Rogers, Theorem 1](https://arxiv.org/abs/1701.01538),
\[
 F_\lambda(t)=\frac{1}{c_\lambda}
       \sum_{\nu}m_\lambda(\nu)t^\nu\nu
       =\frac{D\chi_\lambda(t)}{c_\lambda}.
\]
Here \(D\) means logarithmic gradient, \(c_\lambda>0\) is
the trace scalar, and \(m_\lambda\) denotes multiplicity.
These are published inputs. The classifications and local
comparisons below are project arguments. The checks are
internal and carry no claim of priority.

Let \(g=\gcd(n,\sum i d_i)\), \(q=n/g\).
There are \(g\) central translations acting on every fiber.
When the labels are palindromic and \(q=2\), also use
\(t\mapsto z/t\), where \(z=\exp(2\pi\mathrm i/n)I\).
Call the resulting group \(D_\lambda\). Its free orbits in
a general fiber are called packets. Write \(p_\lambda\) for
their number. Delete repetitions and identify dual inputs
exactly for even \(q\).

**Theorem.** In each of the following ranges for \(n\ge5\),
the geometric group on packets is
\(\prod_\lambda S_{p_\lambda}\). One can obtain each
packet sign independently with every deck total zero.
The assertions hold for the ordered Cartan, common Weyl
quotient and Lie algebra.

| Allowed list of strictly dominant weights | Proof | Independent audit |
| --- | --- | --- |
| Arbitrary if \(n=2^k+2,\ k\ge2\) | [Two singletons](A_STRICT_CONTACT.md) | [Ridge audit](A_STRICT_CONTACT_REVIEW.md) |
| All self-dual, in every rank | [Two reciprocal pairs](A_STRICT_SELFDUAL.md) and [paired lifts](A_STRICT_SELFDUAL_PAIRED.md) | [Two-pair audit](A_STRICT_SELFDUAL_REVIEW.md) |
| Each weight has at most three odd labels or has every label odd | [Parity theorem](A_STRICT_THREE.md) | [Cubic](A_STRICT_CUBIC_REVIEW.md), [quartic](A_STRICT_ANGULAR_REVIEW.md) and [pin](A_STRICT_PARITY_ANGULAR_REVIEW.md) audits |
| Mixtures of the preceding two all-rank families subject to the comparison below | [Mixed theorem](A_STRICT_MIXED.md) | [Mixed audit](A_STRICT_CONTACT_MIXED_REVIEW.md) |

Thus every strictly dominant list works for \(n=5,6,10,18,\ldots\).
The restriction on mixtures is void when \(4\nmid n\).
For \(4\mid n\), the comparison still to justify is a
self-dual input outside the parity theorem of central order
two against a **non-self-dual** input in the parity theorem
of central order divisible by four and strictly larger height
\[
     A(\lambda)=\tfrac12\sum_i i(n-i)d_i .
\]
Failure of a sufficient condition is not evidence of a smaller
group. Even when joint independence is unresolved the individual
answers in the table remain valid. For ranks at most three
and the exact decision procedure for any strict input see the
[program guide](IRREDUCIBLE_MONODROMY_CLASSIFICATION.md).

### Actual inverse points

The action on actual inverse points in the proved ranges is
the full preimage of the attainable joint deck totals under
\[
   \prod_\lambda(D_\lambda^{p_\lambda}\rtimes S_{p_\lambda})
                      \longrightarrow
   \prod_\lambda (D_\lambda)_{\rm ab}.
\]
The map multiplies the changes of origins of the packets in
the abelianization. This prescription matters even for a
single input. For instance, central translations can occur
with nonzero total. The [one-letter theorem](A_STRICT_LIFTS.md)
gives a finite calculation from \(x_3^g\) over the effective
inverse, including the correction when passing to the Weyl
quotient. Keep all entries of each valuation row together.

The [congruence reduction](A_STRICT_LIFT_REDUCTION.md),
[opposite ends](A_STRICT_LIFT_ENDS.md),
[polar degree](A_STRICT_LIFT_POLAR.md) and
[threshold](A_STRICT_LIFT_THRESHOLD.md) give more explicit
calculations. For \(n\equiv2\bmod4,\ n\ge6\),
\((1,\ldots,1,d)\) with even \(d>0\) maps onto the
two-primary translation quotient. See the
[family proof](A_STRICT_LIFT_FAMILY.md) and
[lift review](A_STRICT_LIFT_REVIEW.md). This last
calculation of a translation does not require a conclusion
about the packet sign.

## Why the sign is the issue

The project already supplied [a unique nonconical branch](ADE_REGULAR_DETERMINANT.md),
[alternating containment](REGULAR_ALTERNATING_THEOREM.md),
[the lift kernel](ALTERNATING_DECK_LIFTS.md) and
[the simultaneous reduction](REGULAR_LIFT_AND_SIGN.md).
At a general point of that branch each ordinary fold exchanges
two packets. An odd number of folds suffices, provided the
branch is private to that input. This leaves open the stronger
local question whether there is exactly one. The earlier
[finite-exception proof](FINITE_EXCEPTION_MONODROMY.md) has
a different strength and does not enumerate the exceptions.

For the all-rank parity proof we start at a real marked vertex
fold. If the critical packet count is even, there is another
real critical packet in a varying family on the branch. If a
second input also has odd count on that branch it too must
supply a real packet. Mark at the greater height \(A\).
An equal pole order of the competing highest monomial forces
the same vertex or the identified dual. A larger pole order
requires cancellation at a singular zero of a face character.
The proof compares both the **value** and the **conormal**
at this moving zero. The number of odd labels bounds the
possible multiplicity.

1. [Real lifting](A_STRICT_PARITY.md), [multiplicity](A_STRICT_PARITY_MULTIPLICITY.md)
   and [the cubic obstruction](A_STRICT_PARITY_CUBIC.md)
   reduce the problem to order at least four.
2. With at most three odd labels, order four is the only
   possibility. The [two-cluster tangent formula](A_STRICT_PARITY_FOUR.md)
   identifies its initial polynomial exactly. The
   [end argument](A_STRICT_END_SMOOTHING.md) suffices for
   \(\mathrm{SL}_5\).
3. In the remaining radial case, the [angular quadric](A_STRICT_ANGULAR_QUADRIC.md)
   forces a rank-one leading Hessian. The [affine pin argument](A_STRICT_ANGULAR_PINS.md)
   and [larger cubic computation](A_STRICT_PARITY_ANGULAR.md)
   exclude its two possible order ranges. For all odd labels
   use the earlier [real product proof](REGULAR_REAL_ODDNESS.md).
4. For four odd labels, five letters already allow order six.
   [Higher rectangles](A_STRICT_PARITY_RECTANGLES.md) retain
   squarefreeness on the marked hyperplane. Lower terms at the
   moving scale can nevertheless intervene. The quartic bound
   cannot simply be reused.

## Where the first arbitrary-label argument stopped

Here is a map of the partial results. In these notes powers
are orders in a Puiseux parameter. A pin is an approaching
root wall, with \(p\) the largest positive order. The
first projected output is a derivative of a weighted
geometric mean on \(K=\ker\lambda\). Its strict real curvature
and an explicit regular differential provide separate
obstructions to a competing lift. The parameters below
are local to the indicated chart.

### Positive angular rank

For nonzero pairing with the exposing direction use the
[primary polynomial test](A_STRICT_ALTERNATE.md). For
zero pairing use the [joint test](A_STRICT_ALTERNATE_RADIAL.md).
See the [geometric audit](A_STRICT_ALTERNATE_REVIEW.md)
and [alternant lemma](A_STRICT_ALTERNATE_ALTERNANT.md).
If the fastest angular rank \(j\) is positive, a surviving
polynomial must have degree at least three and at most
\(n-2\) by the [pinned-cycle estimate](A_STRICT_PINNED_CYCLES.md)
and its [review](A_STRICT_PINNED_CYCLES_REVIEW.md).
There must be at least \(j+1\) independent bounded
integer relations on the simple-root coefficients of
\(\lambda\), by the [arithmetic test](A_STRICT_CONTACT_ARITHMETIC.md).
These relations can hold. The [infinity directions](A_STRICT_CONTACT_INFINITY.md)
and [three-letter ramification](A_STRICT_PARITY_INFINITY.md)
give additional tests.

### Purely radial fastest motion

Here \(c\) is the largest order for the joint velocity
matrix with the radial column multiplied by the parameter.
The largest angular order alone is \(C\).
The scalar at the center has order \(\gamma\), sometimes
written \(q_0\).

* At \(c=1\), [the contact pencil](A_STRICT_ALTERNATE_FOLD.md),
  [quartic identity](A_STRICT_QUARTIC.md) and
  [sign partition](A_STRICT_SIGN_CYCLES.md) exclude gradient
  variation of order \(C\). See the [audit](A_STRICT_SIGN_CYCLES_REVIEW.md).
  Earlier variation requires \(0<\gamma\le p\) by the
  [early pin proof](A_STRICT_ALTERNATE_PINS.md) and the
  [omitted entry argument](A_STRICT_OMITTED.md) for \(n\ge7\).
  The [chord test](A_STRICT_ALTERNATE_CHORDS.md) forces three
  specific Taylor degrees and the [triangle test](A_STRICT_ALTERNATE_TRIANGLES.md)
  excludes some pin patterns. These do not exhaust the possibilities.
* At \(c=1+\rho>1\), the case \(p\ge\rho\) remains
  open in general. For \(p<\rho\) use the
  [unscaled velocity](A_STRICT_CONTACT_VELOCITY.md) and
  [adjustment](A_STRICT_CONTACT_ADJUSTED.md). Here \(q\)
  measures loss of order for differentiation and is unrelated
  to the central order. The [quadric](A_STRICT_CONTACT_QUADRIC.md)
  and [stationary divisor](A_STRICT_CONTACT_STATIONARY.md)
  finish the tied case. The [binary bound](A_STRICT_CONTACT_BINARY.md),
  [binary cubic](A_STRICT_ALTERNATE_BINARY.md),
  [singular components](A_STRICT_CONTACT_SINGULAR.md) and
  [line argument](A_STRICT_CONTACT_RADIAL_LINE.md)
  leave \(C<\rho,\ q=0\). See the
  [adjustment](A_STRICT_PARITY_CONTACT_REVIEW.md),
  [binary](A_STRICT_CONTACT_BINARY_REVIEW.md) and
  [singular-component](A_STRICT_ALTERNATE_SINGULAR_REVIEW.md) audits.

### The surviving radial line

A moving family here gives a polynomial \(P(t)\) and two
algebraic shifts, with reciprocal letters in simple-root coordinates
\[
 Z_i=P_i(t)+u(t)+b_i h(t),\qquad
 \sum_i a_i/Z_i=\sum_i a_i b_i/Z_i=0,\qquad
 \prod_i Z_i^{d a_i}=\text{const}\ t^{d(A-1)} ,
\]
where \(\lambda=\sum a_i\alpha_i\), \(d\) clears denominators.
The [endpoint estimate](A_STRICT_CONTACT_RADIAL_METRIC.md) and
[overlap proof](A_STRICT_CONTACT_RADIAL_OVERLAP.md)
force identical weighted exponent distributions at zero
and infinity. They also preclude any rational combination
of the shifts with coefficients constant in \(t\).
The [curvature bound](A_STRICT_RADIAL_SHAPE.md) controls the
number of sheets of the curve on which \(u,h\) are functions.

* [Endpoint incidence](A_STRICT_RADIAL_DEGREE.md) and the
  [cubic exclusion](A_STRICT_RADIAL_CUBIC.md) force
  \(\deg P=2\). See the [independent computation](A_STRICT_CONTACT_RADIAL_CUBIC_REVIEW.md).
* The leading pairs of quadratic coefficients of \(u,h\)
  over infinity must be noncollinear. The proofs cover
  [three or more collinear points](A_STRICT_CONTACT_RADIAL_COLLINEAR.md),
  [the conic](A_STRICT_PARITY_RADIAL.md) and
  [two leading pairs](A_STRICT_CONTACT_RADIAL_TWO.md).
  See the [endpoint review](A_STRICT_PARITY_RADIAL_REVIEW.md)
  and [conic review](A_STRICT_CONTACT_RADIAL_CONIC_REVIEW.md).
* Write \(N\) for the field degree of the shifts over the
  \(t\)-line, not the polynomial degree \(D\). The
  [trace and small-degree calculation](A_STRICT_ALTERNATE_RADIAL_TRACE.md)
  and [genus bound](A_STRICT_RADIAL_GENUS.md) force
  \(N\ge4,\ 1\le g\le N-1\). The case with only even
  endpoint exponents is excluded by the
  [null differential](A_STRICT_ALTERNATE_RADIAL_NULL.md)
  and [independent endpoint proof](A_STRICT_PARITY_ENDPOINT.md).
  Thus there are slots with exponent one. The \(t^2/Z_i\)
  span the degree-\(N\) field over the rational function field
  and their constant span contains \(1,t,t^2\) by the three
  moment identities. They have at least \(N+2\) independent
  elements over the constants. Two independent stationarity
  relations imply \(n-1\ge N+4\).

The [latest exclusion](A_STRICT_RADIAL_ZEROS.md) combines
the [pencil](A_STRICT_RADIAL_PENCIL.md), [maximal genus
incidences](A_STRICT_CONTACT_RADIAL_MAXIMAL.md) and
[variation theorem](A_STRICT_RADIAL_VARIATION.md) to give
\[
           2\le g\le N-2,\qquad N\ge4,\qquad n\ge N+6.
\]
Here \(N\) is the residual degree and \(g\) is the genus.
At least two common lines split. On at least one, the
constant coefficients differ and the bounded class must
change between incident places. These restrictions give
a specific next test for this part of the argument.

These conditions concern one residual line. They do not
address every primary or pin case. In particular ruling out
these curves would still leave other mechanisms for a real
critical competitor. A useful next target is a proof excluding
the noncollinear case with all three exponents by combining
the reciprocal spanning identity with deformation of the
marked curve. The rational-curve proof for even exponents
uses a square substitution that no longer follows.

## Checks and subsidiary paths

The [session record](A_STRICT_SESSION.md) records the
starting point, stopping condition and partial routes.
The following arguments have their own hypotheses.

* The ridge method includes [equal heights](A_STRICT_CONTACT_HEIGHT.md),
  [finite values](A_STRICT_CONTACT_RIDGE.md),
  [one retained angular letter](A_STRICT_CONTACT_LETTER.md)
  and [the Schur codimension argument](A_STRICT_CONTACT_SCHUR.md).
* Related local tests include [chambers](A_STRICT_CONTACT_CHAMBER.md),
  [prime factors](A_STRICT_CONTACT_POLES.md),
  [nilpotent jets](A_STRICT_ALTERNATE_JETS.md),
  [effective cycle dimension](A_STRICT_PARITY_CYCLES.md)
  and [dense linear factors](A_STRICT_CONTACT_CYCLE_FACTOR.md).
  The earlier transverse and Newton arguments are linked
  from the session record.

Run from this directory with the repository Sage environment
and SymPy. Omit the optional cache to run the whole suite anew.

    PYTHONPATH=src:tools sage -python tools/check_a_strict_mixed_radial.py
    PYTHONPATH=src:tools python3 tools/replay_irreducible_monodromy.py --full -j 4 --out irreducible-monodromy-verification.json
    PYTHONPATH=src:tools sage -python tools/verify_irreducible_notes.py

The [mixed and radial checker](tools/check_a_strict_mixed_radial.py)
tests central signs, the symmetric pencil with negative
controls, and the cubic endpoint inequalities. See the
[run record](irreducible-monodromy-verification.json)
and [document record](irreducible-monodromy-documentation.json).
These are checks of arithmetic, examples and links. The
geometric implications require the written proofs and audits.
