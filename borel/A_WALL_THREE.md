# Three odd labels on an interval. The joint sign theorem

## Statement

For fixed \(n\ge5\) use a list of normalized
Springer–Cayley maps of complex \(\mathrm{SL}_n\) as in
[the interval guide](A_WALL_INTERVAL_GUIDE.md).
Retain the strictly dominant entries with **no** parity
condition. For each genuine wall require the positive
labels to form one interval of length at least two.
At most three of them may be odd. The number of
positive even labels is unrestricted. This includes all
three-node intervals.

**Theorem, project deduction.** Remove repetitions and the
even-order dual identifications. For each remaining member
there is an ordered meridian acting with odd sign on its
packets, trivial permutation on the other members and
trivial deck total everywhere. In particular the simultaneous
group on packets is the direct product of symmetric groups
and the full inverse group is given by part B of the guide.

The count in this assertion is modulo two. An odd number of
critical packets may have additional complex conjugate pairs.

## 1. The comparison at infinity

Mark one input at its highest vertex and write
\(\lambda=\sum a_i\beta_i,\ A=\sum a_i\), using the
primitive lowering roots in its vertex cone. The proof
of [the marked chart](A_WALL_SIGN_REVIEW.md), §1, up to
the parity comparison works for either kind of input.
Use a moving real fold with general normal on that chart.
A real effective critical inverse of the competing input
\(\mu\) above that value has to solve both the full
gradient equation and the kernel equation with that
same normal. Indeed the general image branch is smooth
and its normal is the left kernel by generic separability.
The log Hessian is symmetric.

Let \(H\) be the largest pole order of any weight
monomial of the competing input at such an inverse.
Necessarily \(H\ge A\). Assume the competing input has
at most three odd labels. The exclusion of \(H>A\)
is uniform in the two heights and does **not** require
that the marking itself have at most three odd labels.

1. The [rank argument](A_WALL_RANK_TWO.md) forces the
   height-\(H\) face to vanish through degree two.
   It uses the moving conormal and rank of the leading
   Hessian. A zero of the face alone would be insufficient.
2. The [cubic argument](A_WALL_CUBIC.md), §§1–5, forces
   the cubic on \(\ker\lambda\) to be zero or a cube
   up to scalar. Its §§6–7 and the real confluent bounds
   of the rank argument exclude multiplicity three,
   including a singular zero of a single Schur block.
   A single block with exactly three odd labels now uses
   the whole available parity budget. It has two clusters,
   confluent corank two and multiplicity four.
3. The [first exponent exchange](A_WALL_TRANSFER.md)
   and [one exterior calculation](A_WALL_EXTERIOR.md)
   exclude this last possibility, including the tie of
   the first exchange and the unperturbed Hessian.
   Section 2 below checks the boundary arguments.
   In particular an arbitrary number of exterior growth
   blocks is allowed. This finishes the exclusion.

For a single wall, removing the marked critical packet
from an even total would leave another real packet by
conjugation. If complex conjugation interchanged the
points in an effective inversion pair, evaluation of the
highest weight gives a negative norm, impossible.
Thus a real packet yields a real effective point, also
over the real closure of the moving field. This is
the same step as in [the strict proof](A_STRICT_SECOND_GUIDE.md),
§2. We may use Puiseux expansions after a finite base
change without requiring integral orders.

At \(H=A\) use the lowering-order argument of
[the equality comparison](A_WALL_EQUAL.md), §2.
Specifically, write the competitor in a Weyl frame at a
maximizing vertex. Its lowering letters have nonnegative
orders \(w_i\) and all monomials divided by the vertex
are polynomials in these letters since the primitive
directions are a root basis. The normal pairing divided
by the vertex has order one. Its logarithmic derivative
in each lowering letter equals the corresponding positive
height times the pairing, by the kernel equation. Thus
\(w_i\le1\). When \(A(\mu)\le A\),
\[
         A=\sum_i a_i^\mu w_i\le A(\mu)\le A.
\]
All \(w_i=1\), and only the vertex survives at leading
order. Heights scale linearly on either ray, so this is
the same weight or its dual. The marked implicit solution
is unique and the target fixes the effective lift. The
dual requires the central minus and so is already identified
in the stated packet conventions. For the same input
there is no second packet. Thus the wall count is odd.

For two walls mark in decreasing height order. Individual
oddness on the other side would provide a real competitor
if the nonconical branch were shared. The argument just
given excludes this. For a strict input and a wall, mark
the **strict** input whatever the height ordering. The
higher-height exclusion applies again. At equal height
no wall vertex is on either ray of a strict weight, so
apply §1 of the equality comparison, using the
[distinct-letter jet test](A_WALL_JET.md). Two strict
inputs are handled by the strict theorem.

Finally the nonconical branch of each member is unique.
Escape loci are conical, so the other inverse covers
are unramified over a general point of that branch.
At a fold the local permutation on packets is a
transposition, and on actual points it exchanges the
two packets with mutually inverse shifts. No stabilizers
occur there. Thus all totals vanish in the abelianized
deck groups. A meridian has the claimed sign. The
alternating lower bound with arbitrary total-zero
shifts from the interval guide gives the result on
all three bases. A generic inverse point itself need
not be freely permutable with every other one.

## 2. Independent checks of the last step

Here are the checks on the proof by exchange. Write
\(I\) for the active block and \(N\) for the differential
of the difference of its two cluster means. The first
exchange replaces an extreme shifted exponent by its
outside neighbor.

**Two tests of simplicity.** For a confluent alternant of
length \(\ell\) at \(P,Q\) copies of \(1,t\), \(t<0\),
the shortened right relation reads
\(B(e)+t^e C(e)=0\) at each shifted exponent, with
degree bounds \(P-2,Q-2\). At a row that is not a common
zero the sign of \(BC\) is determined by exponent parity.
There are \(\ell-4\) required sign changes. Dividing out
a common divisor of degree \(u\) lowers the available
degree by \(2u\) while deleting at most \(u\) nodes,
each costing at most two changes. Equality is forced
throughout. Thus no endpoint is lost and neither reduced
polynomial has a root outside the exponent interval.
At the incoming neighbor the parity flips, so this
relation cannot persist.

In §2 of the exchange proof one deletes an extreme
row without lowering rank and increases it by one with
the new row. The left kernel polynomial at the old
nodes with an extra order at each cluster, acted on
by the Euler operator minus the outgoing power, now
has exact orders \(P,Q\). Multiplying the short right
relation by the exponent minus the incoming power
gives both top coefficients nonzero. Thus the changed
determinant has order one. Independently, §1 of the
one-exterior proof rules out both adjacent confluent
dependences by degree and disjoint interpolation.
That proof needs just the two lists for this step.
It applies to each side by reversing exponents and
inverting letters when necessary.

**Vanishing or canceling leading gradient.** Use \(b\)
for internal displacement order and \(D\) for exchange
cost. For \(D\le2b\) and \(N\not\parallel\lambda\)
the leading exchanged gradients must sum to zero.
After this cancellation the coefficient of the Hessian
on the pure exterior space is zero. Its mixed part
pairs an exterior covector with \(N\). If two nonzero
terms canceled, scaling the whole active block separates
their *opposite signed* changes of degree. If both
terms vanish individually, or a sole term vanishes,
only the changed exterior block can be responsible.
This block has at most one even shifted gap and its
zero is simple. Move that block internally. The other
side cannot cancel the resulting derivative. In either
case the mixed covector is nonzero. The exterior part
of the kernel equation now forces \(N(v)=0\), impossible
for the general marked normal \(v\). This check includes
\(D=2b\) because the unexchanged coefficient lives
entirely on the internal space.

**Late exchange.** If \(D>2b\), the order-\(2b\)
Hessian is that of the unperturbed quartic on the
initial internal displacement up to a nonzero scalar.
For \(N\not\parallel\lambda\) every gradient term
strictly below \(3b\) would have to lie on the line of
\(N\). Indeed the corank-two block still vanishes with
one row changed, while two entering exponents cost
at least \(2D\). Thus the real gradient starts no earlier
than \(3b\). Two independent obstructions are available.

* Use the rank and gradient fiber bounds of §2 of the
  one-exterior proof. If the largest angular order \(C\)
  exceeds \(b\), constancy of the leading Hessian along
  fastest motions gives rank at most one, impossible.
  The internal projections of the \(n-3\) angular
  residues span at least \(\ell-3\) dimensions, since
  at most \(n-\ell\) are lost. Thus \(C\ge b\). At
  equality these projections are derivatives of the
  first internal displacement, all killed by the
  quartic Hessian. The gradient fiber would have
  dimension at least \(\ell-3\), exceeding its bound
  \(\ell-4\) for \(\ell\ge6\). Size five is impossible.
  For size four a real kernel vector must lie on a
  root wall and the normal avoids them.
* For \(n\ge6\) under the marking assumptions of
  [the angular quartic proof](A_WALL_QUARTIC.md) use
  \(C>\kappa=\nu D^3g(0)\) instead. Since
  \(\kappa\ge b\), this forces the rank contradiction
  immediately. The [six-letter identity](tools/check_a_wall_quartic.py)
  reconstructs the quartic from the dual Jacobi–Trudi
  formula and verifies the coefficient of \(z^2\)
  in both centered derivatives. Keeping only the
  coefficient of \(z\) and dropping the centered
  square term there would give an invalid argument.

**The one exterior slot.** The remaining proportional
case \(N\parallel\lambda\) has just one exterior slot,
since \(\lambda\) has at most one zero. In this case
the exterior unit cannot cancel the gradient of the first
exchange. Its exponent in the exterior ratio includes
the height normalization. The resulting derivative is
\(-A/\gamma\ne0\) times the leading gradient, where
\(\gamma\) is the order of the ratio. Thus the leading
Hessian has a nonzero mixed column even in the tie.
Here is a check of the order split in §§3–5 of the
one-exterior proof, using the notation \(b,D\) above.

The rank obstruction for an early matrix and curvature
give \(D\ge2b,\ C=b,\ L=1+H-A\ge3b\). If \(D>2b\)
and \(L>3b\) the gradient fiber argument still applies.
At \(L=3b\), the gradient has order \(3b-1\), necessarily
\(D\), so \(b>1\). Only the unexchanged quartic contributes
at \(3b\) modulo \(\lambda\). Its gradient annihilates
\(v\) by Euler and the kernel equation, contradicting
the nonzero marked support function. If \(D=2b\), we
have \(L=2b+1\), hence \(b\le1\). For \(b<1\), the
rank-two leading matrix must vanish on \(K\times K\)
for \(K=\ker\lambda\). In fact its image of \(K\) is
the line of \(\lambda\), by the exterior column and
symmetry. The mixed centered block therefore vanishes.
One centered displacement is zero, and the fixed
length constraint on the other leaves too few angular
directions.
At \(b=1\) all angular velocities have
order one. Discarding the exterior projection loses
no rank since the exterior column maps into the marked
line and the projected target velocities are independent.
The projected target is obtained from the active
displacement by a polynomial of degree three, with
the same left kernel \(v\). The active dimension is
\(\ell-1\ge3\). The full angular estimate in
[the logarithmic form argument](A_STRICT_ROUTE_LOG.md)
requires degree at least \(\ell\) after excluding the
rational parametrization. This is the final contradiction.

## 3. Range

The exponents of each original tied block form a
consecutive segment of the full shifted list.
This is why the bound on odd Dynkin labels
applies across all blocks of the initial face together.
It need not hold for changed minors. The exchange proof
controls those minors separately.

With four odd labels one can already take all four
shifted gaps even on five tied letters. The Schur
polynomial for the staircase is a product of pair
sums. At two copies of \(1\) and three of \(-1\)
its order is six. Thus the order-four bound used in
this proof fails. The [six-letter argument](A_WALL_SIX.md)
eliminates that obstruction for one exterior letter.
What happens with several exterior letters and competing
exchanges is still open.

## 4. Independence even among arbitrary intervals

The [stronger equality comparison](A_WALL_EQUAL.md),
§1, now applies to **all** interval markings against any
competitor. In particular it treats unequal heights on the
same weight ray. The new inputs are the weighted sign
identity in [the Schur jet proof](A_WALL_JET.md), §8, and
the truncation argument at a canceled vertex.
Consequently the following holds even for lists in part A
of the interval guide, with no parity restrictions at all.

**Corollary.** In computing the simultaneous sign and total
subgroup, drop every packet sign belonging to an input with
at most three odd labels. All dropped signs are free and
independent of one another, all remaining signs and all
totals. Keep the totals of the corresponding inputs.

Indeed, for such an input mark **the other member**, which
can be an arbitrary interval. A common nonconical branch
would supply a real competitor from the input with at most
three odd labels, by its individual oddness. Higher height
is excluded by §1 here. At equal height the two members
are identified by §1 of the equality comparison. This
proves separation from every other retained member, even
if that member has unknown sign. The same meridian now
has the specified odd sign and zero in every other sign
or total coordinate. This proves the assertion on the
ordered base and therefore also on the other bases.

This argument alone does not permit deleting the signs
of strict entries with four or more odd labels in a list
also containing genuine walls with four or more odd
labels. In six letters the separate sextic argument
settles their independence. In larger sizes part A
still gives the full decision. Part B has no restrictions
on strict entries.
