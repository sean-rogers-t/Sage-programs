# E6 Springer–Cayley monodromy for all irreducible representations

**13 December 2026.** Begin with the [theorem, algorithm and proof](E6_ALL_CLASSIFICATION.md).
For the research history and audits see the [session record](E6_ALL_SESSION.md).
These are internal research results. The range of the group theorem
is unconditional in the highest weight. The stronger question about
a single simple branch exchange retains possible exceptions.

## What the answer means

Use the simply connected complex group of type E6. The input is a
nonzero irreducible highest weight with six ordinary Dynkin labels.
The map is the trace projection of
[Kostant–Michor](https://arxiv.org/abs/math/0109066), using the
representation's trace form. In
[Rogers's torus formula](https://arxiv.org/abs/1701.01538),
the six output equations after that change of frame are the
logarithmic derivatives of the character. Above a regular
semisimple Lie target every inverse belongs to its centralizing
torus. Continue these inverse points along loops through good
targets. Which permutations do the loops produce?

Write \(Q\subset P\) for the root and weight lattices. Use
\(M=Q+\mathbb Z\lambda\) in the six equations and let \(p\)
be their generic degree there. Each point found this way
represents a **packet** of \([P:M]\) actual inverse points.

| Highest weight | Actual points | Permutations |
|---|---:|---|
| \(d_1-d_3+d_5-d_6\ne0\bmod3\) | \(p\) | All \(p!\) |
| Same expression zero, trivial rotation total | \(3p\) | All packet permutations and all rotations summing to zero |
| Same expression zero, nontrivial rotation total | \(3p\) | All packet permutations and all rotations |

The internal rotations add in \(\mathbb F_3\). For distinct
weights all packet permutations can be prescribed independently,
even for distinct dual representations. All dependence on a common
target is in the **vector of rotation totals**, which is the column
space in [§2 of the theorem](E6_ALL_CLASSIFICATION.md). The rule
holds for ordered torus equations, the simultaneous Weyl quotient
and the full Lie target. It is about geometric monodromy. Below
we also give arithmetic versions with the extra constant-field
action.

There is a useful difference between choosing one inverse and
adjoining every inverse. In the original frame one inverse for
each distinct weight gives linearly disjoint inverse fields,
even when their splitting fields share a cubic subfield. For
disjoint lists the precise intersection and the number of
components for prescribed tuples are given at the end of
[§4 of the theorem](E6_ALL_CLASSIFICATION.md).

## How to compute and compare

* **Compute one answer.** Use the generic torus algebra, or the
  [cycle determinant](E6_ALL_CYCLE.md). The latter also tests
  a single-exchange meridian off the conical divisors. The
  [integer moment method](WEIGHT_MOMENT_ROTATIONS.md) gives
  another finite procedure. These can be expensive. For a
  particular congruence family there is a much shorter
  [27-height rule](E6_HEIGHT_RULE.md). There is no comparably
  short rule here in arbitrary labels.
* **Keep the two degrees distinct.** The adjoint has 918 packets
  and 2754 actual points. The 27 and its dual each have 1080
  singleton packets. The [minimum theorem](E6_ALL_MINIMUM.md)
  proves these are the two smallest packet degrees, in that
  order. Their order reverses on the actual group. The
  minuscule pair alone attains 1080, followed by the
  adjoint alone at 2754. The minimum here is over irreducible
  representations with their trace projections. Minimizing
  over arbitrary rational equivariant maps is a different
  question. See also the
  [independent proof](E6_ALL_GROWTH_REVIEW.md).
* **Allow large labels.** In every fixed simple type of rank
  \(r\) the [uniform degree estimate](E6_ALL_GROWTH.md) gives
  order \((1+\sum d_i)^r\), on every wall and across different
  growth rates. It also applies to the angular maps used in
  face calculations. In E6 the logarithm of the permutation
  group order has an additional logarithmic factor.
* **Change coordinates.** For [polynomial comparison on the
  Cartan](E6_ALL_AFFINE.md), equality of packet splitting fields
  forces a root-system isometry transporting the weight orbit,
  up to the indicated central scalar. On the Lie algebra use
  the [adjoint quotient criterion](E6_ALL_AFFINE_REVIEW.md).
* **Change the torus.** The [isogeny theorem](E6_ALL_ISOGENIES.md)
  and [independent review](E6_ALL_ISOGENIES_REVIEW.md) allow arbitrary
  connected finite covers on the ordered base. Keep the
  Weyl-stability hypothesis for an unmarked return. The worked
  [power comparison](E6_ALL_POWER_EXAMPLE.md) and its
  [audit](E6_ALL_POWER_REVIEW.md) explain why new totals can
  appear on larger covers.

## What closes the group proof

The earlier [wall report](EXCEPTIONAL_WALL_SESSION.md) gave the
whole of E6 outside an unspecified finite set. No search up to a
chosen label size is used to remove that qualification. The
[full proof outline](E6_ALL_CLASSIFICATION.md) links the individual
arguments. It uses six ray supports and twelve simple tangent
supports from earlier work, then treats the remaining 45 mixed
supports, 27 up to opposition, uniformly in their positive labels.

1. The first layer isolates a simple prime of the log Jacobian.
   Edge deformations bound the remaining factors. A finite
   exclusion based on those bounds gives the required width of
   the selected prime.
2. Invariant logarithmic forms detect a pair of inverse points
   whose swap preserves every orbit on ordered pairs. Connectedness
   follows by adjunction and the width estimate. This gives double
   transitivity. Large symmetric actions on selected subsets
   then rule out the remaining finite-group alternatives.
3. Independent packet signs give full symmetric groups, and
   the isogeny and zero-fiber arguments restore the lifts.
   Read the [joint proof](E6_ALL_JOINT.md) and the
   [final review](E6_ALL_FINAL_REVIEW.md) alongside the
   [independent global checks](E6_ALL_GLOBAL_REVIEW.md).

The swap in step 2 is initially a statement about ordered-pair
orbits. A meridian of the original system can move other labels
at the same time. Conflating these claims would lose the reason
the proof applies to every weight.

## How the branches behave

The [sign orbit theorem](E6_ALL_SIGN_ORBITS.md) distinguishes
one nonconical branch for each representation. The first two
possible degrees of the reduced nonconical ramification of a
nonempty product of distinct packet signs are **6480** and
**8748**, attained only by a single minuscule entry and the
single adjoint entry respectively. The [sharp degree proof](E6_ALL_SHARP_AUDIT.md)
builds on the [angular computation](E6_ALL_SIGN_ORBITS_REVIEW.md).
These degrees count equations with multiplicity one. More than
one critical inverse might map to the same branch point.

The [five full-volume cases](E6_ALL_FULL_FOLDS.md) have a
separate proof of one ordinary fold over a general branch
point. The [rigidity result](E6_ALL_RIGIDITY.md) proves
irreducibility of the entire log Jacobian on chamber walls
outside an unspecified finite set. With the earlier
[asymptotic fold theorem](ALL_SUPPORT_SINGLE_FOLD.md) it
gives one branch of degree of order \(p\), with one general
critical packet, for all sufficiently large weights. Its
[review](E6_ALL_RIGIDITY_REVIEW.md) proves independently that
the distinguished prime remains irreducible on any connected
finite torus cover, **in every weight**. The number of actual
critical points upstairs then counts all the étale lifts.

## Which restricted targets see the group?

Here \(\Gamma\) denotes the group of actual inverse points and
\(\Gamma_0\) its subgroup with all rotation totals zero. Choices
described as general are in a nonempty Zariski open for a fixed
list. All entries use the original trace normalization.

| Geometric family | What survives |
|---|---|
| [Ordered line](E6_ALL_RESTRICTIONS.md) with a prescribed nonzero slope and general intercept, or through a prescribed nonzero point with general slope | \(\Gamma\) |
| General line through zero | \(\Gamma_0\) |
| General Killing norm level | \(\Gamma\) |
| General nonzero determinant level for the 27 | Only the determinant cubic can disappear |
| [One basic invariant moving](E6_ALL_KOSTANT.md), others fixed generally | \(\Gamma\times W\) including the common marking, except for possible loss of the minuscule column in degrees 2 and 6 depending on the generators |
| Highest Kostant line, invariant of degree 12 moving | Full marked action. Every subfield of genus below 85 lies in the marking and total field by the [second calculation](E6_ALL_KOSTANT_REVIEW.md) |
| [General paths](E6_ALL_PATH_REVIEW.md) with poles allowed by a globally generated divisor of positive degree | Full geometric action on the ordered system or on the Lie target, with independent marking in the latter case |

## What changes over a number field?

Use the [specialization theorem](E6_ALL_SPECIALIZATION.md) for
the precise hypotheses and subgroup checks. On either general
path, write \(m\) for the degree of the allowed pole divisor.
For \(d<18m\), all but finitely many closed parameters of degree
\(d\) give the whole predicted group. One common reversal is
added whenever triples occur and the actual parameter field
lacks cube roots of unity. This is an ineffective finiteness
theorem for each fixed path.

In the longer range \(d<20m\) on the Lie side and
\(d<(46-2116/p_{\min})m/2\) on the ordered side, the only
possible persistent loss is one ternary character. Its test
is whether the determinant of the 27 is a cube. The proof
uses [subset pencils](E6_ALL_PATH_PENCILS.md), [Hessian
separation](E6_ALL_HESSIAN.md), [marking subgroups](E6_ALL_MARKING.md)
and a [variation argument](E6_ALL_VARIATION.md). For rational
bases there is also a separate [cubic Jacobian proof](E6_ALL_CUBIC.md).

At \(d=18m\) there is a concrete difference between the two
path families if this character occurs. Over the ordered
Cartan there are infinitely many losses on every general
path. On the Lie algebra, after allowing a fixed finite
extension, the [endpoint criterion](E6_ALL_LIE_REVIEW.md)
reduces to an identity of sections. The [plane obstruction](E6_ALL_PLANE.md)
shows that it fails for the complete hyperplane system on any
smooth plane curve of degree greater than 27. See its
[second proof](E6_ALL_PLANE_REVIEW.md) and the
[independent calculation with 78 matrices](E6_ALL_PLANE_AUDIT.md).

Over finite fields away from finitely many characteristics
for a fixed list, the [cycle distributions](E6_ALL_FINITE.md)
and [independent review](E6_ALL_FINITE_REVIEW.md) show how to
recover the total space up to coordinate reversals from
joint densities when \(q\equiv1\bmod3\). When \(q\equiv2\bmod3\)
the limiting joint cycle-type law is independent of that
space. These are equidistribution estimates with errors,
not claims of exact probabilities for a fixed finite field.

## What remains open

The theoretical group computation is finite in each set of
labels. A short formula for the packet count and the total
space throughout the chamber would be more useful for large
weights. The stronger single-exchange problem also remains
open for a possible finite set. The arithmetic estimates do
not locate the exceptional parameters.

For the wider exceptional conjecture the next step is E7.
A useful first target is a width theorem on all its mixed
supports. Check whether the initial determinant selects a
Weyl-stable prime carrying the leading swaps and whether its
width in some direction is at least six times that of the
weight polytope. If both hold, the E6 adjunction argument
can attack disconnected packet orbits. One must keep the
E7 central or twisted-inversion pairs throughout. The
[existing E7 signs](WALL_E7_LAST_RAY.md) and
[lift theorem](WALL_LIFTS.md) are the reason to prioritize
alternating containment there. E8 has a further joint sign
question. Neither classification follows from this E6 proof.
