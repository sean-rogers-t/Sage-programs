# End-to-end review of the E8 inverse theorem

## 1. What is claimed and how to read the evidence

This is an internal mathematical audit of
[the classification](E8_ALL_CLASSIFICATION.md). For every
nonzero irreducible highest weight, the geometric group over
the ordered Cartan is symmetric on the actual inverses. A
finite list of distinct weights gives the product. The same
is true after forgetting the Weyl marking and on the Lie
algebra. The proof applies to the original trace-normalized
maps. Positive scalar normalizations are also allowed, with
duplicates kept only once.

**Published inputs.** The trace projection, torus restriction
and quotient-degree comparison use
[Kostant and Michor, §§2–3](https://arxiv.org/pdf/math/0109066).
The weight formula is [Rogers, Theorem 1](https://arxiv.org/pdf/1701.01538).
We use ordinary highest-weight theory, Weyl character and
dimension formulas, algebraic geometry of finite covers and
divisors, and the classification of finite doubly transitive
groups. For the last input see the list in
[Buekenhout and collaborators, Table 4](https://cage.ugent.be/~hvm/artikels/36.pdf#page=16)
and the references in the [group argument](REGULAR_ALTERNATING_THEOREM.md).
A convenient table for the E6 invariant degrees used in
[the minuscule calculation](E8_ALL_MINUSCULE.md) is in
[Talamini](https://arxiv.org/pdf/1808.01966#page=8).
The quoted ingredients do not by themselves give the claimed
monodromy.

**Earlier project inputs.** The [ray arguments](WALL_E_REVIEW.md),
[simple supports](WALL_FACE_SIEVE.md), [adjunction](WALL_ADJUNCTION.md),
[finite group bounds](REGULAR_ALTERNATING_THEOREM.md),
[logarithmic residues](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md),
[weighted specialization](WEYL_PARITY_AUDIT.md) and the E7
pencil arguments cited below are used as lemmas.
This review checks their fit to E8. It does not reconstruct
the classification of finite groups or reprove every inherited
lemma. The separate [review of joint signs](E8_ALL_SIGNS_REVIEW.md)
checks the assembly through the change of base.

## 2. Individual groups

1. The support partition uses the positive positions alone,
   leaving all their actual labels unrestricted. It gives
   \(8+22+225=255\). The [vertex reconstruction](E8_ALL_VERTEX_REVIEW.md)
   uses the E8 norm equation and an independent D7 face
   test. The [branch reconstruction](E8_ALL_BRANCH_REVIEW.md)
   uses Euclidean roots and exact face inequalities. Both
   recover the required 225 supports. There is a simple
   prime carrying the leading branch. This does not require
   irreducibility of the entire log Hessian.
2. The [edge and angular review](E8_ALL_ANGLES_REVIEW.md)
   checks the curvature, shorter string and larger angular
   tests by a second minuscule identity, with the D5
   correction retained. The [path review](E8_ALL_PATH_REVIEW.md)
   redoes the shifted-word comparison, including the four
   double frontiers where a uniqueness shortcut from E7
   fails, and checks the terminal cases. The base
   [preparation and shear lemma](E7_ALL_PENCILS.md) remains
   an input. The [E6 pencil](E8_ALL_MINUSCULE.md) is needed
   in the E8 diagram. This step excludes nonreal edge roots.
3. The [primary width proof](E8_ALL_SIEVE.md) records its
   exact cap and face tests. Two choices of primes both
   require rank six, with 27 last exclusions in each.
   The [independent derivation](E8_ALL_SIEVE_REVIEW.md)
   gives closed caps without ordering arrivals, other
   character moments and a different search. It excludes
   133 at the final rank. All three computations leave
   zero candidates. Agreement refers to the conclusion.
   The geometric implication uses necessary divisibilities.
   A nonzero remainder after a valid specialization suffices
   to refute one. Skipped tests only retain possibilities.
   This is a bounded search for possible failures derived
   from inequalities on the labels, with no sampling cutoff.
4. The [branch proof](E8_ALL_BRANCH.md) controls the ordered
   pair orbits by the leading residues. A swap preserving
   those orbits need not yet be a group element. Instead,
   use the graph of these swaps. Disconnection would give
   a field with relative ramification at the selected
   prime. Adjunction then requires strict width below
   \(7\Delta\) in every direction, contrary to step 3.
   Connectedness gives double transitivity. The additional
   disjoint actions used for alternating containment are
   actual subset actions. The [review](E8_ALL_BRANCH_REVIEW.md)
   checks these distinctions and the numeric bounds.
5. The [older individual oddness proof](WALL_FOLD_E8_PARITY.md)
   suffices for the last step on one weight. The joint
   argument independently supplies this oddness.

## 3. The common target

The [joint sign proof](E8_ALL_SIGNS.md) uses the complete
irreducible characters. It is essential to separate the
following points.

* An odd specialization after removal of the marked
  fold forces a fixed competitor, counted with the
  ramification weights. The specialization is on the
  selected image germ. One cannot use the number of
  arbitrary critical points in a special fiber. The
  [two ends](E8_ALL_ENDS_REVIEW.md) require their own
  comparison. At the other vertices the D6 corner can
  have exceptional boundary behavior. The [boundary
  calculation](E8_ALL_COMPETITOR.md) restricts the
  exceptional points before comparing stationary values.
* [The moment computation](E8_ALL_MOMENTS.md) rules out
  constancy on the vector axis but also exhibits a zero
  quadratic term. A proof that assumes a nonzero quadratic
  term at every competitor fails. In the quartic case the
  [radial review](E8_ALL_VERTICAL_REVIEW.md) and
  the [restricted operator calculation](E8_ALL_COMPETITOR_JETS.md)
  supply a finite-dimensional obstruction. The [independent
  rank checks](E8_ALL_COMPETITOR_JETS_REVIEW.md) give lower
  bounds on ranks over characteristic zero by reduction.
* The [low-degree review](E8_ALL_QUARTIC_REVIEW.md) changes
  the coordinates in the elimination and checks the
  [stationary-value test](E8_ALL_AXIS_CONTACT.md) for the
  exceptional product harmonic. The [higher even case](E8_ALL_COMPETITOR_QUARTIC_REVIEW.md)
  and the two [odd](E8_ALL_ODD_POLAR.md)
  [calculations](E8_ALL_ODD_QUARTIC.md) cover the other
  harmonics. A proposed reduction of the polar discriminant
  to a cubic on every slice was false. The proof keeps the
  full sextic where required.
* Finally the marked meridians give triangular signs.
  Unknown earlier signs do not matter. The elementary
  Goursat step applies even to equal degrees. A nontrivial
  common quotient with a symmetric factor has a sign
  quotient since these degrees are at least five. Thus
  no proper subdirect product survives.

Over a regular semisimple target every inverse centralizes
that target. The Weyl action on the regular Cartan is free,
so marking identifies the quotient fibers with the ordered
fibers. The ordered product already fills the possible
factorwise action, and projection onto the marking group
is surjective. The geometric generic adjoint orbit is
integral, so the passage to the Lie target preserves
the finite splitting groups. All these statements concern
the generic cover and allow exceptional fibers elsewhere.

## 4. Reproduction and boundaries

Run in this directory with Sage and the project dependencies.
Omit a cache to rebuild every calculation. The full run
also includes the older exceptional and classical inputs.

~~~sh
PYTHONPATH=src:tools python3 tools/replay_irreducible_monodromy.py --full -j 4 --out irreducible-monodromy-verification.json
PYTHONPATH=src sage -python tools/verify_irreducible_notes.py
~~~

The [replay record](irreducible-monodromy-verification.json)
records input digests, exit codes and the ends of program outputs.
The [documentation report](irreducible-monodromy-documentation.json)
checks links, examples and note digests. Neither is formal
verification. The integrated replay reuses matching cached
runs. A separate E8 replay started with an empty cache.
The alternate sieve has a dedicated process so its prime
selection cannot change another run. The independent width
reconstruction is mathematically stronger evidence than
changing the primes alone.

The [degree minimum](E8_ALL_MINIMUM_REVIEW.md),
[second degree](E8_ALL_SECOND_REVIEW.md),
[branch lower bounds](E8_ALL_SIGN_DEGREE_REVIEW.md),
[local highest-root](E8_ALL_ROOT_RAY_REVIEW.md) and
[3875](E8_ALL_3875_REVIEW.md) results have separate checks.
The [complex scales](E8_ALL_COMPLEX.md), [powers](E8_ALL_POWERS.md),
[specialization](E8_ALL_SPECIALIZATION_REVIEW.md) and
[finite-field estimates](E8_ALL_FINITE_REVIEW.md) are
additional deductions with separate hypotheses. The
classification does not depend on them, on an asymptotic
single-fold theorem, or on any claim about generic sums
of representations.

There is no remaining support or label qualification in
the E8 group theorem. Exactly one ramification point on
a specified generic branch for every individual weight
would be a stronger local assertion. The
[contact analysis](E8_ALL_CONTACT_REVIEW.md) limits a
competing sheet but does not close this question. A
uniform closed formula for the degrees is also missing.
There is an exact terminating rule from the weights.
No priority or external validation is claimed.
