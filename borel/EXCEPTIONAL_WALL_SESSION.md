# Which permutations of a Springer–Cayley inverse fiber actually occur?

**E7 update, 13 December 2026.** The [all-weights theorem](E7_ALL_CLASSIFICATION.md)
and [proof guide](E7_ALL_GUIDE.md) supersede earlier finite
qualifications on the E7 **group**. All nonzero irreducible
highest weights are covered, including joint lists and lifts.
The local count of ramified packets remains a separate problem.

Research report for the chamber-wall session of 3 December 2026 (Chicago),
updated for [F4 on 11 December](F4_CLASSIFICATION_SESSION.md)
and [E6 on 13 December](E6_ALL_GUIDE.md).
The [earlier classification](IRREDUCIBLE_MONODROMY_CLASSIFICATION.md)
and [strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md) are inputs.
The all-representations question **remains open**. We have no
counterexample to maximality. **G2, F4 and E6 are complete.** E7 and E8 still
admit possible infinite families of exceptions. All extensions below are local project
deductions, internally checked to the extent specified. No priority
or external review is claimed.

For the two main advances start with the [exact simple-vertex
proof](WALL_FACE_SIEVE.md) and the [whole-chamber E6 proof up to a
finite set](WALL_FIELD_E6_COMPLETE.md). The latter uses the former
to dispose of several supports, then uses a different proof to
exclude infinite exceptional families on the other walls. The
[separate E6 review](WALL_E6_QUADRATIC_REVIEW.md) checks the last step.
The [original F4 proposal](WALL_F4_REMAINING_PATH.md) is now
superseded by the all-label theorem.

## The answer in the families we can prove

Let \(G\) be complex, simple, simply connected of exceptional type.
Let \(\lambda=\sum d_i\omega_i\ne0\) be dominant integral, using
ordinary Bourbaki labels throughout this report. Put
\[
 \chi_\lambda=\sum_\mu m_\mu t^\mu,\qquad
 B_\lambda(\theta_\lambda(t),-)=D\chi_\lambda(t)
                         =\sum_\mu m_\mu t^\mu\mu .
\]
Here \(D\) denotes log differentiation and \(B_\lambda\) is the trace
form of the representation. This is the [explicit torus formula of
Rogers](https://arxiv.org/abs/1701.01538) for the [generalized Cayley
map of Kostant and Michor](https://arxiv.org/abs/math/0109066).
The normalization gives \(d\theta_\lambda(1)=1\). For a regular
semisimple target \(h\) in the Cartan, every inverse \(g\) fixes
\(\theta_\lambda(g)=h\) under conjugation, hence lies in \(T\).
Work on a dense open of finite étaleness. Move \(h\) along loops
and continue every solution. We ask for the permutation group on
these **actual solutions**, equivalently the geometric Galois
action on the generic inverse points.

Write \(P,Q\) for the weight and root lattices. Replacing \(P\) by
\(M=Q+\mathbb Z\lambda\) removes the central kernel. We restore
all lifts. A packet is an orbit of the [rational deck group](UNIVERSAL_TORUS_DECK_THEOREM.md).
Let \(p\) count packets. It is the generic degree on the simply
connected source divided by the packet size. One can compute the
degree as the vector-space dimension of the Laurent algebra of the
displayed torus equations over the rational function field of \(h\),
using a basis of **P**. Our classification concerns the action,
and does not require a closed expression for that dimension.

**Maximal group rule.** Take every permutation in \(S_p\). Choose
origins in the packets. Independently of that permutation, allow
the following internal actions.

| Type | Packets | Internal actions |
|---|---|---|
| G2, F4, E8 | Singletons | None |
| E6 off \(Q\) | Singletons | None |
| E6 on \(Q\) | Central triples | Rotations \(a\in\mathbb F_3^p\) with \(\sum a_i\in B^{\rm rot}_\lambda\) |
| E7 on \(Q\) | Central pairs | Flips \(a\in\mathbb F_2^p\) with \(\sum a_i=0\) |
| E7 off \(Q\) | Pairs \(g,z g^{-1}\) for the central involution \(z\) | The same even-total flips |

The group is the indicated subgroup of shifts semidirect \(S_p\).
Commuting with deck translations prohibits reversing a triple.
The sum is independent of origins. To obtain \(B^{\rm rot}_\lambda\),
multiply all effective inverses in the effective torus. For each
divisor of the target, take the valuation vector of this rational
product modulo the cocharacters of the original torus. Their span
in \(\mathbb F_3\) is the answer. Equivalently take the orders of
the field norms of a basis of effective characters. This includes
residue degrees. Only escape hyperplanes can contribute. See the
[norm proof](GENERAL_ROTATION_FORMULA.md), the [oriented boundary
algorithm](BOUNDARY_EULER_ROTATIONS.md) and [examples of both
answers](E6_TOTAL_SESSION.md). These total restrictions hold even
where maximality is unresolved.

Where proved, this rule holds over the ordered Cartan, on taking
the simultaneous Weyl quotient and over the Lie algebra by the
[transfer theorem](UNIFORM_MONODROMY_TRANSFER.md). Equality of
degrees alone would not imply that assertion.

## Where the rule is exact

A support specifies which labels are positive, independently of
their sizes. Each row below gives entire supports with **no
exceptions**, including the smallest representations. Counts
describe these sufficient conditions. A weight outside a row may
also be settled by other arguments.

| Type | Sufficient condition | Entire supports covered this way |
|---|---|---:|
| G2 | Every nonzero weight, by the previous [rank-two proof](RANK_TWO_JOINT_MONODROMY.md) | 3 of 3 |
| F4 | Every nonzero weight, by the [F4 classification](F4_CLASSIFICATION_SESSION.md) | 15 of 15 |
| E6 | Every nonzero weight, by the [E6 classification](E6_ALL_CLASSIFICATION.md) | 63 of 63 |
| E7 | One positive label, or simple highest vertex | 24 of 127 |
| E8 | Same | 30 of 255 |

A highest vertex is simple here precisely when its primitive tangent
edge roots form a basis of \(Q\). To test it on E diagrams delete
the active nodes. Each remaining component must be a chain attached
by a single edge at one of its ends to the active tree, with distinct
active attachment positions. The empty complement passes. This
recovers all strictly dominant weights, previously settled. It also
gives 48 proper wall supports, 11 in E6, 16 in E7 and 21 in E8.
The [new proof](WALL_FACE_SIEVE.md) removes the finite remainder
of the [effective estimate](WALL_EFFECTIVE.md) on **every one**.
The separate ray proof includes every \(d\omega_i,\ d\ge1\)
regardless of the singularity of the vertex.

### What makes the proof work

1. The [E review](WALL_E_REVIEW.md) and [F4 review](WALL_F4_REVIEW.md)
   explain the fold and parity arguments. Even among all wall weights
   we obtain an odd packet permutation. The count uses ramification
   multiplicity and controls escape. Oddness does not imply a single
   transposition. In E, once the packet action contains \(A_p\),
   the [lift proof](WALL_LIFTS.md) supplies every zero-total shift,
   including at small weights. If the shift kernel were constant,
   a coloring compatible with deck translation would be unique
   up to a common shift. Weyl transport and the fiber near zero
   contradict such a coloring. The facet bound gives \(p\ge7\)
   throughout E. Thus the exact individual problem left in E is **alternating containment on ordered packets**. Outside
   an unspecified finite set in E even primitivity suffices by the
   [earlier isolated-fold argument](PRIMITIVITY_SUFFICES_E.md).
2. To prevent a persistent partition, use [adjunction](WALL_ADJUNCTION.md).
   For a nontrivial Weyl-stable intermediate extension over the
   target the sectional genus is positive. A pulled-back differential
   forces the Newton body of the product of internal ramification
   factors (with the specified multiplicities), after translation,
   strictly inside \((r-1)\operatorname{conv}(W\lambda)\) in rank
   \(r\). But the full log Hessian determinant has leading width
   \(r\) times the weight-polytope width by the [greedy formula](WALL_DET_NEWTON.md).
   Hence it suffices to control what that product omits. The exact
   simple-vertex proof uses a graph defined by preservation of orbits
   on ordered pairs, then the finite permutation-group argument in
   the effective proof. Its edges need not be individual meridians.
3. At a simple vertex use the [tail basis](WALL_SIMPLE_VERTEX.md).
   Follow one simple determinant component. The complementary
   product has active edge strings \((1+x_i)^{\ell_i}\), including
   the delicate [fourth-root exclusion](WALL_FOURTH.md). Each
   \(\ell_i\) has an explicit bound depending on parity and the
   diagram. A bad width would require all three end inequalities
   to be strict in the wrong direction. That leaves a finite
   search. More strongly, on each connected face the complementary
   product must divide a bordered moment determinant times all
   but one of the transverse layers, for **every** choice of the
   omitted layer. Intersecting these requirements on overlapping
   faces rules out every bad vector. This proves a theorem for
   unbounded labels. The primes used in the search check necessary
   integral divisibilities with surviving extreme coefficients.
4. The fundamental rays instead use the critical divisor at a
   singular vertex and its first returning layers. See [E ends](WALL_DET_END_ALTERNATING.md),
   [E internal nodes](WALL_DET_INTERNAL_ALTERNATING.md), [E fold](WALL_FOLD_FUNDAMENTAL.md),
   [F4 ends](WALL_FOLD_F4_END_SYMMETRIC.md) and [F4 internal nodes](WALL_FOLD_F4_INNER_SYMMETRIC.md).
   For both middle F4 labels positive use the [middle face](WALL_F4_MIDDLE.md)
   and [one missing end](WALL_F4_ONE_END.md). The last difficult
   weight requires the full determinant after two proper faces
   leave possible divisor degrees 106 and 122.

## What we know beyond those supports

**F4.** The [new proof](F4_CLASSIFICATION_SESSION.md) settles all
weights on 12, 13, 14, 24, 34, 124 and 134, removing the last
finite qualification. For example 124 denotes exactly nodes
1, 2 and 4. The [previous result](WALL_F4_THREE.md) covered
all but an unspecified finite set. Its
[phase proof](WALL_F4_PHASE.md) treats \(x\) and its growing powers
as independent tori before specializing. A second scaling near a
root mirror recovers regular terms lost in the leading pole. The
[exact binomial formula](WALL_F4_BINOMIAL_EXACT.md) identifies
all translated subtorus factors of the determinant, including
contracted ones. On a wall they occur just when ordinary labels
3 and 4 are odd, with multiplicity two on \(t^\alpha=-1\) for
each short positive root. This alone does not bound other factors.

**E types.** For any fixed bound on the fourth largest label the
rule holds with at most finitely many exceptions depending on that
bound. This includes every one of the 111 three-node supports.
One may also vary four labels without bound if they include at
least two diagram ends, with the same finite qualification.
There are 69 such choices among 120. The underlying proofs use
[shifted rays](WALL_SHIFTED_RAYS.md), [two endpoints](WALL_FIELD_PATH.md),
[three nodes including an end](WALL_FIELD_THREE.md),
[interior triples](WALL_FIELD_INTERIOR.md) and [four nodes](WALL_FIELD_FOUR.md).
These results allow unrelated growth rates and bounded labels
off the chosen nodes. An exact theorem for a support with all
other labels zero need not extend to a nonzero background.

### How sparse could a failure set be?

Write \(B\) for an upper bound on every ordinary label. The
[specialization theorem](WALL_FIELD_SPARSE.md) gives a finite union
of rational affine sets of dimension at most \(s-3\) for possible
failures with \(s\ge3\) freely varying labels. Indeed, while the
recession cone spans the direction space and codimension is at
most two, its extreme rays cover the varying labels and each uses
at most three. If it does not span, project along its rational span.
The projection is bounded and meets the projected lattice in
finitely many points. Both procedures lower dimension. See
[the detailed argument](WALL_FIELD_INTERIOR.md), §9. The
exceptional flats need not be effective.

* In E7 and E8 this gives at most \(O(B^3)\) and \(O(B^4)\)
  possible failures respectively, since strict weights are settled.
  The largest dimension \(d=3,4\) can occur only when just one
  interior node is missing. A top-dimensional flat can be thinned
  further unless all remaining coordinates vary, because otherwise
  the codimension among varying coordinates drops to at most two.
  Further, some extremal ray must use four nodes with at least three
  interiors. Indeed a positive circuit for three homogeneous
  equations has size at most four, and the other directions are
  covered. Any three columns on that circuit are independent.
  So three interior labels would be affine functions of the others.
  Restricting another active label to at most \(M\le B\) leaves
  \(O((M+1)B^{d-1})\) candidates on the wall by slicing those
  finitely many flats. These are upper bounds. To see why the
  direction argument alone stops here, equate three surviving
  interiors, each to the sum of the remaining coordinates on this
  wall. The resulting dimension is \(d\), yet no nonzero dominant
  direction in it is on the preceding list.
* In E6 the simple-vertex theorem already gives more. A four-node
  support with fewer than two ends must contain 3, 4, 5 and one
  end, hence is simple. A five-node support missing an end is also
  simple. On a five-node support missing an interior node, **every**
  four-subset contains two ends. The same argument as above now
  lowers dimension even at codimension three. Only points and
  finitely many rational lines can remain. An unbounded line with
  fewer than five growing labels again has only finitely many
  possible failures. Thus even before analyzing the last directions
  we obtain \(O(B)\), with infinite families possible only along
  arithmetic rays on the walls missing 3, 4 or 5. Opposition
  interchanges 3 and 5. This reduction was independently checked.

### Removing every possible infinite family in E6

**Historical intermediate theorem.** In E6 the bound on possible
failures over the *entire chamber* went from \(O(B)\) to \(O(1)\).
The [mixed-support proof](E6_ALL_CLASSIFICATION.md) now excludes
all remaining weights from the failure set.

The [five-label proof](WALL_FIELD_E6_COMPLETE.md) resolves both
remaining directions up to opposition. With node 3 missing, use
the path 1–3–4 and activate 2 and 5. With 4 missing, use 3–4–5
and activate 1 and 6. The Hessian determinant on that path has
a genuine scalar factor of multiplicity two. If it stayed separate
in the full determinant a factor would retain positive scalar
degree after bringing in the two layers at equal orders. At a
suitable point their contributions can be tuned so the leading
two-by-two determinant is a **nonzero constant** in the scalar
variable. This contradicts the retained degree. Propagation
along the diagram now handles the entire determinant. The argument
applies to arbitrary ratios of the growing labels and an arbitrary
dominant background in the phase calculation. Recursive specialization
therefore leaves only finitely many weights, even allowing unequal
rates of growth. The finite identities pass separate calculations
at 257 and 173. See also the [third-prime review](WALL_E6_QUADRATIC_REVIEW.md)
for the residual quadratic and the implications checked separately.

## What happens with several representations?

Take distinct weights of one type and the same target, with trace
normalization. Repeated identical maps have the same continuation.
The following assertions about independent signs hold even when
the individual packet groups remain undetermined. Where the
individual maximal groups are proved, sign independence supplies
independent packet permutations by the normal subgroup argument,
and the joint lift arguments give the stated internal actions.

* G2 was already settled for arbitrary lists.
* In [F4](WALL_F4_JOINT_ALL.md), [E6](WALL_E6_JOINT.md) and
  [E7](WALL_E7_LAST_RAY.md) the signs of all packet permutations
  are independent for **every** such list. This now gives products
  on all F4 lists and on individually classified E7 lists. In E6 impose
  only the following joint condition. For each common hyperplane
  form the vector of its norm valuations modulo the original
  cocharacters, one component per triple cover, zero if absent.
  The totals must belong to the span of these vectors. Taking
  the product of separately allowed totals can be wrong, for
  example for dual representations. This is a real dependence
  already accounted for in the conjectured rule.
* In [E8](WALL_E8_JOINT.md) a sufficient criterion uses two D6
  tensor products. It includes all 63 supports where nodes 1 and
  8 are positive and at least one label from 2 through 7 is
  positive. With trace normalization one can mix in the whole
  highest-root ray \(d\omega_8\). Other weights may pass the
  test individually for admission to this list. The count 247
  out of 252 for binary inputs is a check on those inputs only.
  The required divergence in this approach can actually fail,
  for instance at \(\omega_7\). This gives no dependence of signs.
  Independently the [earlier large-weight theorem](PRIMITIVITY_SUFFICES_E.md)
  supplies joint groups when every entry is sufficiently large
  with primitive ordered packet action. Arbitrary mixtures with
  small E8 entries remain open.

## Why the literature does not already give this argument

The published trace construction and weight calculation give
the map. Weyl characters, norms, adjunction, the finite permutation
group results cited in the [configuration argument](REGULAR_ALTERNATING_THEOREM.md)
and the minimal-degree input discussed in [adjunction](WALL_ADJUNCTION.md)
are background. For the latter compare [Eisenbud, Green, Hulek and
Popescu](https://arxiv.org/abs/math/0404517). The logarithmic tangent
argument is given in the project proofs, with [Ax](https://annals.math.princeton.edu/1971/93-2/p03)
as related background. [Esterov's theorem on general systems](https://arxiv.org/abs/1801.08260)
does not license replacing the fixed, correlated vector coefficients
\(m_\mu\mu\) by independent general coefficients. The variable here
is the target of a single fixed character. The deductions about
monodromy in these notes need the additional proofs indicated above.
This is a comparison of hypotheses, without a comprehensive claim
of novelty.

## Independent checks and failures that changed the proof

* See the [fold audit](WALL_FOLD_AUDIT.md), [E review](WALL_E_REVIEW.md),
  [F4 review](WALL_F4_REVIEW.md) and [phase review](WALL_FIELD_REVIEW.md).
  The checks include corrections to an edge curvature sign and
  a first-layer coefficient in F4. Counting a visible fold without
  controlling the others would overstate what parity proves.
* In the exact F4 mixed cases, second programs use Freudenthal
  multiplicities and different specializations. In E, the first
  D4 calculation missed a central-label contribution in a leaf
  exponent. The [independent D4 review](WALL_D4_REVIEW.md)
  caught it. After correction both routes exclude all 4,307
  initial inputs on the nine three-node simple supports.
* On 15 four-active supports the complete primary calculation
  reduces 64,138 inputs to zero. The [second review](WALL_FOUR_ACTIVE_REVIEW.md)
  reproduces the input set and checks representative determinants
  and the projection logic. On the 24 larger supports the full
  recursion passed twice, varying the larger-window primes. The
  [independent implementation](WALL_LARGER_REVIEW.md) verifies
  all 2,210 A2 and 899 A3 pair tests using Jacobi–Trudi and
  Pieri. The two larger runs share some code and final tests.
  We have not independently reimplemented every large determinant.
* The [computation manifest](irreducible-monodromy-verification.json)
  records commands, input hashes and outcomes. A replay can reuse
  successes only for matching inputs and commands. The
  [documentation manifest](irreducible-monodromy-documentation.json)
  records structural checks. Neither checks the prose as a formal
  proof. To repeat from the directory of this note with Sage available,
  run the following, or use the shorter commands in the relevant proof.

~~~sh
PYTHONPATH=src:tools python3 tools/replay_irreducible_monodromy.py --full -j 4 --out irreducible-monodromy-verification.json
sage -python tools/check_wall_prefix.py --second -j 4
PYTHONPATH=src sage -python tools/verify_irreducible_notes.py
~~~


## What would finish the problem?

1. **E6 is complete for the group.** See the [proof guide](E6_ALL_GUIDE.md)
   for the distinction between packet monodromy and a single local exchange.
2. **Remove infinite families in E7 and E8.** The [preliminary E7 directions](WALL_E7_NEXT.md) and the two-layer E6
   calculation suggest testing principal minors for several
   rank-one returns. There is also a new [plane determinant
   criterion](WALL_PENCIL_CRITERION.md). Two higher-rank layers
   can suffice even if no constant determinant can be made.
   Its proof and a cubic control have been checked separately.
   Whether actual remaining characters meet its hypotheses is
   open. A single direction alone would leave exceptional affine
   subspaces, so one should aim at a covering theorem.
3. **Then finish arbitrary lists in E8.** Separate packet signs
   even for the small entries outside the tensor test, or identify
   a genuine dependence. Numerical arithmetic specialization and
   other root systems are separate questions.

The arithmetic results for E6 are in the [separate guide](E6_ALL_GUIDE.md).
The all-weights classification across all five types and the stronger
single-exchange question remain unresolved.
