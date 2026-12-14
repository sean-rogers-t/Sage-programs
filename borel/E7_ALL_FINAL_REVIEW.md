# E7 inverse classification, final proof audit

## 1. What is being asserted

Use the [theorem and formula](E7_ALL_CLASSIFICATION.md), §§1–2.
The simply connected group, the irreducible module and its
trace form are part of the assertion. Work first over
\(\mathbb C\). For **every** nonzero dominant weight the actual
degree is \(2p\) with \(p\) even. The inverse group on these
points is
\[
      H_p=\{(a,\sigma)\in\mathbb F_2^p\rtimes S_p:
                                  \sum_i a_i=0\}.
\]
This is a permutation representation, including the specification
of the pairs. Distinct weights on a common target have product
action, even in the event of equal degrees. There is no
undetermined exceptional weight in the statement. Determining
\(p\) by a generic Laurent algebra is part of the answer. A
closed formula in the seven labels is a further question.

The review concerns deductions in this project. It is an internal
audit of a mathematical proof and the supporting finite checks.
It makes no priority claim. For a short account of the research
question and examples see [the guide](E7_ALL_GUIDE.md).

## 2. Inputs and dependency order

**Published starting points.** The projection uses the trace
form and the equivariant construction in
[Kostant and Michor, §§2–3](https://arxiv.org/pdf/math/0109066).
The formulas for its Cartan restriction in weights are
[Rogers, Theorem 1](https://arxiv.org/pdf/1701.01538).
These are inputs in the forward direction. The Weyl character
formula, standard Weyl group and Levi theory, and the external
results in the cited geometric and permutation group arguments
are other inputs. In particular alternating containment below
uses the classification of finite doubly transitive groups,
in the form tabulated by
[Buekenhout et al., Table 4](https://cage.ugent.be/~hvm/artikels/36.pdf#page=16).
The inverse group is a project deduction.

**Earlier research inputs.** Single-node support uses the
[end](WALL_DET_END_ALTERNATING.md) and
[internal](WALL_DET_INTERNAL_ALTERNATING.md) ray theorems.
The simple vertices with more than one positive label use
[the face proof](WALL_FACE_SIEVE.md) and the
[strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md). The
counts are seven, seventeen and 103 further supports, hence
all \(2^7-1\). There is no assumption of positive labels
outside the prescribed support. Earlier proofs of the two
numerical degrees in the guide are separate from the group
classification. None of the two degree minima, local uniqueness
refinements, large-height estimates or finite-field limits is
an input to the characteristic-zero group proof.

**New proof for 103 supports.** The [upper-bound note](E7_ALL_UPPER.md)
connects all the determinant calculations. The
[branch note](E7_ALL_BRANCH.md) then gives the geometric and
permutation argument. The next two sections audit these
interfaces. The final transfer in §5 uses the earlier
ordered-packet sign argument, including the two end rays,
and the central and twisted lifts. The audits supply other
proofs of some steps and reuse the earlier proofs where indicated.
An independent implementation of a finite implication can
still share the same mathematical hypotheses as its first proof.

## 3. Which part of the determinant is controlled?

Write \(P_\lambda=\operatorname{conv}(W\lambda)\).
The torus with character lattice \(M=Q+\mathbb Z\lambda\)
has \([M:Q]=q=1,2\). It is important to separate the root
lattice in the determinant calculation from this effective
torus and from the simply connected torus of lattice \(P\).

1. **A particular component.** At the first active cost the
   determinant is the bordered Hessian of the sum over roots
   of cost one. The [vertex argument](E7_ALL_VERTEX.md) and
   [reconstruction](E7_ALL_VERTEX_REVIEW.md) identify a simple
   component carrying the nonconical leading branching.
   The lift to the effective lattice and Weyl stability concern
   the *prime carrying that component*. Removing a repeated
   angular factor of the complement from the computation without
   a bound would not suffice. The proof retains the entire
   complement with its multiplicities.
2. **Zeros on edges.** The [short-string comparison](E7_ALL_EDGES.md)
   and [second calculation](E7_ALL_EDGES_REVIEW.md) treat
   curvature and the three failures of the first mass inequality.
   The [word calculation](E7_ALL_PATH.md) and
   [reconstruction by Weyl words](E7_ALL_PATH_REVIEW.md)
   handle the leading displacement at long-string zeros. The
   grouped numerator uses two different first arguments on
   reflection. The shared-component subtraction and the
   same-arm budget are needed. The additional finite tests
   include 84 arm comparisons and 164 shared-component tests.
   Those are identity checks alongside a proof for arbitrary
   labels.
3. **Why displacement controls a factor.** At each nonreal
   candidate the monic factor forced by a zero of the complement
   would have to select a nonempty subset of roots of a leading
   pencil with polynomial mass coefficients and only listed
   angular denominators. This is the
   [selection argument](E7_ALL_PENCILS.md) with
   [independent audit](E7_ALL_PENCILS_REVIEW.md). In particular
   one differentiates the original character before restricting
   to the moving constraint. The terminal cases use
   [scalars](E7_ALL_SCALARS.md), [tails](E7_ALL_TAILS.md),
   [the scalar and A1 review](E7_ALL_SCALARS_REVIEW.md),
   [angular identities](E7_ALL_ANGLES.md), [outer attachments](E7_ALL_OUTER.md)
   and [D5 spin](E7_ALL_BRANCH_SPIN.md). The single remaining A1
   angle requires one more coefficient. The transfer between
   free and attached edges is made in the order justified in
   the upper-bound note. The conclusion allows \(-1\).
4. **Width.** Assume failure of width at least
   \(6w_u(P_\lambda)\) in every listed end direction. The
   [sieve](E7_ALL_SIEVE.md) obtains finite ranges *from that
   failure*. Face divisibility and the edge restrictions must
   hold on a full assignment. Both implementations found none.
   The [second sieve](E7_ALL_SIEVE_REVIEW.md) derives and
   checks its own ranges and divisor tests. It starts with
   95 nonempty ranges, the other eight already impossible,
   and has 522 six-position prefixes and zero at seven
   positions. Any computational skip there retains possibilities.
   A modular obstruction uses nonvanishing extreme coefficients
   to retain the degree of a proposed divisor. Thus an absence
   of assignments gives a characteristic-zero implication.
   A sampling cutoff on Dynkin labels would not have this force.

## 4. Why this gives alternating containment

**Selected inverse sets.** Put \(q\lambda=g\nu\) with \(\nu\)
primitive in \(Q\). Both signs of the extreme vertex give
\(b=2g/q\) distinct slices of packet labels. Opposite points
give different effective inverses at \(q=1\), whereas at
\(q=2\) the opposite chart already represents the same pairs.
The fold at reciprocal masses is ordinary, with nonconical
branch. The common-level scaling and the normal-span calculation
apply to every component of the radial cut. For uniqueness
on those slices the [geometry review](E7_ALL_GEOMETRY_REVIEW.md)
checks the specialization of a hypothetical second critical
inverse, including possible escape. Bounded masses alone would
not imply bounded letters. The residue argument, defining
components, singular D5 face and modulus test supply the
remaining steps. This produces \(b\) disjoint subsets of
\(m\) packets, carrying independent symmetric actions in the
restriction to the subsets. Other packets can move.

**From subsets to all packets.** Orbital matrices act by
scalars on the relevant columns of inverse log forms. For
the twisted pair the top form is anti-invariant. Degree six
is necessary here. The independent geometric review also
derives the degree-six scalar assertion and checks the
additional possible residues on edges. A difference of two
residues produces a line fixed by every orbital matrix and
its transpose. Reflection in that line swaps the two packet
labels and preserves every orbital. This logical step places
the swap in the group *preserving the orbitals*. It does not
place it in the original monodromy group.

The swapping graph is invariant under monodromy and Weyl
transport. On the moving fold the two labels do give the local
exchange at that particular **source** prime. Simultaneous
ramification elsewhere above the same divisor does not change
its ramification index over the graph field. A disconnected
graph would therefore give a proper intermediate field with
the indicated ramification. [Adjunction](WALL_ADJUNCTION.md)
puts a translate of the critical Newton polytope strictly
inside \(6P_\lambda\). Width contradicts this. The graph is
connected and its swaps generate a symmetric group preserving
all orbitals, hence the actual action is doubly transitive.

**Excluding smaller groups.** The [slice review](E7_ALL_BRANCH_REVIEW.md)
checks the inequalities \(m\ge20,\ m\ge8\|\nu\|\). The
[configuration theorem](REGULAR_ALTERNATING_THEOREM.md)
uses the independent actions on subsets to exclude the other
doubly transitive alternatives. At the remaining numerical
comparison these would force
\[
  7\cdot 2^{b(m-1)-5}\le p
     <17000(bm/16)^7.
\]
For \(b=1,m=20\) the left side is 114688, the right side
is less than 81063. For each increment of \(m\) the right
side grows by a factor at most \((21/20)^7<2\), and for an
increment of \(b\) by at most \(2^7<2^{19}\). The left
side grows at least that fast in each case. The volume was
used as an **upper** bound, without equality. This yields
alternating containment.

## 5. Sign, lifts and all three bases

* Use the [plane proof](WALL_E7_JOINT.md) and
  [highest-root argument](WALL_E7_LAST_RAY.md). The
  [independent sign comparison](E7_ALL_SIGNS_REVIEW.md)
  supplies a real and circle-coordinate proof for the
  residual end-ray list, retaining the preceding plane
  exclusions. It handles positive rescalings as well. Thus
  all packet signs occur independently, and each packet
  group is symmetric.
* The sign of the permutation of the **actual points** is
  the parity of flips. This is always zero additively.
  The [lifting audit](E7_ALL_LIFTS_REVIEW.md) checks the
  adjoint-torus product for central pairs and the meridian
  argument for twisted pairs. An additional possible
  character after Weyl return is tested at \(-1\) by a
  half-turn at a generic pole. On the problematic orbit of
  size 126 a unit coefficient changes sign under the
  half-turn followed by central translation, proving even
  multiplicity, so that \(p\) is even also for the faithful
  case.
* For attainment the audit gives a separate quadratic-field
  obstruction. Zero or constant kernel would force a
  quadratic field in the field of a single inverse. Its
  normalized square root is a Weyl invariant Laurent
  polynomial nonzero above zero and negated by the mate map.
  The two explicit zero-fiber witnesses contradict that.
  Permutations of any nonconstant kernel vector then give
  all even differences. The group is \(H_p\).
* This group has only the packet sign as a simple quotient.
  Goursat's lemma now gives the joint product by induction
  on list size, even if different entries have equal degrees.
  This proof uses no assertion that different weights
  have different degrees.
* On the quotient there is one common marking, with independent
  group \(W\) if retained. Over regular semisimple Lie targets
  equivariance makes every actual inverse commute with its
  output. Diagonalization recovers exactly the unmarked
  inverses. The generic orbit is geometrically integral.
  This explains the field transfer and rules out an extra
  choice of diagonalizer acting on these inverses.

## 6. Boundaries and reproducibility

The group result above does not depend on proving one
transposition by a single local meridian on the whole fiber.
It does not compute the monodromy over special targets or give
a numerical formula for each degree. The [session record](E7_ALL_SESSION.md)
indexes the separate local, isogeny, extremal and arithmetic
results and their limits. In particular distinguish the
single-fold input used for one asymptotic estimate there
from the unrestricted group theorem.

Use the existing tools from this directory, with Sage on the
path. For a fresh replay omit the optional cache.

~~~sh
PYTHONPATH=src:tools python3 tools/replay_irreducible_monodromy.py --full -j 4 --out irreducible-monodromy-verification.json
PYTHONPATH=src:tools sage -python tools/verify_irreducible_notes.py
~~~

The [execution report](irreducible-monodromy-verification.json)
records the commands, exit statuses, output tails and digests
of their inputs. The [document report](irreducible-monodromy-documentation.json)
records the local links and content digests. These are checks
of saved computations and navigation. Neither is a proof
checker for the arguments in prose.
