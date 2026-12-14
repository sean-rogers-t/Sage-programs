# What inverse monodromy means for E7

## The question in the notation of the original map

Let \(G\) be simply connected of type E7 over \(\mathbb C\), and
let \(V(\lambda)\) be any nontrivial irreducible representation.
The [trace projection of Kostant and Michor](https://arxiv.org/pdf/math/0109066)
gives \(\theta_\lambda:G\to\mathfrak g\).
On a maximal torus \(T\), [Rogers, Theorem 1](https://arxiv.org/pdf/1701.01538)
determines the map from the weights. Write the weights as columns
\(\mu\) in fundamental-weight coordinates, with multiplicities
\(m_\mu\). In simple-coroot coordinates the torus formula is
\[
   F_\lambda(t)=
        \left(\sum_\mu m_\mu\mu\mu^t\right)^{-1}
                   \sum_\mu m_\mu\,t^\mu\mu .
\]
It takes the identity to zero, with identity derivative there.

**Fix a general right side \(h\). Which permutations of the
solutions of \(F_\lambda(t)=h\) can one obtain by continuing the
solutions as \(h\) varies and returns to its starting value?**
A dense open suffices, chosen so the finite number of solutions
stays constant and every solution moves locally uniquely.
There is an equivalent field question. Adjoin all solutions at
once to the rational functions of the generic target and take
the Galois group in its permutation action.

This reverses the direction of the calculation in the torus
formula. It also differs from pulling a polynomial on the Lie
Cartan back to a character or taking its Borel image in the
cohomology of a flag variety. The current group result does
not set new Smith factors or describe the descent of Schubert
classes. It also leaves the minimum Cayley degree over arbitrary
rational equivariant maps outside its scope.

## The answer

The following is the [project theorem and proof](E7_ALL_CLASSIFICATION.md).
Write \(\lambda=\sum d_i\omega_i\) in Bourbaki numbering.
Let \(z\) be the nonidentity central element, and \(N=2p\)
the degree on the simply connected group.

1. **Identify the pairs.** When \(d_2+d_5+d_7\) is even they
   are \(\{g,zg\}\). The representation factors through the
   adjoint group. When this sum is odd they are
   \(\{g,zg^{-1}\}\). The representation is faithful, but both
   inversion and multiplication by \(z\) negate the map. Their
   composition is therefore invisible in the output.
2. **Permute the pairs.** Every permutation of the \(p\)
   pairs occurs.
3. **Choose the reversals.** Fix an ordering in each pair.
   After moving the pairs by any permutation, reverse an even
   number of their orderings. Every one of those choices is
   attainable and an odd number is impossible.
4. **Compare different weights.** For distinct weights over
   one target all these operations can be made independently.
   Actions on exact repetitions agree. The same independence
   holds for distinct weight and positive scale pairs.

This gives \(2^{p-1}p!\) permutations, the group conventionally
denoted by \(W(D_p)\). The letter D describes the resulting
permutation group, with no change to the original group of
type E7. For example one may flip precisely the members of
pairs 3 and 9 without moving the other points. One cannot flip
only pair 3. The deck involution interchanges the members of
**all** pairs. It belongs to the group because \(p\) is even.

| Representation | Actual points | Pairs | Pairing | Nonconical degree for packet sign |
|---|---:|---:|---|---:|
| \(\omega_7\), the 56 | 7272 | 3636 | \(zg^{-1}\) | 31752 |
| \(\omega_1\), adjoint | 33664 | 16832 | \(zg\) | 140224 |

These are the unique smallest and second smallest values in
both degree columns, among single nontrivial irreducibles.
The two counts of actual points and the individual branch
degrees use the earlier [degree](EXCEPTIONAL_DEGREES.md),
[minuscule](EXCEPTIONAL_MINIMAL_MONODROMY.md) and
[adjoint](E7_BRANCH_GEOMETRY_AUDIT.md) arguments. The new
comparisons rule out all competing weights. For every weight
the [generic Laurent algebra](E7_ALL_CLASSIFICATION.md) in §2
determines \(p\) in finite time in principle. There is no claim
of a short numerical formula in the seven labels, and giving
only the lattice volume can give a wrong answer.

The last column measures a different object. Take the sign
of the permutation **of pairs**. This defines a quadratic
extension. In the ordered target take the degree of the reduced
union of its branch hypersurfaces, omitting those stable under
all scalar dilations about zero. The ordinary sign of the
permutation of all \(2p\) points is always positive and would
give no information here.

## What the proof had to establish

The group theorem uses the regular semisimple locus. An inverse
commutes with its image by equivariance. At a regular semisimple
target it therefore belongs to its centralizing torus. This is
why the ordered calculation controls the group inverse problem.
An additional argument checks passage through the Weyl quotient.
The group on inverses is unchanged on that quotient and on
\(\mathfrak g\). Retaining the Weyl marking gives an independent
\(W(E_7)\) factor.

The main issue is to prove that every pair permutation occurs
for *each* highest weight. Earlier arguments handled the seven
one-node supports and seventeen further supports with simple
highest vertex. The other 103 supports include infinite
families with positive labels increasing at unrelated rates.
The following is the shortest route through the new arguments.

| Step | What it proves | Checks |
|---|---|---|
| [Leading determinant](E7_ALL_VERTEX.md) | A single simple prime receives the selected fold of the leading equations and lifts to the full character. | [Second construction](E7_ALL_VERTEX_REVIEW.md) |
| [Lower bound on its width](E7_ALL_UPPER.md) | In some direction its exponent polytope is at least six times as wide as the weight polytope. | [Word expansion](E7_ALL_PATH_REVIEW.md), [pencils](E7_ALL_PENCILS_REVIEW.md), [scalar tests](E7_ALL_SCALARS_REVIEW.md), [second sieve](E7_ALL_SIEVE_REVIEW.md) |
| [Large group on pairs](E7_ALL_BRANCH.md) | Residues of inverse differentials detect individual swaps preserving all ordered-pair orbits. Adjoining them connects all pairs by the width bound. A finite group argument gives alternating containment. | [Geometry](E7_ALL_GEOMETRY_REVIEW.md), [degree check](E7_ALL_BRANCH_REVIEW.md) |
| [Signs](E7_ALL_SIGNS_REVIEW.md) and [lifts](E7_ALL_CLASSIFICATION.md) | The packet group is symmetric, all even reversals occur, and distinct weights have independent actions. | [Quadratic field and parity audit](E7_ALL_LIFTS_REVIEW.md) |

The last part of the large-group step uses the published
classification of finite doubly transitive groups. The width
and inverse calculations are project deductions. An exact
diagram or polynomial check verifies the stated finite part
of an argument. It does not independently prove analytic
continuation, the geometric implications or a literature
priority claim.

## Stronger questions and separate conclusions

* **One branch versus the whole group.** Any desired swap of
  two pairs without moving other pairs exists as a group element.
  It might require composing loops. Counting the ramified pairs
  on a *single* local meridian is stronger. The
  [competing-order analysis](E7_ALL_LOCAL.md),
  [lines on the leading branch](E7_ALL_LOCAL_LINES.md) and
  [dual argument](E7_ALL_DUAL.md) concern this stronger question.
  The [large-weight result](ALL_SUPPORT_SINGLE_FOLD.md)
  does not supply an explicit list of any remaining exceptions.
* **Extrema.** See the [facet bound](E7_ALL_MINIMUM.md), its
  [independent comparison](E7_ALL_MINIMUM_REVIEW.md), the
  [sign divisor argument](E7_ALL_SIGN_DEGREE.md), the
  [second degree comparison](E7_ALL_SIGN_DEGREE_REVIEW.md) and
  the [D6 branch calculation](E7_ALL_D6.md) with a
  [separate intersection count](E7_ALL_D6_REVIEW.md).
* **Changing the coordinates.** The [rigidity theorem](E7_ALL_RIGIDITY.md)
  characterizes equality of generic packet splitting fields
  after polynomial changes of coordinates. The [stronger lifting
  statement](E7_ALL_RIGIDITY_REVIEW.md) allows a dominant
  polynomial change provided a rational map of sources exists.
* **Further covers.** A [torus isogeny](E7_ALL_ISOGENIES.md)
  introduces translations within each packet. The possible
  totals for twisted entries are computed by directed orders
  at infinity. [Parity tests](E7_ALL_ISOGENIES_PARITY.md)
  and the [odd multiples of the Weyl vector](E7_ALL_ISOGENIES_RHO.md)
  show why such totals are relevant. Distinct original maps
  remain independent even when their *additional* torus covers
  acquire a shared restriction.
* **Arithmetic.** Over a split characteristic-zero field the
  original generic arithmetic group is the geometric one.
  Extra torus levels can introduce [cyclotomic constants](E7_ALL_ARITHMETIC.md).
  An individual specialized target need not have the generic group.

* **What happens over number fields?** On a general affine
  line in the ordered Cartan or the Lie algebra, all but
  finitely many parameters of degree at most 50 have the
  full unmarked Galois group. This is an ineffective
  [specialization statement](E7_ALL_SPECIALIZATION.md).
  The [height theorem](E7_ALL_HEIGHT.md) addresses how long
  that phenomenon persists when labels grow.
* **What would one observe over finite fields?** On the good
  open an actual rational inverse always brings its mate.
  Under the growth and prime restrictions in the
  [reduction theorem](E7_ALL_REDUCTION.md), the number of
  rational pairs approaches the Poisson law of mean \(1/2\)
  as the degrees grow. Thus most targets have no inverse
  over their own field. The probability of at least one
  tends to about 39.35 percent. This is compatible with a
  mean of one actual rational inverse per good target.
  The [fixed-weight law](E7_ALL_FINITE.md) keeps the exact
  finite degree and explains how to observe the extra
  translation constraints on square-root covers.

The [end-to-end audit](E7_ALL_FINAL_REVIEW.md) traces the
evidence for the group theorem without requiring the later
extensions. The [session record](E7_ALL_SESSION.md) tracks checks, corrections
and the precise boundary of the conclusions. The current results
are working research proofs with internal audit.
