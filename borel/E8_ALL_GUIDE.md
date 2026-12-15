# What the E8 inverse theorem says

## From the weights to the question

Take a nontrivial irreducible representation \(\rho_\lambda\)
of the simple simply connected complex group \(G\) of type E8.
Write \(\lambda=\sum_{j=1}^8 d_j\omega_j\), with nonnegative
integral labels. Write \(T\) for a maximal torus and
\(V=\mathfrak t\). For E8 the weight and root lattices agree.
Use fundamental weights for the weight columns \(\mu\) and
simple coroots for the output coordinates on \(V\). If
\(m_\mu\) is the weight multiplicity, put
\[
      C_\lambda=\sum_\mu m_\mu \mu\mu^{\mathsf T},\qquad
      \theta_\lambda(t)=C_\lambda^{-1}
                           \sum_\mu m_\mu t^\mu\mu .
\]
This is the [explicit torus formula](https://arxiv.org/pdf/1701.01538)
for the [generalized Cayley map](https://arxiv.org/pdf/math/0109066).
The matrix comes from the trace pairing. At \(t=1\) the
weighted sum is zero and its differential is the same matrix.
The map thus has finitely many inverses at a general target.

The previous Springer–Borel questions used the formula by
pulling functions **back** along \(\theta_\lambda\). Here
we fix the output \(h\), solve \(\theta_\lambda(g)=h\),
and vary \(h\). The calculations use the same forward map.
There is no passage to a cohomology quotient in this inverse
problem.

## The answer

On a dense open of good targets, label the \(N_\lambda\)
solutions once. Choose another representation and label its
solutions over that same target. Continue the solutions
along a loop and return to the starting value.

**Every rearrangement of the first list occurs together with
every rearrangement of the second** if the weights are distinct.
The same holds for any finite number of distinct weights.
The simultaneous permutation group is
\[
                            \prod_\lambda S_{N_\lambda}.
\]
Repeated copies of a map follow the same permutation. This
result holds without exceptions on the walls. Even if two
degrees agree, distinct weights have independent normal
closures. There are no central lifts to account for in E8.
Inversion sends \(h\) to \(-h\), so it does not pair different
solutions at a general fixed \(h\).

For regular semisimple \(h\), any inverse centralizes \(h\)
by equivariance. The torus calculation therefore counts the
actual group inverses. Choosing a Cartan representative is
a Weyl marking. There is one representative of each inverse
over the chosen marking, and retaining this marking contributes
an independent \(W(E_8)\). See the [precise theorem](E8_ALL_CLASSIFICATION.md)
and [comparison of the five exceptional types](EXCEPTIONAL_ALL_CLASSIFICATION.md).

### Two concrete sizes

| Highest weight | Representation dimension | Number of inverses | Degree of the reduced nonconical branch on the ordered Cartan |
|---|---:|---:|---:|
| \(\omega_8\), adjoint | 248 | 328,320 | 2,626,560 |
| \(\omega_1\) | 3,875 | 9,778,560 | 81,454,080 |

For example one loop can interchange just two of the
9,778,560 solutions while fixing all the adjoint solutions.
These are the unique [smallest](E8_ALL_MINIMUM.md) and
[second smallest](E8_ALL_SECOND.md) numbers of inverses in
this representation family. No claim is made that either
is the smallest degree attainable by an arbitrary equivariant
rational map. The last column counts intersections with
a general line. The number there is a different invariant.

For \(\omega_1\), using only the weight polytope would give
10,316,160 inverses. At infinity 6,720 faces contribute
80 each, so the correction is 537,600. In general the
[Laurent algebra rule](E8_ALL_CLASSIFICATION.md) gives an
exact procedure. On \(m\omega_8\) there is a more efficient
[local formula](E8_ALL_D7_LENGTHS.md) and a
[uniform local rank bound](E8_ALL_D7_LENGTHS_BOUNDS.md).

## How 255 support choices cover infinitely many weights

The support is the set of positive labels. Fixing it still
leaves every positive integer on each selected node.
Eight choices have only one positive label and 22 others
have a simple tangent cone. Prior arguments covered those
groups. The remaining 225 choices required new steps.

1. **Find a branch.** Near the highest weight the first
   lower terms of the character have a particularly simple
   form. They are indexed by the positive roots whose
   coefficients on the active nodes sum to one. An ordinary
   fold of the leading equations persists for the actual
   map. The [critical divisor proof](E8_ALL_VERTEX.md)
   identifies one particular factor of the log Hessian
   determinant carrying it.
2. **Prevent a hidden partition.** The [edge](E8_ALL_EDGES.md),
   [path](E8_ALL_PATH.md) and [face](E8_ALL_SIEVE.md)
   arguments control what the other determinant factors
   can absorb. In at least one direction the distinguished
   factor has width at least seven times that of the weight
   polytope. The adjunction bound for a proposed partition
   would require strictly smaller width.
3. **Force a large permutation group.** In the [branch proof](E8_ALL_BRANCH.md)
   the leading folds identify swaps preserving all the
   orbits on ordered pairs of actual solutions. Connecting
   these swaps via the preceding width estimate proves
   double transitivity. A finite group argument forces the
   alternating group. One odd permutation completes the
   individual symmetric group.
4. **Separate the signs.** Several symmetric actions could
   still be required to have equal signs. The
   [simultaneous sign proof](E8_ALL_SIGNS.md) finds loops
   with a triangular pattern of signs and an odd sign on
   each diagonal. The argument allows a zero quadratic
   coefficient. Assuming that coefficient is always
   positive would miss actual weights. A group quotient
   argument then removes every remaining dependency.

The [audit](E8_ALL_FINAL_REVIEW.md) distinguishes symbolic
arguments, exact computations and inherited inputs. These
are internal research results, without a priority claim.

## Consequences and further questions

* **Local geometry.** A single loop can be a concatenation.
  Shrinking it to a small circle around one branch and
  still getting just one exchange is stronger. This is
  established on the [whole highest-root ray](E8_ALL_ROOT_RAY.md)
  and at [the 3875](E8_ALL_3875.md). For general weights
  there is a [finite qualification](ALL_SUPPORT_SINGLE_FOLD.md).
  The [contact comparison](E8_ALL_CONTACT.md) and
  [isolated-face result](E8_ALL_CONTACT_GAP.md) constrain
  what another critical inverse could do.
* **Changing the map.** The [complex-scale theorem](E8_ALL_COMPLEX.md)
  allows distinct weights at arbitrary nonzero scales.
  For repeated weights see [the fixed-axis proof](E8_ALL_PHASE_AXIS.md)
  and [the no-triple-zero criterion](E8_ALL_PHASE_AXIS_REVIEW.md).
  [Target changes](E8_ALL_RIGIDITY.md) and
  [taking powers](E8_ALL_POWERS.md) answer different
  questions. In particular \(\theta_\lambda(g^m)\) has
  \(m^8N_\lambda\) inverses. The irreducible highest weight
  \(m\lambda\) generally gives another degree.
* **Arithmetic.** On a general line over a number field
  [the specialization theorem](E8_ALL_SPECIALIZATION.md)
  gives only finitely many losses of the full unmarked
  inverse group among parameters of degree at most 3568.
  Away from the [excluded primes](E8_ALL_REDUCTION.md)
  the [finite-field theorem](E8_ALL_FINITE.md) gives a law
  for the number of rational inverses, also for powers.
  In the stated growing-degree range the original counts
  converge to independent Poisson variables of mean one.
  These are assertions about varying parameters, with no
  promise of the full group over a prescribed number.
* **A uniform route across types.** One can add the same
  generic direct sum of fundamental modules and their tensor
  squares to every entry. The [perturbation theorem](COMMON_QUADRATIC_PERTURBATION.md)
  then gives independent symmetric groups in every simple
  type, even alongside the original inverse problems. For
  [general sums in a weight polytope](COMMON_POLYTOPE.md)
  there is an [exact E8 path test](COMMON_POLYTOPE_E8.md)
  for when volume gives the degree at a regular highest
  vertex. This suggests studying how the proof changes when
  those extra summands are removed. The first test would
  be to understand how two branch images can merge during
  that specialization. It would identify exactly which
  representation symmetries create restrictions on the
  inverse points.
