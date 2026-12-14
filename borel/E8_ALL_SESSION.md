# E8 inverse monodromy research record

**Question for December 13–14, 2026.** For every nonzero integral
dominant highest weight of simply connected complex E8, determine
the geometric permutation group of the solutions of the associated
Springer–Cayley map. Include simultaneous lists on a common
ordered Cartan, the simultaneous Weyl quotient, and the Lie base.
The session runs 05:32–08:32 UTC on December 14, 11:32 pm–2:32 am
in Chicago. Work on E8 stays local.

With roots of square length two, Bourbaki edges
\(13,34,45,56,67,78,24\), let \(d_i\) be the Dynkin labels,
\(n_i=d_i+1\), \(S=\{i:d_i>0\}\).
The weight and root lattices coincide. There is no central packet
or twisted pair in E8. Write \(F_\lambda=c_\lambda^{-1}D\chi_\lambda\)
in log coordinates and \(N_\lambda\) for its generic degree.
The [generalized Cayley construction](https://arxiv.org/abs/math/0109066)
and [explicit torus formula](https://arxiv.org/abs/1701.01538)
supply the maps. The monodromy problem and the following proof
steps are project research.

## Baseline

* [The earlier checks](WALL_E_REVIEW.md) and
  [simple-support sieve](WALL_FACE_SIEVE.md) give the individual
  groups on the eight rays and 22 simple supports, including the open
  chamber. [Oddness](WALL_FOLD_E8_PARITY.md) holds for individual
  weights on every support.
* A support of size at least two is simple if each connected
  component of the inactive diagram is a chain attached by one end
  to one active vertex, with no active vertex used twice. This
  includes the empty inactive diagram. There are 225 other supports
  with 903 marked active vertices. These are called mixed.
* [Earlier joint signs](WALL_E8_JOINT.md) have a restriction.
  At \(\omega_7\) the corner function need not diverge everywhere.
  The all-weight sign assertion cannot be inferred just from that
  sufficient test.

## Initial proof obligations

1. Find a simple prime in the log Hessian determinant for each
   mixed support, controlling the other factors with multiplicities.
2. Bound the width of that prime, including edge roots on the larger
   angular systems. An E7 assumption of a unique free boundary
   vertex fails on \(4567,14567,124567,234568\).
3. Use the width, the local fold comparison and a permutation-group
   argument to obtain alternating containment without a label bound.
4. Separate all joint signs and check the transfer back to group
   solutions. Individual symmetric groups alone do not imply the
   simultaneous product.
5. Audit the deductions and finite certificates separately. Explicitly
   preserve unresolved implications if a step cannot be completed.

## Checkpoint at 06:48 UTC

The [classification](E8_ALL_CLASSIFICATION.md) assembles
the symmetric groups on actual points and simultaneous direct
product. The [prime](E8_ALL_VERTEX.md), [two string tests](E8_ALL_EDGES.md),
[longer path](E8_ALL_PATH.md), [width](E8_ALL_SIEVE.md) and
[orbital argument](E8_ALL_BRANCH.md) close the individual
mixed-support implication. In the [joint proof](E8_ALL_SIGNS.md)
the nonzero-Hessian hypothesis really fails. The examples in
[the moment note](E8_ALL_MOMENTS.md) have quadratic coefficient
zero. The extra restricted operators make the possible leading
harmonics finite-dimensional. The two independent high-odd
tests and the full stationary value at a hyperplane are essential
checks. In particular the would-be cubic reduction in the polar
calculation fails off one slice. The saved proof uses the
full sextic. [The end families](E8_ALL_ENDS.md) are separate.

A [minimum proof](E8_ALL_MINIMUM.md) and an independent
[degree gap](E8_ALL_MINIMUM_REVIEW.md) identify the unique
minimizer. The [highest-root ray](E8_ALL_ROOT_RAY.md) also
has a stronger local conclusion using the [two-block bound](E8_ALL_D7_ZEROS.md).
This does not settle the other 254 supports locally.

The new checkers registered so far passed a separate E8 replay
after a rerun for changed inputs. More review files, final
integration, proof-status and ledger updates remain. Further
work studies powers and isogenies, target changes, and whether
critical sheet uniqueness or a degree rule can be pushed beyond
the group theorem. The E8 work remains local.

## Closing record, 08:27 UTC

The [end-to-end audit](E8_ALL_FINAL_REVIEW.md) and
[guide](E8_ALL_GUIDE.md) now assemble the classification.
There are no outstanding weights in the E8 geometric
group question. This completes the
[five exceptional types](EXCEPTIONAL_ALL_CLASSIFICATION.md)
for irreducibles in the stated sense, with the E6 and E7
qualifications. The result is an internally reviewed
research deduction. No external review or publication
claim is intended.

* The integrated [replay](irreducible-monodromy-verification.json)
  has 430 successful runs, including 61 E8 runs also
  verified with a separate cache initialized empty for
  the new work. The primary, alternate and independent
  width passes each closed all 225 mixed supports. We
  checked the separately developed root, path, branch,
  sign and arithmetic arguments against each other.
* The additional results on [complex scales](E8_ALL_COMPLEX.md),
  [powers](E8_ALL_POWERS.md), [rigidity](E8_ALL_RIGIDITY.md),
  [the 3875](E8_ALL_3875.md), [the second degree](E8_ALL_SECOND.md)
  and [the highest-root degree rule](E8_ALL_D7_LENGTHS.md)
  do not enter the group proof. In the asymptotic rigidity
  argument a bounded complementary degree is used only
  on proper walls. In the open chamber high-degree extra
  factors can map to lines. They contribute no divisorial
  branch in rank eight.
* A larger family admits a different proof. With
  [common perturbations](COMMON_QUADRATIC_PERTURBATION.md)
  the generic groups are independent even of prescribed
  fixed covers. The [review](COMMON_QUADRATIC_REVIEW.md)
  treats general reductive groups. The additional
  [volume test](COMMON_POLYTOPE_E8.md) uses 32 path
  congruences for a regular highest vertex in E8.
  The [alcove argument](COMMON_POLYTOPE_STABILIZERS_REVIEW.md)
  generalizes the degree test to all simple types.
  The final size restriction in its preliminary proof
  disappears by the projective fixed-locus argument
  for necessity and the short monomials in §7 for
  sufficiency. Both were reviewed separately.
* The local single-fold question remains. The next
  precise comparison for mixed supports is a positive
  dimensional exposed face with intervening smaller
  drops and angular rank at most four. See
  [contact](E8_ALL_CONTACT.md), [gap](E8_ALL_CONTACT_GAP.md)
  and [triple zeros](E8_ALL_CONTACT_TRIPLE.md). Neither
  sign independence nor abstract symmetric monodromy
  excludes several critical inverses over that branch.
  For an all-type project a distinct next step is to
  quantify the loss of degree when the stabilizer test
  fails. Its proof locates a compulsory base locus and
  leaves its scheme multiplicity undetermined.

The session used local edits for E8. The preceding E7 work
was pushed before this investigation.

## Final cross-check at 08:30 UTC

The [general-sum corollary](COMMON_POLYTOPE.md), §6,
separates group and degree even at a regular E8 polytope
failing the path tests. One irreducible reduced torus
critical divisor still maps birationally onto its image
closure. The proof needs a nonconical branch to dominate
parameter space, supplied by conical inertia, and positive
dimension for the two-point incidence. It requires no
volume equality. A second reading checked the loss of
properness and possible extra values at infinity.

For the saved versions, the two E8 replay records agreed
on all 61 command lines, input digests, exit codes and
printed output tails. The broader run had 430 successful
commands and 447 verified input hashes. The documentation
pass covered 577 notes. The older program-wide documentation
and release checks also passed. The audit records are linked
in [the final review](E8_ALL_FINAL_REVIEW.md).
