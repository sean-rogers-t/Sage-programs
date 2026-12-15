# Rank three, including every wall of the dominant chamber

## The question

For a simple simply connected complex group \(G\) take the actual [trace-projection map](https://arxiv.org/abs/math/0109066) of a nontrivial irreducible representation with Dynkin labels \((a,b,c)\). For a general regular semisimple target, how can continuation permute the inverse points? On choosing a Cartan marking the [weight formula](https://arxiv.org/abs/1701.01538) gives the torus logarithmic gradient up to the invertible trace factor. Forgetting this marking gives the simultaneous quotient and actual Lie answer. All the groups below are geometric. They describe the generic finite covers, including continuation around omitted values. They make no assertion that special fibers always have the generic size.

**Result.** There is now an individual answer and a [simultaneous answer](RANK_THREE_JOINT_MONODROMY.md) for every highest weight. Everything below about these permutation groups is an internal deduction. The linked proofs, restrictions and independent checks are part of the result.

## Reading the answer

Let \(m\) be the number of **effective** inverses, obtained by dividing out the representation kernel \(C\). There are \(|C|m\) actual inverses. Compute \(m\) and the torus finiteness test from the highest weight by the [SL4 formula](A3_REGULAR_DEGREES.md) or the [signed formula](BC3_REGULAR_DEGREES.md). In Sage the evaluators take unshifted nonnegative labels. Examples from this directory are

~~~sh
sage -python tools/audit_a3_regular.py 1 1 1
sage -python tools/audit_bc3_regular.py B 1 0 1
sage -python tools/audit_bc3_regular.py C 0 3 0
~~~

There are three **independent vector exceptions**. These are \((0,1,0)\) in A, via the six-dimensional orthogonal representation, and \((1,0,0)\) in B and C. The marked effective action is regular \(C_2^3\) on eight points. In A and B the Spin lift adds a fourth independent bit. Forgetting the marking adds coordinate permutations and, on the Spin lift, the appropriate Weyl changes of that fourth bit. See the [vector formulas](VECTOR_AND_SHORT_ROOT_MONODROMY.md). The defining representation of \(\mathrm{SL}_4\) is in the main theorem below.

For **all remaining weights** there is one nonconical interior branch surface in ordered coordinates. Over its general point the effective inverses have one ordinary fold, or exactly two when the table indicates pairing. Additional affine nonproper walls are possible. Pairing means that \(z/t\), for \(z\) the effective central minus sign, is a deck involution. Let \(p=m\) if unpaired and \(p=m/2\) if paired.

| Type | \(|C|\) | Effective inverses paired exactly when | Extra effective action on forgetting the marking |
|---|---:|---|---|
| \(A_3\) | \(\gcd(4,a+2b+3c)\) | \(a=c\), \(b\) odd | none |
| \(B_3\) | 1 for \(c\) odd, 2 otherwise | \(c\) odd | odd total flips allowed if paired |
| \(C_3\) | 1 for \(a+c\) odd, 2 otherwise | \(a+c\) odd | none |

On effective inverses the ordered group is \(S_p\) in the unpaired case. If paired, permute the \(p\) pairs arbitrarily and make any **even total** number of internal flips. Add the last column for the unmarked and Lie answers.

On actual inverses of either signed group there are always \(p\) pairs. When the representation is ineffective, the pair operation is central translation. The rule is always arbitrary pair permutations with even total flips, subject to the one unmarked enlargement in the table. For A use the [full SL4 statement](SL4_ALL_IRREDUCIBLES.md). It gives every permutation of the \(p\) deck orbits with all shift choices of allowed total. One additional translation bit can occur even on the ordered base. The effective pairing total remains zero. Intermediate central forms follow by projection. The [partition theorem](UNIFORM_MONODROMY_TRANSFER.md) gives all invariant partitions, including on the vector models.

For example in \(B_3\) the spin representation has six actual inverses. There are 24 marked permutations and 48 unmarked ones. In \(C_3\), the third multiple of the middle fundamental weight has 1020 actual inverses. They form 510 central pairs, with all pair permutations and all even flips on either base. The degree loss in the latter finite example is real.

## Why the result covers the walls

The support cases below exhaust every nonzero triple. Strictly dominant weights have a different vertex chart from many of the other rows. Simply setting a label to zero in a strict-weight fold proof can invalidate both its determinant and its separation argument.

| Positive labels | \(A_3\) | \(B_3,C_3\) |
|---|---|---|
| 123 | [regular](A3_REGULAR_MONODROMY.md) | [regular](RANK_THREE_REGULAR_MONODROMY.md) |
| 12 | [adjacent](A3_ADJACENT_MONODROMY.md) | [first two](BC3_ADJACENT_FIRST.md) and [first-edge obstruction](BC3_FIRST_EDGE.md) |
| 23 | dual of 12 | [last two](BC3_ADJACENT_LAST.md) |
| 13 | [two ends](A3_TWO_END_MONODROMY.md) | [two ends](BC3_TWO_END_MONODROMY.md) |
| 1 | [ordinary symmetric powers](A_SYMMETRIC_POWER_MONODROMY.md) | [signed symmetric tensors](SIGNED_ALL_SYMMETRIC_POWERS.md) |
| 2 | signed symmetric tensors by \(A_3=D_3\) | [middle multiples](BC3_MIDDLE_NODE.md) |
| 3 | dual of 1 | [last multiples](BC3_LAST_NODE.md) |

Use the vector exceptions above at multiplicity one where indicated. The proofs show that nonconical meridians exchange two deck orbits by a matching. In the determinant approach, the local vertex identifies the relevant determinant component, propagation across edges excludes extra components except the explicitly contracted ones, and a separate normal argument excludes unrelated critical inverses over its branch. Then the [section at zero](CONICAL_INERTIA_THEOREM.md) gives transitivity after discarding conical meridians as generators of the normal subgroup. Its matching lemma gives all shifts of trivial total. Finally use [polar valuations](ISOLATED_FACET_POLAR_FORMULA.md) and [return tests](UNIFORM_MONODROMY_TRANSFER.md) for the missing totals. The spinorial short reflection sign needs no case-specific branch computation.

## Checks and limitations

* The [singular-weight audit](RANK_THREE_SINGULAR_AUDIT.md) explains the failed edge derivative argument, its repair by following a putative factor over a whole facet, and independent checks in the signed cases. In particular one B cubic really does admit an apparent extra graph. The aggregate Newton polytope excludes it.
* The [adjacent tests](tools/audit_bc3_adjacent_last.py) recompute full determinants from weight multiplicities for 26 weights, strip the prescribed divisors, and test full-width irreducible sections and separate simple points modulo 1009. They also verify the delayed and exchanged-edge identities symbolically. In the width test use the Weyl orbit of the direction, whose rank-one squares span all symmetric matrices here, as in the [width lemma](EXCEPTIONAL_GAUSS_WORK.md). These finite tests supplement the proofs for unrestricted integer labels.
* The SL4 and signed degree notes compare independent integer, local and inverse-algebra calculations. There is a second uniform check of the integral B return in this rank from the [binary theorem](B_TENSOR_BINARY_RETURN.md). The binary congruences rule out a negative sign at \(n=3\).
* The simultaneous statement requires comparing *different* folds at the same trace normalization. Its key extra argument orders competitors by the pole of the normal degeneration, including the triple and quadruple angular degenerations where the first Hessian can vanish. When the limiting direction is rational, no stationary edge parameter can supply it. Indeed the string Riccati identity forces a rational stationary parameter, impossible by the monic integer stationary numerator with constant one. See the [joint proof](RANK_THREE_JOINT_MONODROMY.md). Distinct branch surfaces supply individual meridians even in the product. The common ordered A translation bit and unmarked B flip bit are genuine exceptions to complete independence.

No proof for all higher ranks follows from this exhaustion. Higher-dimensional face singularities need different control. None of the project checks constitutes external review.
