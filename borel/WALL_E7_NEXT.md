# A possible next step on the E7 walls

**Provisional.** These are candidate data for a proof on six-node
directions, with no E7 theorem claimed here. The [E6 argument](WALL_FIELD_E6_COMPLETE.md)
suggests using three simultaneous activations and the principal-minor
criterion in [IV §5](WALL_FIELD_FOUR.md). Write **I** for the
[interior proof](WALL_FIELD_INTERIOR.md).

For an E7 direction with only interior node \(p\) inactive, try the
following paths. A two-node row uses the adjacent mirror \(p\),
oriented as listed. A three-node row uses the highest path root.
The first three free coordinates are the proposed activations.

| \(p\) | Path | Free coordinates | Trial numbers at 257 |
|---|---|---|---|
| 3 | 4,5 | 2,6,1,7 | 0,1,158,202,229,507 |
| 4 | 3,4,5 | 1,6,2,7 | 0,1,173,186,218,292,299,651,1290 |
| 5 | 4,5,6 | 2,3,7,1 | 0,1,19,115,178,301,445,459,616 |
| 6 | 5,4 | 2,3,7,1 | 0,2,33,175,184,544 |

The table uses Bourbaki numbering. For the trial convention use the
[primary interior checker](tools/check_wall_field_interior.py).
Generate the path data with zero-based indices internally, drop the
usual mirror coordinate and order the four free coordinates as above.
An exploratory in-memory variant passed the inverse-gradient rank,
scalar line, split and irreducible residual quadratic, simple zero,
cubic and smooth crossing tests on these supports. It treated the
leading contraction as zero (mixed contraction in adjacent rows).
For the last crossing it required nonzero last entry of \(c\), used
that entry to eliminate the last free coordinate and checked all six
proper nonempty principal minors of \(G\) in the resulting basis.
The residual degree is two because the tangent space has dimension
six and there are four persistent scalar copies there. These trial
numbers have no dedicated replay script or independent check yet.

## Why three layers might suffice

The common kernel plane of E6 becomes \(V=\ker c\) of dimension
three. Since only \(p\) is inactive, the coefficient ratios for each
activation depend on the free coordinates only through its own
coordinate. This follows by comparing the two alternating exponents
in the old and new numerators, since path words and \(s_p\) change
exponents only along path or inactive roots. On \(V\), the Hessian
of each new vertex term is therefore a multiple of \(G\) plus a
multiple of that coordinate square. We need the square coefficient
of the **whole weighted layer** to be nonzero for each activation
on the same scalar patch.

If the activation neighbors an active path endpoint and commutes
with \(s_p\), use the exact exponential ratio of IV §2. If it
neighbors \(p\), try the isolated-neighbor first derivative there.
In an adjacent row both returning terms gain a pole. On path
\(3,4,5\) the activation at 2 raises the middle label and should
give a single highest pole as in IV §3. Once all three coefficients
are nonzero together, the projective argument of IV §5 applies
provided all its metric and local lifting hypotheses are met.

## The returning contraction to check

For a longer path try the complementary-slot argument in the E6
note. For an adjacent path \(i,j\), on the mirror put
\(X=\alpha_i,\ Z=\alpha_i+\alpha_j\). At poles 23 and 32 these
are the respective projected omitted lines. The two returning
vertices have the common full projected list with just the mirror
removed. Thus one expects the two complementary blocks and the
zero leading mixed term of the bordered inverse calculation.

More precisely, let \(A,B\) be the two positive correction labels.
The candidate substitutions in I §3 are
\[
 T=(A+B)(Z-X),\qquad V_{13}=A X,\qquad
 V_{12}=(A+B)X-B Z .
\]
Polarizing its first-correction expression then gives
\((2A+B)^2 X(y)Z(y)\) for \(2T(y)\) times the first mixed
coefficient. This would give the nonzero contraction despite
the vanishing leading term. Check the signs, projection and
validity along both tuned loci independently.

The next work is to audit these root identities and the three
simultaneous nonvanishings, replay the finite tests independently
and verify the weighted lifting and transport. Even success on
all four rows would supply only **additional phase directions**.
A six-node affine family can have remaining rational subspaces
requiring uncovered four- or five-node directions. The E6
whole-chamber conclusion does not carry over automatically.

## Alternative when there are too few neighboring activations

This proposal is unverified. It may matter more in E8, where
an A3 path with just the middle position inactive cannot have the
four direct neighbors needed for four independent endpoint layers.
The [two-layer criterion](WALL_PENCIL_CRITERION.md) suggests
looking for higher-rank corrections.

Keep a further active node \(d\) on the starting face, commuting
with the path and with the sole inactive reflection. Let it be
adjacent to a node \(k\) to be activated. With shifted background
labels \(A_i\) and direction labels \(e_i\), put
\[
 t=x^{-A_d\alpha_d}U^{-e_d\alpha_d},\qquad
 t'=x^{-(A_d+A_k)\alpha_d}U^{-(e_d+e_k)\alpha_d}.
\]
The new two-term multipliers on the old path and on the first
layer at \(k\) are \(1-t\) and \(1-t'\) respectively, by pairing
words differing by the commuting reflection on the left. In
the exponential case the extra log Hessian from their ratio is
\[
 \left(\frac{A_d^2t}{(1-t)^2}
     -\frac{(A_d+A_k)^2t'}{(1-t')^2}\right)(d\log x^{\alpha_d})^2 .
\]
Together with the changed gradient square this gives a possible
second direction. One would have to tune the metric while retaining
the kernel and the needed scalar units. To control specialization
of path factors, use that every Minkowski summand of a Cartesian
product is itself a product. Indeed the support function is
additive across the two coordinate blocks, so subadditivity
forces equality for each summand. A quotient exhausting the
original path width can therefore leave only a factor in the
extra variable, whose nonvanishing can be tested on an extreme
path coefficient. This observation alone does not establish
the needed multiplicities or solve the tuning equations.
