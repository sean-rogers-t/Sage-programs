# Lifting a large packet action without a single isolated exchange

Work over the ordered complex Cartan for a nonzero irreducible highest
weight of a simply connected group of type E6, E7 or E8. Use the
unmodified trace-projection map and its actual generic inverse set.
Write \(p\) for the number of orbits of its rational deck group
\(D\). These orbits are the packets. The [deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md)
gives \(D=1,C_2\) or \(C_3\).

The [facet argument](WALL_E_REVIEW.md) proves the numerical
hypothesis below for every weight under consideration.

**Project deduction.** If \(p\ge7\) and the packet action contains
\(A_p\), all shifts with total zero occur independently of the
permutation. The joint possibilities for permutation and total shift
are the product of their individual images. Thus with the oddness
results ([E6](WALL_FOLD_E6_PARITY.md), [E7](WALL_FOLD_E7_PARITY.md),
[E8](WALL_FOLD_E8_PARITY.md)) the answer on actual points is the
full symmetric group on packets with exactly the allowed total
shifts. This also holds after simultaneous Weyl quotient and over
the Lie algebra. No hypothesis on the number of critical divisors
or on the existence of an isolated packet transposition enters the lift.

Here the totals are the [existing unconditional rules](UNIFORM_MONODROMY_TRANSFER.md).
E8 has singletons. E7 has pairs with zero total, central for a
root-lattice weight and twisted inversion pairs otherwise. E6 has
singletons off the root lattice and central triples on it. The latter
total is the span over \(\mathbb F_3\) of the hyperplane valuation
classes of the product of effective inverses, as in the
[rotation formula](GENERAL_ROTATION_FORMULA.md). Passing to the
two larger bases adds no totals. The statement concerns geometric
monodromy, with no arithmetic extension of the constants.

## The point stabilizer removes the ambiguity

We modify the [large-weight proof](PRIMITIVITY_SUFFICES_E.md).
It uses a meridian lifting a transposition and fixing a sheet to
deduce uniqueness of a coloring. The following elementary observation
removes that size restriction completely.

Assume \(D=C_\ell\). Let \(N\subset\mathbb F_\ell^p\) be the kernel
on packets. If one vector is nonconstant and the packet group is
symmetric, permuting and subtracting gives all differences of unit
vectors. This is also true for an alternating packet group by the
double-transposition and three-cycle argument of the
[alternating lift theorem](ALTERNATING_DECK_LIFTS.md).

Otherwise \(N\) consists of constant vectors. The first part of
that same proof puts every shift vector in constant form after
choosing origins. For clarity the shift difference on two fixed
packets factors through their pointwise stabilizer in the packet
group. Its only possible nontrivial character is sign. Conjugating
to all ordered pairs and adding differences on three fixed packets
excludes even this, since an odd permutation fixing the three exists
in the symmetric case. Transport differences from a reference
ordered pair. They are well-defined by the stabilizer calculation,
and their triangle discrepancies are constant by triple transitivity.
Subtract that constant from every transported difference. The
triangle identities then express the differences by a change of
origins, giving the assertion.

There is consequently a coloring of the inverse points by
\(\mathbb F_\ell\), increased by one by a chosen deck generator,
on which monodromy acts by translations. For **any two** such
colorings their difference is a function \(f\) of the packet.
For each monodromy element \(g\) the quantity
\(f(g i)-f(i)\) is independent of \(i\). This defines a character
of the packet group vanishing on every point stabilizer. The point
stabilizers generate \(A_p\) or \(S_p\), respectively (use three-cycles
or transpositions). Hence \(f\) is constant by transitivity.
In particular the coloring is unique up to adding one common value.
As an independent check, swap any two distinct packet arguments
using an even permutation fixing a third. Its translation of the
difference function must vanish at the third, so the two values agree.

## The contradiction on the fiber over zero

Use Sections 2 and 3 of the [large-weight proof](PRIMITIVITY_SUFFICES_E.md).
Here are the geometric details relevant to removing its cutoff.
Take a Weyl-stable finite étale open of the target. Uniqueness lets
us transport the coloring there modulo one constant. On a small
Weyl-stable ball about zero the local section through the identity
exists by the trace form. Set its color to zero on the good part.
This gives an unambiguous locally constant coloring on all good
sheets there. The Weyl action preserves it since the section is
equivariant, the deck generator commutes with Weyl and transporting
a coloring by Weyl again gives a coloring of the same kind.
It extends to the full inverse image of the ball. Locally in the
smooth torus deleting the inverse image of the bad algebraic set
leaves a connected dense complement in small balls. The two
transformation rules extend with the coloring.

There is a torus point \(t\) and a Weyl element \(w\) with no fixed
Cartan vector such that \(wt\) is the next deck point of \(t\).
For central translation use a Coxeter element and surjectivity of
the isogeny \(w-1\). For the twisted E7 pairing use the D6 torus
and its Weyl operation \(v\) with negative cycles of lengths two
and four. The central involution \(z\) lies in this torus by the
coroot computation in the cited proof. Solve \(v(t)/t=z\) there
and take \(w=-v\). The cycles have neither eigenvalue \(1\) nor
\(-1\) on D6, and \(w\) negates the perpendicular. Thus \(wt=z/t\).
In every case equivariance puts \(t\) over zero. The two coloring
rules at this point contradict one another. This excludes constant
kernel, even when a special point has nontrivial stabilizer.

Finally the total and permutation projections can have no common
nontrivial quotient. In E7 the total is trivial. In E6 the only
possible nontrivial total has order three, impossible as a quotient
of either permutation group. Goursat and the kernel inclusion give
the assertion. This proof addresses individual covers. For lists
one must still check joint permutation signs and common totals.

