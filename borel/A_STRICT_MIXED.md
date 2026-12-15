# Mixing the parity and self-dual families

These are project deductions for the trace normalization in
\(\mathrm{SL}_n,\ n\ge5\). Use the same conventions for packets,
\(A\) and the central character order \(q\) as in
[the three-label theorem](A_STRICT_THREE.md). Write \(B_\lambda\)
for the unique nonconical branch over the ordered Cartan.
Call a weight admissible here if all its labels are odd or at
most three of them are odd. The following statement goes beyond
using the two separate simultaneous theorems.

**Theorem.** Take a list of strictly dominant inputs, each
admissible or self-dual. Remove repetitions and identify duals
of even central order. The packet groups are independent full
symmetric groups, and the actual inverse group is determined
by just the deck totals, subject to the following qualification.

The only unproved cross comparisons in this statement are
pairs \((\lambda,\mu)\) **simultaneously** satisfying
\[
\begin{array}{ll}
 \lambda=\lambda^*,\quad \lambda\text{ not admissible},&
                     q_\lambda=2,\\
 \mu\ne\mu^*,\quad \mu\text{ admissible},&
                     4\mid q_\mu,\quad A_\mu>A_\lambda .
\end{array}
\]
The group assertion holds if there are no such pairs.
In particular no restriction on mixing the families remains
when \(4\nmid n\). The stated exception concerns independence,
not the symmetric group of either individual weight.

## Proof

The two within-family comparisons follow from the
[parity theorem](A_STRICT_THREE.md) and
[self-dual theorem](A_STRICT_SELFDUAL_PAIRED.md).
In a cross comparison take \(\lambda\) self-dual outside the
admissible class, and \(\mu\) admissible and not self-dual.
If \(A_\lambda\ge A_\mu\), mark at \(\lambda\).
The higher-height exclusion in the parity proof requires
admissibility of the **competitor only**. At equality of
monomial heights it forces an identification, impossible here.
The odd degree needed for a real competitor comes from \(\mu\).
This proves the height condition.

For all heights, duality gives
\(B_{\mu^*}=-B_\mu\) by inversion of the torus, with the
same trace scalar. The self-dual branch is invariant under
negation. Thus coincidence with \(B_\lambda\) implies
\(B_\mu=B_{\mu^*}\), impossible for odd \(q_\mu\) since
the dual remains admissible.

### The half-integral character

Suppose \(q_\mu\equiv2\bmod 4\). Then \(n\) is even.
Consider the marked two-pair chart for \(\lambda\)
in [the unpaired proof](A_STRICT_SELFDUAL.md), §§1–2,
with the [lift choice](A_STRICT_SELFDUAL_PAIRED.md)
if \(q_\lambda=2\). Use the group generated on the target
by \(-\pi,\ \pi=(12)(34)\), and the disjoint tail
transpositions pairing all \(n-4\) remaining letters.
These commute and preserve the marked sheet.

On the effective torus of \(\mu\), use the ordinary tail
transpositions and \(z\pi\), where the effective central
element \(z\) acts on \(\mu\) by \(-1\). These actions lift
the indicated target actions. The effective lattice
\(Q+\mathbb Z\mu\) contains the half-integral coset, since
the type A quotient is cyclic and \(q_\mu\) is even.
On this coset \(z\) acts by \((-1)^{q_\mu/2}=-1\).
This is the point of the congruence requirement.

If the two branches coincide, over the general point of
this chart there is an odd number of critical points on
the effective torus of \(\mu\), with no inversion pairing.
Work over the real closure of the marked Laurent field
before adjoining the transverse parameters, then adjoin
them successively in a simultaneous eigenbasis.
The odd-degree factor argument of the self-dual proof
gives an invariant odd-degree field factor. Indeed all
nontrivial factor orbits under this two-group have even
size. On the invariant factor the semilinear actions
preserve the composite valuation and act trivially on
its real closed final residue. This does not assume
the absence of escape.

Use the character \(u\) with entries \(1/2,-1/2\) in
order in each of the two free pairs and all tail pairs.
The two letters in any pair have equal order in the
sense that their ratio has order zero, since the ratio
is inverted by the relevant action. Thus \(u\) is a unit,
as its square is the product of all these ratios.
Each tail ratio has residue one by applying the corresponding
transposition to \(u\). Applying \(z\pi\) to it shows the
product of the two free ratios has residue \(-1\).
This gives \(\overline u^2=-1\) in the real residue field.
This contradiction proves the desired separation. It uses
the balanced character argument of the paired proof, with
the **other** representation carrying the central action.

### An imaginary scaling test

Suppose now \(4\mid q_\mu\). The central action on the
effective torus makes \(B_\mu\) invariant under scalar
multiplication by \(\mathrm i\). If \(q_\lambda=1\) this
cannot hold for \(B_\lambda\).

Indeed the real marked fold gives unbounded real points
\(y\) on \(B_\lambda\), avoiding any prescribed proper
algebraic subset. One can take small positive values
in the convergent two-pair chart and perturb in the real
transverse parameters. Each such immersion patch is dense
in the irreducible branch, and (2) of the unpaired proof
gives unboundedness. If the branch were invariant, arrange
that \(\mathrm i y\) has an odd finite set of effective
critical points, by removing the inverse scalar translate
of the exceptional closed subset. By self-duality and
reality of the character, \(s\mapsto1/\overline s\) is
an involution of this set. A fixed point belongs to the
compact real subtorus. Its output is bounded by
\(\sum_\nu m_\lambda(\nu)\|\nu\|/c_\lambda\), a
contradiction. In the paired case a fixed **packet**
could be exchanged internally, and this argument gives
no such bound.

This exhausts the claimed comparisons. The individual odd
meridians, separation and [joint lift theorem](REGULAR_LIFT_AND_SIGN.md)
give the simultaneous result with zero deck totals on
those meridians. No exact generic count of all complex
critical points is inferred.
