# Review of the mixed-branch comparison

I checked [the mixed argument](A_STRICT_MIXED.md) against
the [parity theorem](A_STRICT_THREE.md) and the
[paired self-dual comparison](A_STRICT_SELFDUAL_PAIRED.md).
The following are internal checks of the stated, qualified result.

## Height and the dual sign

The proof compares heights in the original vertex chart,
so \(A\) has the meaning in the parity theorem. The two-pair
plane later uses its own pole order.
At \(A_\lambda\ge A_\mu\) the parity proof explicitly permits
any strict marked weight. Its condition is on the competitor
\(\mu\), including for the all-odd product argument.
That representation has its own odd packet degree,
as needed for a real moving competitor. Equal-height vertex
or dual identification cannot identify a self-dual with a
non-self-dual weight. For odd central order of \(\mu\), both
\(\mu,\mu^*\) remain in the parity family, so
\(B_\mu=B_{\mu^*}\) is excluded by their within-family
comparison. This use of inversion also uses equal trace
scalars for duals, which follows by negating all weights
with multiplicities.

## The balanced half-character

Write \(q=q_\mu\equiv2\bmod4\). In the cyclic lattice quotient
of order \(q\), the order-two coset is the class of
\((q/2)\mu\). The vector with entries \(1/2,-1/2\) on
every pair of letters has this class: its double is integral
of sum zero and itself is not integral. A central minus on
\(\mu\) therefore acts by \((-1)^{q/2}=-1\) on this vector.
The minus has order two on the effective torus. Its composition
with \(\pi\) and the separate tail transpositions commute there.

The plane of the marked representation is real also in the
paired case by its specified lift. The group fixes that plane
pointwise on the target. Its action on the formal transverse
parameters can be made by signs in a common eigenbasis since
the target action is linear and the immersed chart is a graph
over a stable complement. The nonconstant plane output and
the independent transverse parameters give a general point
of the branch. Taking a real closure of the coefficient field
before adjoining the transverse variables preserves this rank.
The effective critical set of the non-self-dual competitor
has odd geometric degree, since it has no effective packet
pairing. Choosing an odd invariant field factor is valid for
the full two-group by counting its orbits of factors with
degree. Valuation uniqueness at each successive Laurent
field and the odd local degree give the original real closed
final residue, with trivial action.

Let \(R_j\) be the ratio of the two letters in each pair in
the chosen order, and let \(U\) be the value of the balanced
character. Each \(R_j\) is a unit because one of the group
elements inverts it and preserves the composite valuation,
with the center acting trivially on roots. Then \(U^2=\prod R_j\)
makes \(U\) a unit too. Each tail action multiplies \(U\)
by \(1/R_j\), so those ratios have residue one. The remaining
action multiplies \(U\) by \(-1/(R_1R_2)\), forcing residue
\(-1\) for the product of the two free ratios. This would
make the square of the real residue of \(U\) negative.
The calculation never takes a residue of a nonunit individual
letter. For \(4\mid q\) the central minus acts trivially on
the balanced character, and this specific argument stops.

## Imaginary rescaling

For \(q_\lambda=1\) there is no effective pairing.
Suppose \(B_\lambda\) were stable under multiplication by
\(\mathrm i\). The real marked fold has unbounded outputs,
and an arbitrarily small real immersion patch about each
ordinary marked point is Zariski dense in the irreducible
branch by dimension. One can therefore take \(y\) unbounded
real with \(\mathrm i y\) avoiding every exceptional set in
the generic degree statement. The involution on that finite
critical set is \(s\mapsto1/\bar s\), since self-duality gives
\(F(1/\bar s)=-\overline{F(s)}\) and the derivative rank
is preserved. Odd cardinality forces an actual fixed point.
Every character there has absolute value one, so the finite
weight sum bounds the output uniformly, impossible.

For \(q_\lambda=2\), invariance of a packet could instead
give \(\bar s=z s\), for the effective central minus \(z\).
Then half-characters are purely imaginary and root ratios real.
The compact bound does not apply to such a lift. Conditionally,
if a lift of this kind were also fixed by inversion with
\(\pi\) and by all the ordinary tail transpositions, then the
root ratios alone would give a contradiction. Normalize a
tail letter to one. Inversion with \(\pi\) makes the free
pairs reciprocal, the remaining letters signs, and the tail
transpositions give equal signs in each tail pair. Every pair
ratio is then positive, contrary to a purely imaginary balanced
half-character whose square is their product. This observation
does not exclude twists of the packet or escape of the
nonunit ratios during specialization.

Thus the tests justify the stated exclusions. They leave the
paired self-dual comparison with a larger-height non-self-dual
admissible competitor of central order divisible by four open.
As throughout, the permutation conclusion for the permitted
lists uses the prior alternating and lift theorems and their
hypotheses.
