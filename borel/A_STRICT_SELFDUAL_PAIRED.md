# All strictly dominant self-dual weights of type A

## Statement

The [two-pair theorem](A_STRICT_SELFDUAL.md) extends to
**every strictly dominant self-dual representation of**
\(\mathrm{SL}_n\), \(n\ge5\), including simultaneous lists with
both central characters. On packets the monodromy groups are
independent symmetric groups after repetitions are deleted.
This holds on the ordered Cartan, on the common Weyl quotient,
and on the Lie algebra. Every private nonconical meridian
has zero abelianized lift totals. On actual inverses take the
preimage of the remaining attainable total subgroup, as in
[the simultaneous reduction](REGULAR_LIFT_AND_SIGN.md).
This is a project deduction. It does not compare to a
non-self-dual representation, and does not determine the exact
number of generic ramification points along the branch.

Only even \(n\) needs further work. In centered coordinates a
self-dual weight has either integral entries or all entries in
\(\tfrac12+\mathbb Z\), since the gaps are integral and opposite
entries are negatives. The latter case has central order two.
Continue with the notation, signs, and choice of the marked
weight in the two-pair proof.

## The real obstruction to twisted specialization

For a weight of order two the effective character lattice is
\[
 M=Q\ \cup\
 \{\gamma\in(\tfrac12+\mathbb Z)^n:\sum\gamma_i=0\}.
\]
The root-letter torus has a double cover with lattice \(M\).
Write \(z\) for its nontrivial central translation, acting as
minus on every half-integral character. The additional
identification of inverses on the effective torus is
\(j(t)=z/t\). The two members of a general packet are distinct.
See the [deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md).
We must work with the packet degree.

On the marked plane choose the lift with value one on the
square root of the product of the letters relative to a fixed
tail letter. Indeed that product is one. Equivalently for
paired letters and tail all one, half-integral monomials
evaluate by the **integer** differences of their entries in
each of the two free pairs. Thus the two-pair expansion works
over the real Laurent field with parameter \(\omega\).
The marked lift is fixed under the whole group of §1,
including \(\iota\), inversion followed by \(\pi=(12)(34)\).
This suffices also when testing a competitor of integral
central character.

Suppose the competitor has order two. Start with the real
closure of \(\mathbb R((\omega))\) **before** adjoining the
successive transverse Laurent variables in §2. This change
preserves dominance of the chart and all the Puiseux comparisons.
As in §2, take an invariant odd-degree field factor in the
critical packet algebra with its ordered composite valuation
in the transverse parameters. These orders do not include
\(\omega\). Its final residue is still the same real closed
field, since all residue degrees are odd. All semilinear
involutions preserve composite orders and act trivially on this
residue.

The lift to the effective torus already splits over this field
factor. Otherwise the quadratic extension would have an
involution acting as \(j\), preserving orders. On any
half-integral monomial \(u\) this interchanges \(u\) and
\(-1/u\), so \(u\) is a unit. If the residue extension is
trivial this gives a real square root of \(-1\). Otherwise
it is obtained by adjoining \(i\), with the nontrivial residue
action by conjugation. Indeed invariant residues come from the
base field by averaging a lift. Thus \(\bar u u=-1\), again
impossible.

Choose a lift in the field factor. Each semilinear action on
that lift is its prescribed action, possibly followed by \(j\).
The extra operations define a homomorphism to the group of
order two, since the actions commute with \(j\).

* No tail transposition can have an extra \(j\). Choose a
  character with every entry \(1/2\) except one outside the
  transposition with entry \((1-n)/2\). Its value would
  transform to \(-1/u\), again impossible after taking orders
  and then residues.
* Suppose \(\iota\) has an extra \(j\). Its action is then
  \(z\pi\). In each of the two free pairs and in each tail
  pair the two letters have equal orders, understood via
  their ratio. Use a **single character** \(u\) with entries
  \(+1/2,-1/2\) in that order in every pair. This is a unit.
  For every tail transposition the quotient of its transform
  by \(u\) is the inverse of that tail pair ratio, hence has
  residue one. Now \(\pi u/u\) is the inverse product of the
  two free pair ratios. It has residue \(-1\) by the extra
  central translation. But \(u^2\) is the product of **all**
  pair ratios, so its residue is also \(-1\), impossible.

In particular one must not infer residue equality of two
nonunit letters merely from their being exchanged. Using the
balanced unit in the second step establishes exactly the
residue equality needed.

The actions are untwisted. The order vector thus belongs to
the fixed plane, so the nonconstant slope excludes escape as
in §2. After normalizing by a tail letter the two free pairs
are reciprocal and tail letters are signs constant in each
tail pair. Each pin multiplicity is even. There are two
lifts distinguished by a central sign. The graph is studied
on the effective torus at either lift. Passage to packets is
étale there since the fixed points of \(j\) have constant
coordinates up to finitely many possibilities and the target
varies.

## The change of frequency parity

The marked fold, the curvature identities and the specialization
argument for the repeated divisor are unchanged. At any
competing fixed point retain the sign of the lift as an
overall sign of the potential. The restriction in §3 now has
integer positive frequencies in the numerator and half-integral
ones in the denominator. Each of the two spaces still has
exactly two free rows. To use (11) let the numerator pin factors
have basic factors \(1,x-x^{-1}\) and the denominator pin
factors their original \(x^{1/2}\pm x^{-1/2}\). Since the pin
multiplicities are even the products are identical. Each
numerator pin factor has one power of \(X_x-2\sigma\) for
every pair at \(\sigma\). Their degrees at infinity are
\(\rho_2-1/2,\rho_2+1/2\). Thus one may redistribute the
denominator in the **product** in (11), using \(I-\rho_1\)
with \(\rho_1\) changed by the respective half shifts there.
The two total powers in §3 and the total \(d\) are unchanged.
Each separate angular polynomial after removing its own pin
factor still has the claimed nonnegative degrees with this
adjustment. Formula (8) must always use the **actual**
denominator determinants. The order difference of the two
denominator factors at a pin is still \(\pm1\). That of the
two numerator factors can be its negative. The pole tests of
§§5–6 use the numerator difference for \(C_0\), subtracting
the **square** of the denominator difference. The leading
squared poles agree. At a pin each regular remainder in
these log slopes is \(O(u)\) after removing the simple pole,
by evenness or oddness in \(u\). Thus all the estimates,
including those in the single dominant term case, persist.

There is a simplification of §8. At both signs the minus pin
rows use odd orders through \(m_\sigma-1\), so \(D\) takes
the minus kernel to the plus kernel. It is an isomorphism
since all frequencies are nonzero. In particular in the
only remaining cancellation with common pivots and common
zero order \(h\), one has
\[
                          D g_- = J g_+ .
\]
But the left side has order \(h-1\) at \(y_0\ne\pm1\)
and the right side has order \(h\), impossible.

At equal height the mixed-sign estimate in §3 still uses
absolute values. With uniform tail signs normalize to the
positive tail by projective scaling, keeping the lift sign.
The original orientation requires the same leading sign.
The opposite orientation then needs the other sign, so the
two points are exactly a \(j\)-pair. For cross comparison
the matched values \(a,b\) already force the same central
order, since \(a=2\lambda_1\) is odd exactly for order two.
The angular reconstruction in §9 applies in the original
orientation. The middle character on the centered tail torus
is analytic near the identity and has the same positive
covariance. This proves the joint assertion.

## Independent checks

See the [geometric and algebraic audit](A_STRICT_SELFDUAL_REVIEW.md).
The [Jacobi–Trudi checker](tools/check_a_strict_selfdual.py)
adds 18 half-integral configurations, three with zero restrictions.
It makes 396 more exact log Hessian comparisons. For a negative
free letter one must keep track of the phase of the two stripped
half-integral rows. Their product supplies a sign in the value
comparison and has zero log derivative.
