# Independent audit of oriented E7 escape orders

Work in the notation of [the reflection transfer](E7_ALL_ISOGENIES_PARITY.md)
and [the half-sum family](E7_ALL_ISOGENIES_RHO.md).
All statements below about E7 are project deductions. The
orientation refers to the sign of a valuation, so a packet
whose two members escape oppositely contributes on **one**
orientation. We use the [geometric total formula](E7_ALL_ISOGENIES.md)
on the ordered Cartan.

**Additional cases.** Move the primitive normal \(r\) into
the dominant chamber and let \(J\) be its zero diagram.
Then \(E_F(r)\) is even for \(J=D_4\). It is also even for
\(J=A_3,\ A_3+A_1,\ A_3+A_2\) if
\[
             r\not\equiv\alpha+\delta\pmod{2N},
\]
where \(\alpha,\delta\) are the endpoints of the A3. In
the three-orthogonal-root case already proved in the transfer
note no extra congruence is needed. The additional cases use
the two independent translations in §3 and a further reflection
after restricting to the two A3 endpoints in §4.

## 1. The earlier arrangement formula recovers the order

For \(\lambda=(D-1)\rho\) take the torus of character lattice
\(P\), including for odd \(D\). The product of geometric strings
has a binomial factor for each pair
\((\alpha,\zeta)\) with \(\alpha>0,\ \zeta\in\mu_D-\{1\}\).
Its centered polytope has zero in the interior and all roots
span. Thus [the arrangement theorem](RHO_ESCAPE_AND_DEGREE.md)
applies. At an angular vertex with \(m\) vanishing factors,
height \(h\) and absolute characteristic coefficient \(\mu\),
that theorem gives \(\mu g\) cycles in the specified orientation,
\(g=\gcd(h,m-1)\). The order per cycle is \((m-1)/g\).
The contribution is therefore \(\mu(m-1)\). This verifies the
multiplicity in (1) of the half-sum note, including unramified
escape, independently of the local calculation in that note.
No factor of \(h\), target ramification or two remains.

The angular lattice is \(P\cap r^\perp\), containing the Levi
root lattice with index one precisely on the three rays reducing
to \(b=2\omega_7^\vee\bmod 2N\). Indeed \(Q\) is the kernel
of the pairing with \(b\) modulo two. For \(r\not\equiv b\)
the primitivity of \(r\) lets one make an odd weight with
even \(r\)-pairing exactly perpendicular by subtracting an
even multiple of a weight pairing to one. This proves the
index two on the other four rays. The arrangement count then
agrees with (1) on the actual torus.

To verify the finite arithmetic independently, at \(D=2\)
enumerate torsion points in the six Levi simple-root letters.
A spanning set of vanishing roots contains an independent
six-tuple of index at most
\(\sqrt{2^6/\det C_J}<5\) by the Gram determinant.
Twice a contributing point, written additively, has order
dividing that index. Its own order is even, so orders
\(2,4,6,8\) suffice. The same estimate after extending any
independent subset proves that every subarrangement has the
same rank over \(\mathbb Q\) and \(\mathbb F_5\). It also
bounds each elementary divisor in the Smith calculation in
§4 of the half-sum note by four, giving period dividing 12.

The [checker](tools/check_e7_all_isogenies_parity_review.py)
splits the six letters into two triples and intersects bit
masks of complementary residues to collect vanishing roots.
It groups root **subsets** by Weyl transport and counts
chambers by cancellation in the alternating sum. In a full
rank subset toggle the largest index \(i\) whose root belongs
to the span of the selected roots of larger index, if such
an index exists. Toggling preserves the choice, rank and
opposite sign. Survivors are independent bases, all with
positive sign in rank six. They can be enumerated in
decreasing order, rejecting a partial basis as soon as its
span contains any smaller root. This avoids the original
deletion and restriction computation.

The resulting seven values in diagram order are
\[
       1109654,\quad 50169,\quad 9240,\quad 444,\quad
       1545,\quad 47840,\quad 1887669.
\]
At every even \(D\) inversion pairs the nonbinary angular
points. The binary terms are identical to those for \(D=2\)
and the angular covering index has already been included.
This establishes the same three odd rays for the entire
faithful family. The geometric total is one-dimensional on
a single full double, diagonal on simultaneous full doubles
for this family.

## 2. Parity and reflection transfer

For the leading product argument one must keep the full
multiset of inverses, even when several have identical leading
coefficients. Take a weight \(\mu\) pairing oddly with \(r\)
and nontrivially with every pole order \(v\), possible by
varying it by twice the full lattice. For each packet the
leading term of
\(t^\mu+2(z')^\mu+z^\mu t^{-\mu}\) comes from exactly the
member with negative \(\mu\)-order. The interior square class
is supported on homogeneous hyperplanes by the meridian rule.
On substituting \(h=y/s\), a rational square stays a square
on taking leading coefficients, and each linear form retains
its divisor in \(y\). Pairing the product order with \(\mu\)
therefore gives (2) of the transfer note. In (3), an orbit
product of length \(2d\) for the multiplier \(c\) is
\(c^d x^{2d}\), since the power of \(c\) is \(d(2d-1)\).
The constant factor has no effect on divisor orders. The
order-\(d\) exception must be retained separately. A reflection
fixing \(r\) but exchanging \(v,-v\) forces the corresponding
exponent to be zero, since the orders for opposite vectors are
negatives as integers.

For the perpendicular reflection at \(\gamma\), the projection
to \(\bar N=N/\mathbb Z\gamma\) is essential. The coefficient
action at a generic transverse parameter fixes its fractional
powers. Thus in a quadratic character represented by a product
of homogeneous forms, the transverse factor contributes
nothing and every other form specializes by restriction.
Two nonstable forms with the same restricted wall give
equal projected normals modulo two when interchanged by the
reflection. For the given wall only the stable nontransverse
normal \(r\) survives.

On the inverse side the coefficient calculation is valid
after projection because every transverse order is on the
line of \(\gamma\), by the log residue identity. For escaping
packets use the member of positive order. Combining parameter
negation, reflection and twisted inversion gives angular pairs
\(a,\bar z/a\). The product of the angular limits with
multiplicity is constant, including fixed limits whose squares
equal \(\bar z\). Its square root yields no coefficient
character over the algebraically closed constants. For finite
nonfixed limits, reflection-paired packets have identical
angular lifts and the same member-change flag. The exchange
\(s t_0=z/t_0\) cannot dominate the generic transverse
hyperplane since its locus has dimension at most one. This
is the step requiring the pre-transfer dimension at least
three.

At a fixed limit on a dominant component the tangential
derivative is invertible at a general inverse by separability.
Eliminating those variables leaves an odd normal function.
If it vanished identically there, over general tangential
parameters the original inverse would have a curve in each
fiber. The preimage of the hyperplane has dimension at most
\(n-1\), excluding this. Consequently the fixed-limit
multiplicity is odd. Reading the translation on the remaining
angular limits gives the projected sum for the restricted
maps in (5). One can divide out the common projected normal
only if it is nonzero in \(\bar N/2\bar N\). The condition
is precisely \(r\not\equiv\gamma\bmod 2N\) by primitivity.

## 3. A D4 face with two independent translations

Suppose \(J=2345\), with D4 simples
\[
 a=e_1-e_2,\quad d=e_2-e_3,\quad
 c=e_3-e_4,\quad g=e_3+e_4,
\]
at nodes \(3,4,2,5\), respectively. Take the orthogonal roots
\(a,c,g,h=e_1+e_2=a+2d+c+g\). Each pairs oddly with another
root of \(J\), so the normal \(r\), perpendicular to \(J\),
cannot agree with any of them modulo two. Successive transfers
therefore impose \(t^a=t^c=t^g=t^h=1\). The character lattice
on the span of \(J\) is \(Q_J\) because an odd weight has
half-integral coefficient at node 7. The first three fixed
subgroups are connected, with dominant restrictions by the
invertible derivative at the identity. The final two
components are distinguished by \(t^d=\pm1\).

On the plus component the highest face is a monomial times
the positive dimension of the Levi module. Thus it has no
zero and no escape is possible. On the minus component use
the two Weyl operations
\[
       w_\pm=s_{e_1\pm e_3}s_{e_2-e_4}.
\]
Within each product the roots are orthogonal, both with
\(d\)-coefficient one, so on this component the operation
is translation by the sum of the two coroots evaluated at
\(-1\). The two classes in \(N/2N\) are \(a+c,\ a+g\).
Both translations preserve the minus component, and both
preserve its map pointwise on targets. Indeed the original
four reflections force the output perpendicular to the
entire D4.

The classes are independent. Choose one different from
\(r\bmod 2N\). It translates some character in \(P\cap r^\perp\)
by a minus sign by the same lattice argument as in §1. On
a geometric place of the given orientation that character
has nonzero finite angular limit. Thus this translation
pairs distinct geometric places, preserving the order
magnitude. Here geometric places are read after splitting the
residue extensions over a general point of the wall. The
oriented sum on the minus component is even. This proves
the D4 assertion, including the possibility of a discarded
nondominant component.

## 4. Folding an A3 component

Write the A3 simples in order \(\alpha,\beta,\delta\).
First transfer at the two orthogonal endpoints. Their
pairings with \(\beta\) exclude any congruence obstruction.
On \(t^\alpha=t^\delta=1\) the product
\[
        s_\beta s_{\alpha+\beta+\delta}
\]
acts by \(t\mapsto t\,\gamma((t^\beta)^{-1})\), where
\(\gamma=\alpha+2\beta+\delta\). It is a reflection on
the restricted lattice with primitive reversed direction
\(\gamma\), since \((\gamma,\gamma)=4\) and
\((\gamma,\beta)=2\). Its fixed points additionally satisfy
\(t^\beta=1\). Thus the assumed congruence permits a third
transfer. For the cases outside the three-orthogonal-root
test the original \(J\) omits at least one of \(2,5,7\).
It follows that \(P\cap\operatorname{span}J=Q_J\), so every
subgroup obtained by setting some of these simple letters
equal to one is connected. Each restriction containing the
identity is dominant by the invertible derivative there.

For \(J=A_3\) or \(A_3+A_1\) the remaining highest face is a
monomial times a nonzero dimension and at most one rank-one
string. The latter has simple roots. The singular-face test
then excludes escape.

For \(J=A_3+A_2\), transfer also at one endpoint of the A2,
whose other endpoint still detects odd pairing. We verify that
§5 of the transfer proof still works with the A3 specialized
to the identity in place of the isolated nodes there.

* In the grouped Weyl numerator replace the product of
  rank-one dimensions by the positive dimension of the
  corresponding A3 representation. The two-letter polynomial
  on A2 is unchanged.
* For a path from an initially breaking node to the edge the
  deficit at each path node is the sum of the shifted labels
  so far. Each path node on the A3 is followed by another
  node before reaching the edge. Its shifted label becomes
  the next original positive label when that next reflection
  is applied. No later reflection changes it. This proves
  Levi dominance even through consecutive A3 nodes. Tracing
  the first nonzero residue at the edge back through earlier
  changed neighbors still forces one path as a Bruhat subword.
  Equality of costs forces equality of representatives by
  strict Levi dominance and equality of lengths of the
  transformed weight vectors.
* When two minimizing paths have the same first vertex off
  \(J\), their prefixes through that vertex have the same
  label sum. Nested distinct prefixes cannot do so. Otherwise
  the two prefixes traverse different arms of the A3 before
  reaching the common path. The only incomparable case enters
  its middle from its two endpoints. The lengths are then
  equal, so the Weyl signs agree, the monomial at the remaining
  angular letter agrees, and the positive dimension factors
  reinforce. The checker verifies this directly for all
  three diagrams \(13467,13567,23467\). Different first
  vertices off \(J\) still give the triangular independent
  columns of the transfer proof.

For both this extension and the original single-edge proof,
the inverse Cartan bound has minimum slack two in the 58
edge, start and path-node choices. Thus a first breaking
cost \(\delta_0\), if any, is strictly below the top height.
At a candidate double root the angular displacement has order
at least \(\delta_0\) by its derivative equation. Hence at
that cost the outside log derivatives use just the indicated
minimum columns shifted by the highest-weight coordinates.
They stay independent because pairing with \(r\) gives the
same nonzero constant on each. Otherwise every term has the
double factor and the outside derivatives tend to zero,
which is impossible at a general wall with at least two
outside coordinates. This confirms the boundedness
contradiction for the new three diagrams as well.

## Reproduction

~~~sh
python -B tools/check_e7_all_isogenies_parity_review.py
~~~

The checks verify the finite root, rank, torsion, path and
reflection statements over exact rings. The transfer arguments
are mathematical deductions. These results do not decide
whether an arbitrary faithful irreducible can have an odd
oriented order at a noncentral normal.
