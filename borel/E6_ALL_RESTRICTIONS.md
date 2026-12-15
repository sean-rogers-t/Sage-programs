# E6 without regularity of the highest weight on lines and levels

Use the complex ordered Cartan and the finite-list notation of
[the E6 classification](E6_ALL_CLASSIFICATION.md). Write \(\Gamma\)
for the entire inverse group, \(\Gamma_0\) for the kernel of all
total shifts, and \(\mathcal R\subset\mathbb C(V)^\times/
\mathbb C(V)^{\times3}\) for the span of the individual classes
\(R_i\) in its norm test. Then \(\mathcal R\) is the dual of
\(\Gamma/\Gamma_0\). These are statements about actual generic
inverse points with the trace normalization. Take any nonempty
list after identifying repeated identical maps.

## General translates and pencils

**Theorem.** For every finite list of nonzero dominant integral
E6 weights the following are the geometric groups on the indicated
target lines, away from their finitely many bad parameters.

| Family \(h=a+sb\) | Group |
|---|---|
| Any prescribed \(b\ne0\), general \(a\) | \(\Gamma\) |
| Any prescribed \(a\ne0\), general \(b\) | \(\Gamma\) |
| \(a=0\), general \(b\) | \(\Gamma_0\) |

General means on a dense Zariski open for the fixed data. On a
general plane through zero the whole group is already visible
since that plane contains a general affine line missing zero.

The [earlier proof for strictly dominant weights](STRICT_LINE_MONODROMY.md)
used a single distinguished Weyl-stable branch per entry and
exclusivity of its odd sign. The following argument uses instead
Weyl stability of the ramification of each **combination** of
signs. This is important on arbitrary walls.

Project the target onto \(V/\mathbb C b\) or onto directions from
\(a\), as appropriate. Over the geometric generic parameter the
group \(N\) on the line is normal in \(\Gamma\) and contains inertia
of each divisor dominating the parameter space. Indeed the valuation
is trivial on the parameter field and on its algebraic closure. Its
inertia fixes that closure. Passing to ordinary general complex
parameters preserves the subgroup up to conjugacy by spreading the
geometrically integral components of the finite étale Galois cover,
as detailed in §1 of the earlier proof.

For a nonempty sign combination use the reduced nonconical
ramification divisor \(D\) of [the sign estimate](E6_ALL_SIGN_DEGREE.md).
It is nonempty and Weyl stable. At least one component is horizontal
in each of the three families.

* If all components fail for the parallel family they are all
  translation invariant along \(b\), by dimension. The whole
  divisor would be invariant under every Weyl translate of that
  direction, hence every translation by irreducibility of \(V\).
* If they all fail for the pencil, each is a cone with vertex
  \(a\). When \(a=0\) this contradicts the definition. Otherwise
  the whole divisor is preserved by homotheties about every
  Weyl translate of \(a\). Composing opposite ratios about two
  distinct centers gives translations along a nonzero direction,
  and Weyl symmetry again gives a contradiction.

Consequently no nontrivial combination of signs vanishes on \(N\).
Its packet projection is a normal subgroup of the product of
symmetric groups and equals that product. Indeed an odd action in
an entry has normal closure projecting onto that symmetric group,
and commutation with the independent ambient permutations gives
its full alternating subgroup supported just there. The independent
signs give the rest. Commute a lift in \(N\) of a transposition
with an ambient pure shift \(e_i-e_k\), taking \(i\) moved and
\(k\) fixed. This gives a shift difference in \(N\), supported in
one entry. Hence \(N\) contains every independent sum-zero module.
For each sign combination the horizontal inertia used above has
**zero total** in every entry. Applying the argument to the normal
subgroup generated just by those inertia groups gives
\(\Gamma_0\subseteq N\) including the pure permutations.

The total columns are constant over each Weyl orbit of hyperplanes,
since the Weyl group acts trivially on the central quotient. In
the first two families some member of each orbit is horizontal,
by spanning of the orbit of the normal. This gives all totals.
In the radial family the product in the effective torus has order
vectors supported on homogeneous hyperplanes, with sum Weyl fixed,
thus zero. Each product is therefore constant along a general ray
and any lift of it has trivial continuation there. These lifts
measure all totals. This proves the table.

## Homogeneous measurements

Let \(f\) be any nonconstant homogeneous polynomial in the ordered
target whose irreducible multiplicities have gcd one. On a general
level \(f(h)=c\) the geometric group contains \(\Gamma_0\). It
equals \(\Gamma\) unless \([f]\in\mathcal R\), in which case it
is the kernel of precisely that one total character.

Indeed over \(D_0=\mathbb C(f)\) the extension \(\mathbb C(V)\)
is regular. Write \(h=sb\) in a projective chart missing no
factor as a divisor. On a nonzero level the equation
\(s^{\deg f}=c/f(b)\) is absolutely irreducible over the level
constants by the gcd condition and the orders of the factors.
Every component dominates the directions by the finite radial
fibers. Each nonempty product of packet signs has horizontal
nonconical inertia by the homogeneous assertion of the sign
estimate, so the same normal subgroup argument applies.
A total character disappears precisely when its cubic field
is a base change from \(D_0\), by regularity. Kummer theory
writes its class as that of a rational function of \(f\).
Every factor \(f-c,\ c\ne0\), is reduced by the Euler identity
and shares no divisor with a homogeneous linear form. Thus its
power must be divisible by three. Only the class of \(f\) itself
can be lost, and that class does disappear after adjoining
the algebraic closure of \(D_0\). Spread the components as for
the line families.

For example a general Killing norm level gives the full group,
since a nondegenerate quadratic in six variables is irreducible
and cannot occur in the linear products modulo cubes. A general
nonzero value of the determinant in the 27 removes one cubic
character precisely when its class is in \(\mathcal R\).
For Weyl-invariant \(f\) the same statements about inverse
points apply on the quotient and Lie bases. Indeed the ordered
restriction supplies the lower bound, and the lost cubic
identity descends since an invariant rational cube has an
invariant cube root over \(\mathbb C\) by the absence of cubic
characters of \(W\). Use the regular semisimple orbit to
pass to the Lie algebra.

These are deductions extending the strict line and level results
using the all-weight signs and classification. They do not imply a
claim for every line meeting the finite étale open, or every level
of a given measurement.
