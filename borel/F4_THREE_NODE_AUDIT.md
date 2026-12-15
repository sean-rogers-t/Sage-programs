# Independent audit of the moving-face argument in F4

## Scope

I checked the [three-node determinant argument](F4_THREE_NODE_DETERMINANT.md)
against the edge exclusions and face-divisibility formula in the
[double-bond](BC_EDGE_GCD_DETERMINANT.md) and
[simply laced](ADE_REGULAR_DETERMINANT.md) proofs. I find no
gap in the new argument under its stated hypotheses. This note
records the conceptual checks, a second exact polynomial computation
and a possible extension that remains unproved. It does not repeat
the separate lower-group or oddness arguments.

## Why the local divisibility comparison is legitimate

Use the letters and heights of the three-node proof. Before applying
face divisibility the two selected inward coordinates are \(x,y\).
Among the transverse variables the lowest degree is one, since the
vertex determinant has no monomial supported on fewer than three
of the four coordinates. The coefficient obtained by differentiating
once in \(u\) and then setting \(u=z=0\) is, up to a nonzero constant
and local units, exactly
\[
                           gK,\qquad
                     K=g^3\det D^2\log g.
\]
For example one can use the \(D_u\) column and the height-annihilating
combination \(b_uD_z-b_zD_u\), as in the proof. The first layer at
\(u\) is just one. The extra factor survives on the face and divides
this coefficient because its complementary factor has positive
transverse order there. String factors are units at the genuine
edge root. Division by \(y\) is legitimate by the nonzero edge
restriction.

On the face \(g\) has a simple moving zero. Write
\(t=\log(x/\zeta)-\xi_0(y)\). The angular vector
\(D_y+(D_y\xi_0)D_x\) kills \(t\).
In this frame the singular part of the **bilinear** log Hessian
has entries \(-1/t^2,0,-D_y^2\xi_0/t\). This is obtained by transforming
its entries after differentiation, without differentiating the frame.
The unit log Hessian contributes \((1+\zeta)y+o(y)\) in the last
entry for \(t\asymp y^{p-1}\), and an off-diagonal \(O(y)\).
Schur elimination therefore gives precisely the curvature root
and null vector estimates in the cited proof. The correction
to the angular vector is \(O(yt^2)\). In particular its log
gradient on \(g\) is \(O(y)\) even when \(p=2\).
This checks the estimates entering the transverse obstruction.

The two face roots are distinct and simple over nonzero general
small \(y\). The selected extra factor near either one has
nonzero \(x\)-derivative even if it selects both. Its continuation
in \(z,u\) must therefore be analytic **separately at each root**.
This observation avoids a possible mistake in applying pole tests
at a multiple root, where poles of separate labeled series might
cancel in a selected product.

At the character root, first omit \(z^qD\) inside the unit.
The two lower rows of the resulting Hessian are proportional
on that root, so the determinant vanishes identically there.
The upper pivot minor is nonzero because \(K\ne0\).
Restoring the term first changes the last Schur complement by
\(q^2b_u^2 z^q D\). In checking this assertion it is essential
that the mixed column of the unperturbed matrix is already
\(O(z,u)\). All changes involving the inverse pivot are later.
The coefficient \(m q c\,y^p\) of the numerator layer follows
by combining the central power change \((P+m q)c\) with
\(1-\zeta^p=-Pc\). This coefficient is nonzero under the hypotheses.

At the curvature root the rank-two complement is nonsingular.
The first perturbation restricted to the kernel has one diagonal
entry \(R=b_u^2 L Z+b_z^2 U\) and mixed entry on \(R=0\)
\[
                  b_u Z\,\big(kL-(d/b_z)L\big).
\]
The square of the log gradient contributes no first-order term
on this kernel. I checked the exceptional primitive cube
coefficient separately. For \(p=2\),
\(x_1=\zeta(1+4(\zeta-1)y/P)+O(y^2)\).
Since \((\zeta+2\zeta^2)(\zeta-1)=3\),
\(L=(-1+12/P)y+O(y^2)\) while \(kL=-y+O(y^2)\).
For \(p>2\) the correction \(12/P\) disappears. In either case
\(b_y/b_z<1\) excludes cancellation, including \(P=12\) when
the linear coefficient of \(L\) vanishes. A nonzero mixed entry
makes the two-by-two determinant on \(R=0\) nonzero regardless of
the other diagonal. Thus both poles used in the proof are genuine.

In fact the same moving-face argument covers the case where both
neighbors are incompatible and \(\zeta\) is nonreal. The coefficient
\(D(x_0,y)\) then already has a nonzero **constant** term from
\(-(1-\zeta^{P+m q})\). The curvature-root argument never used
compatibility of \(q\). The previous path arguments cover that case
independently.

## Edge and sign accounting

An endpoint incompatible with its neighbor has an unbranched
diagram path with nonzero first coefficients and strictly increasing
arrival costs. A compatible endpoint propagates its nonreal root
to the same-length center by the two-node face formula. Omitting
the across-double variable avoids a spurious extra layer at a
primitive cube root. At the center the previous exclusions use
the old central gcd condition only to force incompatibility
across the double bond. If that fails, the new three-node conditions
force incompatibility at the same-length endpoint, precisely the
case just checked.

For a genuine sign root at an endpoint or the short center the
single zero layer leaves invertible restriction of the linear-scale
diagonal at nonzero displacement. Pure degree-two displacements
have phase one and the mixed delayed terms cost more. Thus no
nonzero slopes are available for an adjacent triangular face.
Both short positions cannot have genuine signs simultaneously
since then the global short gcd would be even. This verifies the
reduction to zero short degrees. At the long center with long
endpoint degree zero, the quadratic of the proof cannot supply
two roots of product one. A single root equal to one forces
\(P=8,p=2\). The triangle test from the simply laced proof uses
only the single bond once \(z\) is omitted in face divisibility.
If both long positions have positive degrees they have even labels
in shifted notation and the new long gcd condition forces the
across-double shifted label odd. These are the inputs needed
in the final F4 sign calculation of the double-bond proof.

## Independent exact check

Run the [full Hessian checker](tools/audit_f4_moving_hessian.py)
with SageMath. It uses truncated rings over characteristic-zero
cyclotomic fields, retaining \(y\) through degree 19.
It solves the two **face equations** by Newton iteration.
Then it constructs all sixteen entries of the actual Hessian from
the four-variable Weyl alternants by quotient differentiation.
It does not use the mixed-entry obstruction or the rational gcd
tests of the first verifier.

At each moved root put \(z=\delta,\ u=\delta U\). On the predicted
bad line \(U=-b_u^2 L/b_z^2\) the code checks that the derivative
in \(x\) of the order-one determinant coefficient vanishes to
the tested precision. It computes this derivative by comparing
the order-two coefficients at \(x\) and \(x+\delta\). This works
since the constant coefficient vanishes identically.
Changing \(U\) by one gives a nonzero derivative. On the bad line
the table gives the first detected term at the character and
curvature roots respectively, as exponents of \((\delta,y)\).

| Shifted labels | Center | Character | Curvature |
|---|---:|---:|---:|
| \(2,3,3,2\) | 2 | \((3,4)\) | \((2,2)\) |
| \(2,3,3,2\) | 3 | \((3,4)\) | \((2,4)\) |
| \(2,3,12,2\) | 3 | \((3,4)\) | \((2,4)\) |
| \(3,2,4,3\) | 3 | \((2,6)\) | \((2,4)\) |
| \(2,3,4,2\) | 2 | \((4,2)\) | \((2,2)\) |

The last line checks the both-incompatible observation. Nonzero
truncated coefficients prove actual nonvanishing on those inputs.
Vanishing through a fixed precision alone would not prove a formal
identity. The uniform proof supplies the divisibility failures.

## Conditional next attack, outside the proved range

Suppose \(P,p,mq\) are compatible with the central root
\(\zeta\), but \(mh\) is not. Then the face character and curvature
zeros used here remain together. The pole proof as written stops.

A possible alternative is to analyze the first two **independent**
angular Hessian directions of the implicit character zero at the
edge, setting all of \(y,z,u\) small. A candidate for its first
term is a nonzero multiple of \(z^{q+h}u^h\). Indeed use the
far reflection first, then its neighbor, to put the incompatible
phase into the exponent seen at the center. If this is the unique
first term, its angular Hessian has rank one. A remaining angular
direction \(v\) kills both \((b_y,b_z,b_u)\) and \((0,q+h,h)\).
After pivoting off the first term a possible obstruction for the
other root is the linear divisor
\[
      L_y v_y^2 Y+L_z v_z^2 Z+v_u^2 U
\]
from the regular angular diagonal in the scaled directions.
If the numerator is a sum of nonzero pure powers of degree at
least two and all three linear coefficients are present,
restriction to that plane should immediately test divisibility.

This is a proposed route only. One must derive the next coefficient
**after** pivoting, check that selecting both roots cannot cancel
the first pole, and handle missing diagonal terms. In particular
a naive enumeration using only the multipliers \(y^p,z^q,u^h\)
is unreliable. The longest word on \(z,u\) also affects the
\(z^q\) correction. Putting the central reflection before \(z\)
can introduce a competing \(z\)-power involving the reverse
Cartan entry times \(P\). A proof must handle those terms,
possible ties, the vanishing layer at a primitive cube root and
the sign case separately. No extension beyond the stated theorem
is inferred from this suggestion.
