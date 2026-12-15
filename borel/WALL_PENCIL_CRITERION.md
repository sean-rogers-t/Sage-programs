# Joining scalar factors with two returning layers

This is a project deduction for further work. It supplies an
alternative to the [constant determinant test](WALL_FIELD_FOUR.md),
§5, when the scalar multiplicity is large. It has no unverified
root-data hypotheses hidden in the conclusion. Its **application**
to more E7 and E8 supports remains conditional on checking the
hypotheses for actual characters.

Use the [interior argument](WALL_FIELD_INTERIOR.md), §5. Suppose
the path determinant is \(\Phi^m J\), \(m\ge2\), where \(\Phi,J\)
are distinct irreducibles on the original path and \(J\) occurs
once. Suppose as there that the path Hessian has the \(m\)
columns on \(V\) proportional to \(\Phi\), with restricted block
\(\Phi G\). At a chosen coefficient and phase point require

* \(\Phi=0\) smooth in a phase variable, kernel exactly \(V\),
  and \(G\) of corank one there, invertible generically near it,
* regularity of the coefficients and the survival of the path
  polynomial and scalar multiplicities as justified in §5 there
  (in particular keep the extreme invertible term),
* two independently variable transverse amplitudes with first
  layers \(A,B\) restricted to \(V\), at equal weighted order,
  with mixed and higher terms strictly later.

**Criterion.** At the chosen point form the homogeneous polynomial
\[
                 H(z,b,c)=\det(zG+bA+cB).
\]
Suppose it is irreducible of degree \(m\) over \(\mathbb C\).
It suffices, for instance, to check a smooth plane curve of
degree \(m\), by projective intersection. Require also that on
each of \(b=0,c=0\) there is a simple intersection away from
the other line. Then no distinct global factor can restrict to a
positive power of the scalar up to a unit. Hence the path has
a single owner under the hypotheses of the transport argument.

### Power substitutions

For arbitrary positive integers \(s,t\),
\(H(z,B_1^s,B_2^t)\) is irreducible. Indeed on the affine cone
the simple intersections give two divisorial valuations taking
\((b,c)\) to \((1,0),(0,1)\). The generic points used are smooth.
Adjoining an \(s\)-th root of \(b\) to the cone field has degree
\(s\) by the first valuation. This extension is unramified at the
second (a root of a unit in residue characteristic zero), so the
subsequent \(t\)-th root has degree \(t\). The resulting coordinate
algebra embeds into that field because it is free of rank \(st\)
over the integral cone ring. This proves the assertion even on
the axes. Equivalently the two small loops on the smooth curve
around these intersections act by independent generators of
the root covers. This also proves connectedness over the open
cone with both coordinates nonzero.

### Why a separate factor contradicts this test

Use the root cover of §5 there to make both transverse exponents
integral. Pull back entire proposed factors without refactoring.
By Minkowski addition one can remove monomials from the two
factors so each has nonnegative orders in both transverse
variables and survives on the old face. Indeed choose a common
minimizing vertex on that face and translate its two summands
to zero. Let \(s,t\) be the first exponents of the variables.
Give them weights \(1/s,1/t\), and the local phase coordinate
\(\Phi\) weight one. Equivalently substitute
\[
       \Phi=T^d z,\qquad Y_1=T^{d/s}B_1,\qquad Y_2=T^{d/t}B_2
\]
with a common multiple \(d\). All initial coefficients are
polynomials in the three displayed amplitudes, since only the
tangent phase coordinates can need inversion near the point.
The implicit phase change is regular. On splitting off the
invertible complement, the weighted initial of the product
at our point is a nonzero scalar times \(H(z,B_1^s,B_2^t)\).
The cross correction starts in weight two because the old
columns vanish along the scalar. In a neighborhood along
that locus, the same computation shows order at least \(m\),
with equality generically since \(G\) is generically invertible.

Suppose a separate factor restricts to \(\Phi^j\) times a unit,
\(1\le j\le m\). Normalize by Gauss as in the interior argument.
The path leading term survives coefficient specialization up to
a unit, so after substitution the coefficient of \(z^j\) in
weight \(j\) is still nonzero at our point. Generically the other
factor has path multiplicity \(m-j\) by the invertible metric
and complement. Hence their generic orders are at most \(j,m-j\).
Additivity forces equality. All vanishings below these orders
persist at the chosen point by regularity, and neither order
can rise since the product still has weight \(m\). For \(j<m\)
both weighted initials are nonconstant polynomials, impossible
by irreducibility after powering. For \(j=m\) the other initial
is a nonzero constant, yet the product has no \(z^m\) term.
This is again impossible.

### Why this may help in higher multiplicity

Already at \(m=3\) it can work where no constant combination
exists. As a linear algebra control, take
\[
 G=\operatorname{diag}(1,1,0),\quad A=\operatorname{diag}(1,2,1),
 \qquad B=\begin{pmatrix}0&1&1\\1&0&0\\1&0&1\end{pmatrix}.
\]
Expansion gives
\[
 H=(b+c)((z+b)(z+2b)-c^2)-c^2(z+2b).
\]
For the quadratic coefficient in \(z\) to vanish we need \(b=-c\),
leaving linear coefficient \(-c^2\). Thus no nonzero constant
determinant is possible. Both axis intersections have simple
points off the other axis. The polynomial is primitive in \(z\)
by the same substitution, and the discriminant at \(c=1\) is
\(b^4+2b^3+7b^2+10b+5\), of discriminant 16640, hence nonsquare.
This proves irreducibility. A second check is smoothness of the
projective cubic. On \(c=1\) the three partials generate the unit
ideal, and \(c=0\) cuts three distinct points. The
[exact check](tools/check_wall_pencil_criterion.py) implements both.

This example is a test of the implication only. To apply the
criterion one needs the two actual layer matrices on the same
metric locus, together with the earlier path and transport hypotheses.
Two rank-one corrections modulo \(G\) alone cannot achieve it
for arbitrarily large \(m\), since then a power of a common
linear form divides the determinant for \(m>2\). Layers from
a changing inactive Levi are natural candidates for higher rank.
