# Independent reconstruction of the E8 mixed vertex test

Use the [vertex notation](E8_ALL_VERTEX.md). This is a second
calculation and a geometric audit for all 225 mixed supports,
over \(\mathbb C\) and with no bound on the positive Dynkin
labels. Its most useful simplification is that **one D7 face**
excludes every remaining complementary factor. The
[rank and polyhedron verifier](tools/check_e8_all_vertex_review.py)
imports no code from the path and modular tests. Both computations
use Sage. They share the first-layer and label-independence
arguments, which we also address below.

## 1. Alternative recovery of the angular powers

Generate the 120 positive roots by solving the norm equation
in the highest-root box. Separate the grade-one roots by
their unique active parent. Factor each parent's sum after
stripping its active letter, with constant coefficients one.
For each factor \(f\), let \(H\) consist of the parents
containing that factor. Write \(U=fZ+U'\), with \(U'\) the
sum outside \(H\).

Let \(d\) be eight minus the rank of the union of the
supports of \(f\) and \(U'\) as vectors of exponents. Then
\(d\) independent logarithmic directions annihilate both
polynomials identically. In those directions Hessian columns
of \(U\) modulo \(f\) are multiples of \(Df\). At least
\(d-1\) survive the further linear restriction by \(\lambda\).
This gives the power \(\max(d-2,0)\) directly in the original
letters. The first node is identified by the degree-one
monomial of \(f\). To detect a shared factor take the sum
over its parents and divide by \(f\). Check that its variables
and those of \(U'\) avoid the common chain. The shared power
then follows from the common angular directions in centered
coordinates as in §1 of the vertex proof.

The calculation recovers the same 109 angular and 26 shared
rows. Every shift under inactive reflection is computed from
the actual monomial set by comparing its barycenter before
and after reflection and checking the translated sets agree.
Thus the recovery of the residual action uses no assumed
shift formula.

## 2. Newton reconstruction with a rank oracle

For the hull computation choose active labels \(j+1\) at
Bourbaki node \(j\). A minimum of the full polynomial \(F\)
at a cost \(c\) can be obtained by ordinary basis selection.
Start with the column \(\lambda\). In order of increasing
cost add a first root precisely when it increases rank,
stopping at rank eight. This minimizes the sum of root
costs, since at every threshold it takes the full available
rank. Cauchy–Binet gives positive coefficient for the sum
of the selected exponents. Break ties lexicographically
on exponent vectors, equivalent to an arbitrarily small
generic perturbation. For each divided factor subtract its
own minimizing monomial with multiplicity, breaking ties
the same way. By addition of minimizing faces this gives
a residual vertex.

The computation needs generality of the hull in positive labels.
Independently of its later construction from bases, the value
of a minimum is independent of these labels by
[the path identity](WALL_DET_NEWTON.md). For a dominant cost
each nonzero path coordinate forces the corresponding minimum
path cost, and a terminal path may be omitted because the
highest weight coefficient there is positive. Shifting all
active costs by a large constant and using inactive reflections
therefore covers arbitrary costs on \(F\). The rank oracle
only needs to compute this common hull once per support.

Write \(B_*\) for the residual hull and \(C\) for the cone
of nonnegative combinations of inactive simple coordinates.
Compute \(B_*+C\) by exact rational polyhedra. Begin with
the convex hull of vertices found by coordinate tests plus
\(C\). For each of its defining inequalities, and both sides
of its equations, ask the oracle for a minimizing vertex.
If any violates the condition, add it and repeat. These
normals are nonnegative on the cone. When no violation
remains both inclusions hold, since every inserted vertex
is in \(B_*\). Ties broken as above perturb all zero inactive
costs positively. All inserted points remain vertices.

Compute faces by common tight supporting hyperplanes. A
bounded edge of \(B_*+C\) is an edge of \(B_*\). An unbounded
edge with vertex \(v\) and ray at inactive \(j\) gives the
edge from \(v\) to its shifted \(j\)-reflection unless those
points coincide. Indeed the corresponding exposed face of
\(B_*\) lies on that ray, contains \(v\) and is stable under
the reflection, which reverses the line. Finally reflect
all vertices and used edges under the inactive group. This
exhausts vertices since a generic cost can be moved to the
strict inactive chamber. The resulting counts match the
distance-order construction, with 113,968 vertices and
761,476 edges.

## 3. Cycle equations and a single D7 deletion

Assign an unknown fraction to every edge. In every triangle
all fractions agree by noncollinearity. Collapse the triangle
classes and set the class of a primitive edge to zero.
For each edge outside a spanning tree, impose the eight
scalar equations asserting that the assigned displacements
sum to zero around the resulting cycle. Fraction-free
elimination gives zero free parameters for 185 supports
and one for 40 supports. In the latter cases run through
the finite grid for the free edge class. The denominator
must divide the gcd of all its edge coordinates. Enforce
integrality and the unit interval on all classes and verify
the resulting assignments on every edge. There are 49
nonconstant possibilities.

For every such support set \(x_1=0\). The diagram remaining
is D7, with active set \(S\setminus\{1\}\ne\varnothing\).
The grade-one roots avoiding 1 have rank seven, checked
directly by the verifier. In the bordered determinant the
only first-coordinate entries now come from the highest
weight. Thus the full face is
\[
             \lambda_1^2\det\left(
               \sum_{\substack{\ell(\gamma)=1\\\gamma_1=0}}
                     x^\gamma\gamma'\gamma'{}^t\right),
\]
where \(\lambda_1\) is the positive simple coefficient and
\(\gamma'\) omits the first coordinate. In particular the
face is independent of the labels up to scalar even when
node 1 is active. Its minimum first exponent is zero.
No angular or shared factor vanishes identically there.

After division specialize the other letters to
\((29,31,37,41,43,47,53)\) in order, multiplying just one of
the letters at 2, 3 or 4 by an indeterminate. The checker
uses an adapted basis for the determinant, which multiplies
it only by a nonzero rational constant. Factor over
\(\mathbb Q\) after stripping the smallest power. The full
width survives. In each of the 40 supports a single choice
among these three coordinates excludes every nonconstant
assignment by the subset sum of degrees. This rechecks all
49 exclusions without any finite field. The primitive-edge
argument matters here. It forces a complementary product
over the rationals even though the desired conclusion is
geometric irreducibility.

## 4. The common kernel and the pencil

The [pencil verifier](tools/check_e8_all_vertex_pencil.py) takes
the 112 Euclidean roots \(\pm e_i\pm e_j\) and 128 parity
half-roots in E8, checking the simple basis by its Gram
matrix. It recovers the first two grades directly, including
the cases where the satellite meets another active node.
Mixed grade-two roots contribute the second elementary
polynomial on the common chain. No root uses one parent
twice in grade two. The remaining grade-two roots involving
a parent are exactly a multiple of the defining sum \(T\)
with coefficient independent of the common letters. This
independently checks the norm-minimum argument in the main
proof. The symmetric and Cartan squares give coefficient
\(-3+\delta_i+\delta_j\) in the dominant satellite limit
after division by the square of the common parent mass.
It never vanishes.

The common kernel has dimension \(m-2\) at \(R=0\) by
the exact divisor power. The verifier builds a basis from
the first two columns of the rows \(1,u\) and one other
column at a time. It computes the restricted Hessian of
\(E_2\) explicitly. It checks both the determinant formula
for \(L\) up to the basis factor \((u_1-u_2)^{2m-6}\) and
the reciprocal coefficient identity used in the
[all-size braid argument](E7_ALL_VERTEX_REVIEW.md).

For a different proof of irreducibility restrict to
\[
                  u=(z,1,2,\ldots,m-2,1/((m-2)!\,z)).
\]
The \(m=3\) equation is linear. For \(m=4,6\), at \(z=5\)
the reductions modulo 31 are respectively
\[
       27H^2+18H+15,\qquad
       30H^4+29H^3+29H^2+21H+23.
\]
They are irreducible of the full degrees. This proves
irreducibility over \(\mathbb Q(z)\) by Gauss's lemma and
degree preservation. At \(z=1\) the rational root \(-1\)
has derivative \(1/2\), respectively \(5819/24\). The
primitive plane equation thus has a smooth rational point.
Its geometric components are conjugate and all would contain
that point, so it is geometrically irreducible. A factorization
over the ordered product-one torus would specialize to a
factorization on this line, since one may clear primitive
contents in a Laurent polynomial ring and the total degree
survives. The checker also finds a nonconstant denominator
in the penultimate-to-leading coefficient ratio in all three
sizes, coprime to \(z\) and the numerator of \(T\).

For the passage back to \(J\), the two Schur eliminations
in §4 of the main proof use units at their respective base
points. The mixed term on the kernel vanishes in both
leading matrices. Thus the first correction is exactly
the indicated pencil, and it has full degree in \(h\).
In a factor with initial shared multiplicity \(d\), the
coefficient of \(s^d h^d\) after stripping the old order
can only come from this initial. Later powers of \(s\)
can contribute at most smaller \(h\)-degrees there. This
justifies both order bounds even when several shared copies
go to the same factor. In the complementary product the
only additional possible zeros of that leading coefficient
over the spectator field occur at \(T=0\). The calculated
pole excludes the full pencil being carried by this product.
The noncommon angular factors in supports such as 257 and
357 are spectator units in precisely this calculation.

## 5. Geometric scope of the check

On a strictly positive two-terminal tie the exposed segment
survives projection modulo the active wall direction because
the terminals avoid that direction. Only the distinguished
factor has a nonpoint positive face there after absorption
of the shared sums. Since all projected summand faces can
only grow on moving to the wall, equality for the projected
sum implies equality for each summand. This verifies the
reflection propagation without supposing a preferred
global translate.

At the implicit fold of §5, the two leading kernel entries
are \(-a'_p\) and \((a'_p)^2/a'_q\). The leading derivative
of the critical equation on that kernel is \((a'_p)^2\)
times the second entry minus the first, with the difference
taken before multiplication. In particular it is nonzero.
The complementary factors stay units there by their
monomial initials, and pairing the kernel with the gradient
gives the nonzero radial pairing. This proves a generic
ordinary fold on the source prime. Controlling every other
inverse over its critical image requires additional arguments.

Run from the borel directory.

~~~sh
sage -python tools/check_e8_all_vertex_review.py
sage -python tools/check_e8_all_vertex_pencil.py
~~~
