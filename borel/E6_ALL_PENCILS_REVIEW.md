# A second pencil argument on ordered E6 lines

The [ambient pencil argument](E6_ALL_PENCILS.md) gives a geometric
bound on the normalized curve of unordered packet subsets over a
general ordered Cartan line. I checked its surface extension,
compatibility over flags, and intersection over infinity. This note
gives an independent verification with a stronger estimate. The
extra tool on the surface is the trace of a canonical form under a
rational map to a rational surface.

**Theorem.** For every nonzero highest weight and every
\(1\le k<p\), the curve \(C\) of unordered \(k\)-subsets of
the \(p\) packets on a general ordered line satisfies
\[
                        \operatorname{gon}(C)\ge46.             \tag{1}
\]
In particular it admits no map of degree at most 22 to a
genus-one curve, by composition with a degree-two function.
This includes a singleton or its complement.
Everything is geometric in characteristic zero. The argument
uses no independence conjecture about critical values.

## 1. Surface and trace

Use the notation \(Z,\widetilde Z,H,S\) of the
[ambient proof](E6_ALL_PENCILS.md), §§1–2. Thus \(Z\) is the
finite normalization of projective six-space in the subset
field, \(\widetilde Z\) is a smooth projective resolution,
\(H\) is pulled back from the target hyperplane, and \(S\)
is the inverse of a general plane on the resolution. It is
smooth and irreducible, with \(H\) big and nef and
\[
 H^2=N=\binom pk\ge918,\qquad K_S-3H\text{ effective}.          \tag{2}
\]
These inputs follow respectively from the [packet minimum](E6_ALL_MINIMUM.md)
and the log-volume and adjunction computation. Explicitly, the
log volume sum \(\sum_{i\in I}1/J_i\) times affine target
volume is regular over the affine target and has at most a log
pole over infinity on the resolution. It is nonzero since the
total trace vanishes, individual summands are nonzero, and the
packet action is symmetric. The sum gives a section of
\(K_{\widetilde Z}+H\), nonzero on a general inverse plane.
Subtracting four hyperplane classes in the adjunction notation
on \(S\) gives (2). Also \(q=\sum_{i\in I}\chi(t_i)\) is a
section of \(H\) in the affine frame and separates a general
fiber. These facts follow from the logarithmic derivative
identity of the character, its nonconstancy on packets and
the standard module of the symmetric group. Thus the three
plane coordinates together with \(q\) give a map to projective
space injective on a dense open of \(S\).

A dominant rational map \(S\dashrightarrow\mathbb P^1\times
\mathbb P^1\) of degree \(a\) produces a **dependence with
all coefficients nonzero** among canonical evaluations at
the \(a\) points of a general fiber. Indeed resolve the map.
The trace of every holomorphic two-form is holomorphic downstairs,
hence zero. At a general divisor of the target, the ratio to
a pulled-back local volume has order at least \(-(e-1)\)
for a prime of index \(e\). After passing to a splitting field
the sum has order strictly greater than minus the target
parameter's order, so the descended integral order is
nonnegative. This justifies regularity of the trace even
for the resolved rational map. On the ordinary étale open
its expression has all coefficients nonzero by the local
inverse Jacobians.

Consequently \(a\ge5\). Indeed for up to four general points
the sections from (2) times cubic polynomials in the four
indicated sections of \(H\) separate every point. Take up to
three hyperplanes through the other points missing the selected
one, and complete to degree three. Here and below a general
fiber avoids any fixed proper exceptional locus on \(S\), and
the points need only be in the indicated good open. They are
not assumed to be independently general.

## 2. From pencils on a curve to one fibration on the plane

Take a line section of the general plane and an arbitrary
base-point-free pencil of degree \(d\le45\) on its smooth
inverse curve \(C\). By the rank-two construction and
Bogomolov instability as in [the ambient proof](E6_ALL_PENCILS.md),
§3, we get a quotient \(\mathcal I_\Xi(D)\) of the dual evaluation
kernel with
\[
       0\le x=H\cdot D<N/2,\qquad x-x^2/N\le x-D^2\le d .
                                                                    \tag{3}
\]
Here \(\Xi\) is a finite subscheme of the surface. The bundle
has Chern classes \(H,d\), with \(H^2>4d\). The destabilizing
line bundle is \(\mathcal O(H-D)\), with
\(H-2D\) in the positive cone. A nonzero constant section of
the rank-two bundle has finite zero set, so cannot factor
through this line bundle of strictly positive \(H\)-degree.
This gives independence in the quotient. The local columns
\((z,-u),(0,1)\) for the curve \(z=0\) and pencil \((1,u)\)
show that the induced rational map restricts to the original
one, after a projective change, since the two sections cannot
both contain \(C\) by \(x<N\).

The function \(x-x^2/N\) is increasing in the range of (3),
and \(48-48^2/918>45\). Thus \(x\le47\). Remove divisorial
base components from the two sections. Their moving class \(D'\)
has \(H\cdot D'\le47\), \((D')^2\ge0\) and the rational pencil
still restricts to the given map. Base points at this stage
are allowed.

For any two such pencils on \(S\), even arising from different
general lines, Hodge index on \(D'_1+D'_2\) gives
\[
               D'_1\cdot D'_2\le \frac{94^2}{2N}<5.            \tag{4}
\]
If their pair were dominant to \(\mathbb P^1\times\mathbb P^1\),
its degree would be at most the intersection on the left by
intersecting general members away from their finite base loci.
This contradicts §1. Fix one pencil, resolve its base points
and take its Stein factor \(\psi:S'\to B\) with connected fibers.
Every other pencil considered here factors rationally through
this same map. Indeed the subfield of functions algebraic over
the first pencil field is exactly the function field of \(B\).
This applies simultaneously to all pencils under (4).

To make the order of choices precise, suppose low pencils
exist on the geometric generic line. Then they exist on
general lines of the geometric generic plane by dominance of
the flag projections and constructibility. Over the algebraically
closed field of this plane one can choose a first such line
and pencil, and fix its resolution and \(\psi\). Now take an
independent general line, allowing a further extension of
the constants. Connected general fibers of this fixed
fibration are geometrically connected and stay so. Applying
(4) over the larger field to the fixed pencil and any new
low pencil therefore puts every new function in that same
Stein field with constants extended.

This second inverse line in the plane avoids the finitely many
centers of the fixed resolution of \(\psi\). On that line the
degree of \(\psi\) is \(b=H\cdot D_*\) for a general connected
fiber \(D_*\). This remains true for the rational extensions
factoring through it, with the additional degree on \(B\)
as a factor. In particular no adjustment for base points
remains on a **general** line, even though a single construction
in (3) might have had base points on the line used to make it.

One has \(b\ge6\). In fact \(K_{S'}-3H\) stays effective on
blowing up. A general \(D_*\) is smooth with self-intersection
zero, so its genus is at least \(1+3b/2\). Its general point
lies in the open where the plane coordinates and \(q\) separate
points. These sections hence give a birational degree-\(b\)
image of this curve. A general plane projection of the image
is birational, giving the upper genus bound
\((b-1)(b-2)/2\) and proving the inequality. The plane
projection can also be justified by counting secants of a
space curve. The incidence of their points has dimension at
most three, so a general center lies on at most finitely many
secants unless it avoids the secant locus entirely. This
argument includes the case of complementary subsets without
using any sign-degree estimate.

For comparison, with \(d\le26\), (3) gives \(x<\sqrt N\)
and thus \(D^2\le0\), \(x\le d\). Then \((D')^2=0\) and
the extensions have no base points. Their intersection is at
most one by \(52^2<3N\). Degree one to a rational surface is
already excluded by the nonzero canonical forms. This checks
the smaller surface threshold in the ambient proof.

## 3. The intrinsic curve and compatibility

Suppose a pencil in the specified range exists on the geometric
generic line. The condition is constructible by bounded-degree
Abel maps and upper semicontinuity of the number of sections.
Inside the function field of the inverse line take the subfield
generated by **all** nonconstant functions of degree at most 45.
Call the corresponding smooth projective curve \(T\).
The degree \(b'\) from the line curve to \(T\) satisfies
\(6\le b\le b'\le45\). Indeed on the plane of §2 all these
functions are the pullbacks from \(B\) of the functions of
degree at most \(\lfloor45/b\rfloor\) there, with the converse
by restriction. This is a statement on general lines of the
plane. The same map on the plane therefore induces the intrinsic
quotient on those lines. Taking a geometric generic line or
extending algebraically closed constants does not change this
construction. Failure of factorization of a pencil of bounded
degree through a given quotient can be tested by unequal values
on a pair in its general fiber. This is constructible in the
bounded parameter scheme of graphs, so if it occurs after an
extension it already occurs over the original algebraically
closed field. Conversely the original field generators are
still of the same degrees after extending constants.

This plane map is unique up to isomorphism of its target.
For another rational map inducing those intrinsic line maps,
compose with each low-degree generator of its target field.
Each composition has moving class of \(H\)-degree at most 45
since a general line misses its base points. By (4) it factors
through \(\psi\). Thus the map itself factors through \(\psi\),
and the subfield of \(K(B)\) is determined by its pullback to
one general line, which is injective.

The genus of \(T\) is at most 36. More generally if a curve
field is generated by functions of degrees at most \(l\), its
genus is at most \((l-1)^2\). One may use finitely many
generators since the extension over the first is finite.
Induct by adjoining one generator at a time. For the last
proper step let \(a\ge2\) be the degree to the previous curve
and \(c\le l\) the degree of the new function. Previous
generators have degrees at most \(l/a\) on that curve.
The resulting birational map into the product of the previous
curve with a projective line gives by adjunction
\[
         g\le a(l/a-1)^2+(a-1)(c-1)\le(l-1)^2,
\]
using \(a\le l\). Here \(l=\lfloor45/b'\rfloor\le7\).
The same argument with 26 in place of 45 gives genus at most
nine as in the ambient proof.

For clarity, the compatibility argument in §§4–5 of
[the ambient proof](E6_ALL_PENCILS.md) applies without assuming
that the maps of the line curve to \(T\) separate *every*
packet label. Over a general point of its base line they take
at least \(N/b'\) distinct values simply by their degree.
In fact this lower bound exceeds \(2g(T)+2\) with room to
spare **for each \(b'\)**. Indeed with \(6\le b'\le45\)
and \(l=\lfloor45/b'\rfloor\),
\[
       b'(2g(T)+2)
          \le b'(2(l-1)^2+2)
          \le 2\cdot45^2/6+4\cdot45<918.
\]
It also exceeds four in genus one and three in genus zero.
The fixed-point bound in genus at least two follows from
Riemann–Hurwitz for the cyclic quotient of any nonidentity
automorphism. A finite-order automorphism of an elliptic curve
fixing a point acts by a root of unity after taking that
point as origin and has at most four fixed points unless it
is the identity. Nontrivial translations have none.

Here is the descent in detail. In each dimension require that
the rational map induce the intrinsic quotient on a geometric
generic inverse line. Work over sufficiently large algebraically
closed extensions in characteristic zero. Existence in each
dimension is only needed after such extension, with uniqueness
up to target isomorphism after any further extension.
For a general projective \(j\)-space, \(3\le j\le6\),
fix a general hyperplane
\(P_0\) and its map. Normalize the target of the map on
a second general hyperplane \(P\) by the unique isomorphism
giving agreement on the inverse of \(P\cap P_0\).
For two such choices \(P,P'\), the comparison over
\(P\cap P'\) is an automorphism by the preceding dimension's
uniqueness. It fixes all values at a general point of the
triple intersection, hence is trivial by the counts just
given. A general point there is an ordinary value of each
map, since after fixing any one of the three hyperplanes
the other two cut a general codimension-two space on it.
More explicitly take independent generic hyperplanes. Any extra
transcendental constants used to choose a map on one of them
can be taken independent from the other two, prior to normalizing
the targets. Such a choice is harmless by uniqueness, and a
target isomorphism does not change indeterminacy or equalities
of values. Thus all restrictions and triple point counts apply
simultaneously, including when the triple intersection is a
single point.

The map on the generic \(P\) normalized by \(P_0\) is unique
even over algebraically closed extensions. It is therefore
defined over the generic hyperplane field after adjoining the
fixed data of \(P_0\). Indeed in an algebraically closed
overfield all automorphisms over this field fix the normalized
map. The fixed field on constants is the original field in
characteristic zero, by conjugacy for algebraic elements and
changing a transcendence basis for transcendental ones.
The same descent applies to rational functions on a geometrically
integral source. For instance a ratio with coefficients over
the overfield is determined by linear equations for its
numerator and denominator in a finite span of monomials.
The solution space is invariant and descends by uniqueness of
reduced row echelon form. One can take a descended solution
with nonzero denominator.

The maps on the two copies of the point-hyperplane
incidence agree on the double
incidence. The generic hyperplanes through a fixed general
point vary in a projective space. Thus this agreement gives
a rational map on the covering of the \(j\)-space itself.
For uniqueness compare any two such maps first on \(P_0\)
and then on \(P\), using dominance of the restriction on
the overlap. The comparison is unaffected by a further
extension. In fact if the joint image of two maps to curves
becomes a graph birational to both targets there, this is
already true over the original algebraically closed constants.
This proves induction from the plane case and gives a map
\(g:Z\dashrightarrow T\) in the full target.

## 4. The even Weyl subgroup fixes the target

Uniqueness makes \(g\) equivariant for a homomorphism
\(W\to\operatorname{Aut}(T)\). Its kernel contains \(W^+\).
Here is a check not requiring simplicity of \(W^+\).
Use the D5 subgroup fixing a minuscule weight. Its elementary
abelian group of even sign changes of rank four is irreducible
under the coordinate permutations, since taking differences
of a nonconstant vector and its swaps gives weight-two vectors.
In genus zero or one it cannot inject into the automorphism
group. For genus zero commuting involutions have rank at
most two by the centralizer of \(z\mapsto-z\). On an elliptic
curve translations of order two have rank at most two and
the origin-fixing group is cyclic.

In higher genus the Hurwitz bound \(84(g(T)-1)<51840\)
implies a nontrivial kernel. It must meet D5 nontrivially.
Indeed the Weyl action on 27 minuscule weights is faithful
and primitive. Their span gives faithfulness, and the other
orbits of the D5 stabilizer have sizes 10 and 16, forbidding
any proper block by divisibility, as in
[the spectral calculation](E6_ALL_SPECTRAL.md), §2.
A nontrivial normal subgroup acts transitively, so if
disjoint from D5 it acts regularly, of order 27. An element
of order five in D5 acting on that subgroup by conjugation
has fixed subgroup of size dividing 27 and congruent to 27
modulo five. This forces all 27 elements fixed. Centralizing
a regular group and fixing one letter forces the identity,
a contradiction.

A nontrivial normal subgroup of D5 meets the even sign changes,
since otherwise it would centralize them and their centralizer
in D5 is just that sign subgroup. Thus in all genera every
even sign change is killed. In particular the product of two
orthogonal root reflections is killed. All ordered orthogonal
root pairs are conjugate. First match the first roots by
Weyl transitivity, then use the A5 stabilizer on the
perpendicular roots.
The graph of nonadjacent simple nodes in E6 is connected,
so all simple reflections have the same image. This proves
the assertion.

## 5. Two counts of an orbit at infinity

Consider the normalized graph of \(g\) over \(Z\). It has
a morphism to \(T\), also denoted by \(g\), with
\[
                        H^5 g^*(t)=b'                           \tag{5}
\]
for every point of \(T\). Indeed the degree on a general
line computes this intersection. Such a line avoids the
images of the indeterminacy locus and the singular locus of
the finite normalization, both of codimension at least two.
The even Weyl action lifts to the graph and acts trivially
on \(T\).

Every prime divisor \(E\) of \(Z\) over the target hyperplane
at infinity \(H_\infty\) has a strict transform on the graph.
A rational map from a normal variety to a proper curve is
defined at the generic point of every prime divisor. It
follows that its strict transform is still generically finite
and dominant over \(H_\infty\). There are two possibilities
for any orbit of these prime divisors under \(W^+\).

* If an orbit is vertical over \(T\), all its primes lie in
  one and the same fiber. Each appears in \(g^*(t)\) with
  multiplicity at least one. Thus (5) bounds below \(b'\)
  by the **sum of their residue degrees over \(H_\infty\)**.
* If an orbit is horizontal over \(T\), intersect the
  pullback of \(H_\infty\) with a general \(g^*(t)\) and
  then with \(H^4\). Each prime contributes at least its
  multiplicity in the pullback of \(H_\infty\). Its general
  fiber meets the open on which the projection to
  \(H_\infty\) is quasi-finite, so at least one
  four-dimensional component has four-dimensional image.
  All remaining intersections are nonnegative by nefness.
  These lower bounds **add over all horizontal orbits**.

One cannot add different vertical fibers in this calculation.
Using the graph also avoids any assumption on the behavior
of a chosen resolution under the Weyl group.

## 6. Choosing a full-order pole on a prescribed orbit

Choose a place in the splitting field over the generic point
of \(H_\infty\), and let \(s\) be a uniformizer there.
Write \(h=s^{-e}h_*+\cdots\) for the ordered target and
let \(v_i\) be the torus order vector of the \(i\)-th inverse,
in the dual of the effective lattice. Use colors \(c_i=-v_i/e\)
as real linear forms, in the common frame in which the
forward map is \(D\chi\). Every \(c_i\) is nonzero since
an inverse with all characters units gives a bounded target.
From \(d\chi(t_i)=h\cdot d\log t_i\) the coefficient of
\(s^{-e}\) in \(q_I\) is
\[
                          \sum_{i\in I} c_i(h_*).                \tag{6}
\]
Thus every nonzero color sum supplies a prime on \(Z\) above
\(H_\infty\) by restricting this place to the corresponding
embedding of the subset field. Its section \(q\) restricts
to the pullback of that linear form. To see independence
of coordinates divide (6) by the leading coefficient of any
nonvanishing target coordinate. Since the direction is
generic, the linear form is determined uniquely. In particular
the prime orbit is at least as large as the orbit of the
**vector** of the form, by Weyl invariance of \(q\).
Choosing a nonzero sum before restricting the valuation is
important, since just having a pole of unspecified order
need not imply a nonzero coefficient at order \(-e\).

The multiset of singleton colors is \(W\)-stable. Indeed applying
\(W\) carries one prolongation of the valuation at infinity
to another. These are conjugate in the Galois splitting field,
which only permutes the packet labels. Thus the sum of all
colors vanishes and we may replace \(k\) by \(p-k\).
Every nonzero vector has \(W^+\)-orbit size at least 27,
with equality only on the minuscule rays. Outside the 27
minuscule lines the size is at least 72. Indeed after
dominant conjugation the stabilizer is a proper standard
parabolic. The two largest deletion orders are 1920 and 720.
For proper subdiagrams of D5 the largest order is 192.
A nontrivial parabolic contains an odd reflection, so the
orbit size stays the same on restriction to \(W^+\). The
trivial stabilizer gives an even orbit of size 25920.

These facts already check the bound 27 of the ambient proof.
Some \(k\)-subset has nonzero color sum by single exchanges,
and either count of §5 suffices for that bound.

For the stronger estimate use the facets of the highest
weight polytope. For deletion \(j\) meeting the active-label
condition of [the face bound](E6_ALL_MINIMUM.md), §2, the
color \(\omega_j/a_j\) occurs, \(a_j=(\lambda,\omega_j)\).
In fact the toric facet valuation has this normalized vector.
Its leading angular map is dominant by positive covariance.
Hence this is a divisorial valuation over the generic infinity
hyperplane, and the corresponding prime has residue degree
equal to the angular degree on the actual facet lattice.
Equivalently this follows by taking the transverse parameter
and unit angular letters in [the growth review](E6_ALL_GROWTH_REVIEW.md),
§2. The restriction to the target has index equal to the
primitive height. Prolonging to a splitting field and using
conjugacy gives the indicated singleton color among those
of our fixed place.

If \(\lambda\ne d\omega_2\), deletion 2 is active, giving
72 distinct colors of equal length. With \(k\le p/2\)
choose \(k-1\) other letters disjoint from these 72, possible
since \(p\ge918\). Adding the reserved colors in turn gives
a translate of those 72 points on a sphere. It cannot lie
in 27 lines through zero, since each line meets the sphere
in at most two points. One sum therefore has orbit at least
72. Either count in §5 applies.

For \(\lambda=d\omega_2\), deletions 1 and 6 give the
54 colors \(\pm W\omega_1/d\). If \(2\le k\le p/2\)
reserve these letters and choose \(k-1\) others with nonzero
sum \(u\). Otherwise all \((k-1)\)-sums outside the reserved
letters would vanish, impossible by exchanges. Suppose the
54 translated points all belong to the 27 minuscule lines.
If the sphere passes through zero, each line supplies at
most one further point, giving at most 28 distinct points.
Otherwise every line supplies two points, whose sum is twice
the orthogonal projection of the center \(u\) to that line.
The sum of the 27 orthogonal projectors is \(27/6\) times
the identity by irreducibility and trace. The total of the
54 points would be \(9u\), whereas it equals \(54u\).
This again gives an orbit of size at least 72.

It remains to handle singletons and complements for
\(d\omega_2\). The two indicated orbits each consist of at
least 27 primes and are disjoint by their opposite colors.
Each toric prime has residue degree at least two. For \(d\ge2\)
use the active-end \(A_2\) chain \(2,4\) and the angular
restriction bound of [the growth review](E6_ALL_GROWTH_REVIEW.md),
§§3–4. For \(d=1\) restrict to \(2,3,4,5\) of type D4.
Its single active end can be sent by a diagram permutation
to the vector node. In the vector letters the character is
\(\sum_{i=1}^4(x_i+x_i^{-1})\). The stationary sign choices
with nonzero sum are the ten tuples of signs excluding the
six balanced tuples. They have invertible log Hessian of
the logarithm by the diagonal second derivatives. Modulo
simultaneous sign, these give five distinct regular inverse
points on the root torus, in the same angular fiber up to
the common affine frame change. This proves the required
residue lower bound. Complementation is an isomorphism of
covers, so the same primes suffice for \(p-1\).

If one orbit is vertical, (5) gives \(b'\ge54\). If both
are horizontal, together they give \(b'\ge54\). All cases
contradict \(b'\le45\), proving (1).

## 7. Scope and checks

The [exact checker](tools/check_e6_all_pencils_review.py)
uses only the Python standard library. Run it from the borel
directory.

~~~sh
python -B tools/check_e6_all_pencils_review.py
~~~

It reconstructs the Weyl group and the even subgroup from
the simple reflections. It checks the maximal parabolic
orders, the minuscule and root orbits, the projector sum,
the D5 sign module, the D4 angular signs, and the numerical
inequalities at both pencil cutoffs. The surface extension,
canonical trace, descent and boundary arguments above are
the geometric proof. Its standard inputs include the
Bogomolov instability theorem cited in the ambient proof,
Hodge index, adjunction, Stein factorization and Hurwitz.
The argument is a project deduction without a priority claim.

For a possible further improvement, the first numerical
obstacle in this method is (4). The sizes 918 and 1080
make the product of two pencils particularly restrictive.
One could try to replace the four-coordinate cubic test in
§1 by sections using individual weight monomials. That would
require checking extension of the resulting two-forms at
escaping places and separating the larger configurations of
points. No such improvement is used here.
