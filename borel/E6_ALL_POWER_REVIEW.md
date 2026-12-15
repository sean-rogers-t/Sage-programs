# Escape, genus and the arithmetic endpoint for E6 power covers

This is an independent check of [the power example and cubic
specialization](E6_ALL_POWER_EXAMPLE.md). It also computes the
escape cycle lengths and packet genus for \(2\omega_1\). Section 4
gives an arithmetic criterion for double covers in arbitrary degree.
It treats the genus-five case of that example and the genus-seven
case arising from the other binary characters.

Use squared root length two and E6 edges \(13,34,45,56,24\).
Work over \(\mathbb C\) through §3. For the simply connected group
use the irreducible representation of highest weight \(2\omega_1\),
the full torus of weight lattice \(P\) and cocharacter lattice \(Q\),
and the ordered Cartan target. The effective torus here is the full
torus since \(2\omega_1\) generates \(P/Q\). Use the original trace
normalization. We compute in the linearly equivalent target
coordinates \(D\chi\), the logarithmic gradient of the character.

## 1. Exhaustion of directions and angular points

Every proper face can be moved to one cut out by a dominant
functional. Its vertices are the orbit of the highest weight under
the simple reflections where that functional vanishes. Its character
is obtained using the same simple lowerings. Only the component
containing node 1 can be active. If it branches, it contains
\(1,3,4,2,5\), and properness excludes 6. This is exactly the facet
of outward normal \(\nu=3\omega_6\), primitive in \(Q\). The other
possibilities are a point or a chain with 1 at an end. For a chain
the face is a simplex and the face character in vertex letters of
the 27 is
\[
                         h_2(X)=\frac{(\sum X_i)^2+\sum X_i^2}{2}.
\]
Its simultaneous ordinary derivatives would require every \(X_i\)
to be \(-\sum X_i\), impossible at a torus point. The vertex
letters are linearly independent as weights because the simplex
has nonzero supporting height. Thus a vanishing full face gradient
would force those derivatives to vanish.

For any place with bounded target and nonzero torus orders, take
the negative order vector as outward normal. The leading gradient
must vanish on angular units. Pairing with the normal also gives
the vanishing of the face function, since its height is positive.
This excludes every orientation except the orbit of \(-\nu\)
for the **order** vector up to positive multiples. In particular
the opposite of each candidate ray is excluded. The two minuscule
orbits have opposite nonzero classes in \(P/Q\) before scaling.

The lattice \(P\cap\nu^\perp\) is the retained \(D_5\) root
lattice. Indeed the pairing with \(\nu\) modulo three has kernel
\(Q\), and within \(Q\) the sixth simple coordinate must vanish.
Use vector letters \(z_i\) on the finite cover with character
lattice \(\mathbb Z^5\). The angular torus divides out simultaneous
negation of the five letters. Put
\[
 x_i=z_i+z_i^{-1},\quad b_i=z_i-z_i^{-1},\quad V=\sum_i x_i,\quad
 F=\tfrac12(V^2+\textstyle\sum_i x_i^2)-6 .
\]
The face character up to a monomial is the traceless symmetric
vector square \(F\). Its angular log derivatives are
\(b_i(V+x_i)\). With \(l\) free indices \(z_i\ne\pm1\) and excess
\(k\) of positive over negative pins, the equations are
\[
               V=2k/(l+1),\qquad k^2=(l-2)(l+1).
\]
Only \(l=3,\ k=\pm2\) is possible. For \(l=2\) the three pins
cannot balance. Choose the common sign so the two pins are \(+1\).
Each free letter is one of the two primitive cube roots. This gives
\(10\cdot8=80\) points on the actual angular torus. The angular
Hessian \(H_F\) has blocks \(6I_2\) and
\[
           D(I_3+\mathbf 1\mathbf 1^t)D,\qquad
                      D=\operatorname{diag}(b_i)_{i\ {\rm free}},
\]
with zero cross block, hence is invertible.

## 2. The first surviving term and all escaping inertia cycles

For this calculation split off the radial cocharacter \(-\nu\)
orthogonally to the retained roots, working on a local lift to the
spin torus for the angular coordinates. In this product write
\(s\) for the radial parameter. This finite cover of the torus is
locally étale also along the open facet. Indeed a downstairs radial
character of order one pulls back to \(s\) times an angular unit,
and the angular isogeny is étale. Thus we may choose one local
lift at each of the 80 points. All coefficients below use this
choice of radial coordinate.

Write \(\sigma\) for the half-spin character occurring in the 27.
The graded character of the 27 is \(s^{-2}V+s\sigma+s^4\).
Using the symmetric square and subtracting the dual 27 gives
\[
 \chi=s^{-4}S,\qquad
 S=F+s^3 G+s^6 H+s^9\sigma+s^{12},\qquad
 G=V\sigma-\sigma^*,\qquad
 H=\tfrac12\big(\sigma(z)^2+\sigma(z^2)\big).
\]
Here \(\sigma(z^2)\) uses the square of the chosen lift.
The [checker](tools/check_e6_all_power_review.py) constructs
\(\chi\) independently by Demazure operators and checks the
symmetric-square identity and the relevant Taylor coefficients.

At the chosen pins \(V=1\), and \(\sigma-\sigma^*\) vanishes to
order at least two by its product formula in the five differences
\(z_i^{1/2}-z_i^{-1/2}\). The sum of the two spin characters is
the analogous product of sums. Hence
\[
 G=0,\qquad \sigma=\pm2,\qquad \sigma(z^2)=-2,\qquad H=1,\qquad
 g:=D_zG=\sigma D_zV .
\]
In particular the first correction vanishes, while its derivative
matters. In log coordinates centered at the angular point the
solution of \(D_z S=s^4\beta\) for bounded angular target \(\beta\)
has displacement
\[
        -s^3H_F^{-1}g+O(s^4),\qquad
        g^t H_F^{-1}g=4\mathbf1^t(I_3+\mathbf1\mathbf1^t)^{-1}
                                      \mathbf1=3.
\]
It follows that on the solution
\[
                   S=s^6(1-3/2)+O(s^7).
\]
Taking the radial derivative at fixed angles gives
\[
             s^{-4}(s\partial_s S-4S)=-s^2+O(s^3).
\]
Indeed the extra term in the total log derivative of \(S\) along
the solution has order at least \(4+3=7\). These expansions work
also for an angular target varying analytically with the radial
output. The sign here uses \(-\nu\) for the target component.

Consequently over a general point of each of the 27 hyperplanes
there are exactly **80 escaping cycles of length two**. The branch
parameter \(s\) has order one, so the integral norm column is
\[
              n_{w(\omega_6^\perp)}=-80\cdot 3w\omega_6 .
\]
Geometric angular points already account for residue degrees.
The [norm formula](GENERAL_ROTATION_FORMULA.md) introduces no
extra factor of two. This calculation counts the escaping part
of inertia and leaves open any interior contribution on that wall.

## 3. Degree and genus of the effective inverse on a general line

Use normalized volumes, multiplying Euclidean volume in lattice
units by the factorial of the dimension. There are two types of
facets. Write \(m\) for their orbit size, \(h\) for the primitive
height, \(v\) for their normalized five-volume and \(c\) for
the number of singular torus zeros on each facet.

| Deleted node | Type | \(m\) | \(h\) | \(v\) | \(c\) |
|---|---|---:|---:|---:|---:|
| 2 | \(A_5\) | 72 | 2 | 96 | 0 |
| 6 | \(D_5\) | 27 | 4 | 512 | 80 |

At node 2 the angular root lattice has index three in the full
angular lattice, since \(\omega_2\in Q\) takes all integral values
already on \(Q\). The simplex for the defining representation is
unimodular in that root lattice. Doubling gives \(3\cdot2^5=96\).
At node 6 the doubled crosspolytope has volume \(2^5\cdot2^5\)
in \(\mathbb Z^5\), divided by two in the root lattice. The orbit
sizes follow from the respective parabolic stabilizers. The total
six-volume by pyramids from zero is \(\sum mhv=69120\).

At a Morse zero the angular equations have one solution over the
radial disk. The local intersection with a general prescribed
radial output has length four after clearing the pole, by §2.
There are no other boundary lengths by §1. Thus the
[isolated-facet formula](ISOLATED_FACET_POLAR_FORMULA.md) gives
\[
          p=\sum mh(v-c)=60480 .
\]
This is the effective degree, also the actual degree before the
auxiliary power cover.

To identify all cycles at infinity, projectivize each face
gradient in the angular torus. Its degree is \(v-c\). Indeed the
six sections are equivalent to the face polynomial and its five
log derivatives by the nonzero height. They have no common zeros
on lower orbits by §1. Each Morse point contributes one to the
intersection of five general linear combinations by invertibility
of the angular Hessian. Elsewhere the projective map is dominant,
since the full face log Hessian is positive definite at the
identity and the radial derivative is along the output direction.
A general direction thus has \(v-c\) simple angular inverses,
all away from lower orbits by dimension. This uses the usual
top self-intersection of the polytope bundle on the projective
toric variety of the facet.

At each such inverse the projective direction gives five local
parameters on the boundary. The inverse of the output scale is
a unit times \(s^h\), with \(s\) primitive. Thus each yields one
\(h\)-cycle. Their lengths sum to the whole degree \(p\), excluding
any other places at infinity over a general direction. Write \(I\)
for the number of points above infinity and \(D\) for the number
of finite escaping points on the smooth completed packet curve.
Then
\[
                    I=18576,\qquad D=27\cdot80=2160 .
\]

For precision about the genus, take the normalization of the
projective target in the torus field and cut it by a general
line as in [the logarithmic argument](ORDERED_LOG_RAMIFICATION.md).
Let \(C_0\) be that smooth connected line section with pullback
hyperplane bundle \(L\). The invariant log volume of the torus
restricts as an ambient bundle section of
\(\omega_{C_0}\otimes L^{-5}\) by adjunction. Its orders are
as follows.

* Over infinity the angles vary étale in the direction and the
  radial parameter is primitive, giving a simple pole at each
  of the \(I\) points.
* At an escape point use \((s,\beta)\) as local parameters. This
  smooth angular graph is finite locally over the target by the
  order-two radial output, hence gives the normalized germ. The
  angular differential at fixed \(s\) has determinant a unit
  times \(s^{4\cdot5}\) by \(D_z S=s^4\beta\). Together with
  \(ds/s\) the volume therefore has order 19.
* Elsewhere the order is zero. In fact over a finite target
  divisor at which all torus characters are units the center
  on the torus dominates the divisor. The center has codimension
  one and its discrete valuation ring is already the given one.
  The invariant volume is a unit there. General cuts avoid
  codimension-two exceptions.

It follows that
\[
  2g(C_0)-2-5p=19D-I,\qquad
  \boxed{g(C_0)=162433}.
\]
The full ramification degree is \(445824\), of which \(p-I=41904\)
lies over infinity. The finite contribution is \(403920\),
including \(2160\) from the escaping cycles. These figures count
ramification with multiplicity, without inferring the number of
reduced branch components.

## 4. An exact arithmetic criterion for a double cover

Let \(E\) be a number field, \(d\ge2\), and
\(x:C\longrightarrow\mathbb P^1_E\) a double cover with \(C\)
smooth, projective, geometrically integral of genus \(g\ge2d-1\).
Call a closed point relevant if
\[
                [E(p):E]=d,\qquad E(p)=E(x(p)).
\]
Then there are infinitely many relevant points **if and only if**
\(g=2d-1\) and the following data exist **over \(E\)**.

* There is a smooth geometrically integral genus-one curve \(Y\)
  with \(Y(E)\) infinite and a double cover
  \(u:Y\to\mathbb P^1_E\).
* There is a degree-\(d\) rational function \(f\) on the \(x\)-line
  such that \(C\), with its given \(x\), is the normalization of
  the pullback \(u=f(x)\).

In particular the \(4d\) branch points at equality must be a union
of four distinct unramified fibers of a degree-\(d\) rational
function, even after passing to the algebraic closure. This
geometric obstruction alone suffices in §5.

### Necessity and descent

Suppose infinitely many such points exist. Their Galois orbits
give \(E\)-rational effective divisors of degree \(d\), with
distinct base values in each divisor. Any fixed finite set of
base values meets only finitely many orbits, since a single
point determines its orbit. Discard the branch values and infinity,
choosing infinity off the branch set over \(E\).

Each divisor is the unique effective divisor in its class, even
geometrically. A nonconstant function with poles under it cannot
come from \(x\), since it would require a full fiber. Otherwise
the two maps generate the function field, as \(x\) has prime
degree two. Their image in the product of the two projective
lines is birational to \(C\), with arithmetic genus at most
\(d-1\), a contradiction.

Translate \(\operatorname{Pic}^d C\) to the Jacobian by one
of these rational classes. Apply Mordell–Lang for abelian
varieties over number fields, as in
[the earlier arithmetic audit](GENERAL_LIE_LINE_AUDIT.md).
A positive-dimensional geometric component \(Y\) of the Zariski
closure of the classes is an abelian translate in \(W_d(C)\).
It carries a dense set of the original classes, even after
removing intersections with the other components. Hence \(Y\)
is Galois stable and descends to \(E\). It has infinitely many
\(E\)-points. Translating by one identifies it over \(E\) with
an abelian subvariety.

On a dense open of \(Y\) the unique divisors vary rationally over
\(E\). Indeed the locus with more than one effective representative
is closed by semicontinuity, and the image of the bad divisors
under the Abel map is closed by properness. On the remaining
open the unique geometric generic representative is defined
over \(E(Y)\) by Galois invariance and characteristic zero.
There is no fixed geometric base value by the orbit observation.
Two general members have disjoint base supports. To see this,
fix one good member and avoid its finitely many base values in
the other, then use the closed incidence for a common value.

Write \(y^2=F(x)\), with \(\deg F=2g+2\), and use the canonical
basis \(x^j dx/y\), \(0\le j<g\). Choose a nonzero \(E\)-vector
\(c\) in the translation-invariant tangent space of \(Y\)
inside the tangent space of the Jacobian. Differentiating the
Abel map gives, at every general member with base values \(x_i\),
\[
       c=\sum_{i=1}^d a_i r(x_i),\qquad
                  r(t)=(1,t,\ldots,t^{g-1})^t .
\]
If \(g\ge2d\), two disjoint tuples give independent combined
columns by Vandermonde, a contradiction. This proves finiteness
in the strict range. If \(g=2d-1\), the combined \(2d\) columns
have just one relation, with **all** coefficients nonzero.
Thus every \(a_i\) is nonzero.

The base polynomial \(q(X)=\prod_i(X-x_i)\), in ascending
coefficient order, lies in the kernel of
\[
       M=(c_{j+k})_{0\le j\le d-2,\ 0\le k\le d}.
\]
This matrix has rank \(d-1\). It factors as the Vandermonde
matrix with rows \(0,\ldots,d-2\), times
\(\operatorname{diag}(a_i)\), times the transpose of the
Vandermonde matrix with rows \(0,\ldots,d\). The first factor
has full row rank and the last maps onto \(d\)-space.
Consequently the polynomials vary in an **\(E\)-rational pencil**.
The map \(Y\dashrightarrow\mathbb P(\ker M)\) is generically
finite since a base tuple has at most \(2^d\) lifts, each
determining a class. It is nonconstant and \(Y\) is therefore
a genus-one curve. This map extends to a morphism \(u\) over
\(E\). The pencil has no base point, since no base value is
fixed. In an \(E\)-basis \(q_0,q_1\) of its binary forms the
member containing \(x\) has coordinate
\([-q_1(x):q_0(x)]\). This defines the required degree-\(d\)
function \(f\) over \(E\).

Over a general parameter of the pencil, differentiate each
local branch of the family with respect to that parameter.
For a choice of lifts \(y_i\) the Abel differential is
\[
                    \sum_i \frac{x_i'(u)}{y_i}r(x_i).
\]
It lies in the fixed tangent line of \(Y\) and every coefficient
is nonzero, since the general fiber of \(f\) is unramified.
The vectors \(r(x_i)\) are independent. Thus two choices can
differ only by simultaneous negation of the \(y_i\). The degree
of \(u\) is at most two, hence two by the genus of \(Y\).

The incidence of a member of the family with one point of its
divisor is defined over \(E\). Over a suitable dense open it
identifies with the fiber product via \((Y,p)\mapsto(Y,x(p))\),
since the \(d\) base values are distinct. For a general \(x\)
the two members over \(f(x)\) choose opposite lifts of that
value, so the projection of this incidence to \(C\) is also
generically one-to-one. Equivalently these are isomorphisms
of the corresponding finite étale covers on an open, as checked
on geometric fibers. This proves the asserted normalization
over \(E\), including its possible quadratic twist.

The four branch values of \(u\) contribute at most \(4d\)
branch points after pullback, since only preimages with odd
local degree contribute. As \(2g+2=4d\), each of the four
fibers must consist of \(d\) distinct points.

### Sufficiency

Take \(Y,u,f\) as stated. For all but finitely many rational
points of \(Y\), the corresponding degree-\(d\) fiber on \(C\)
is reduced and each closed point \(p\) in it has
\(E(p)=E(x(p))\), by the fiber product description over an
open. Only finitely many of these fibers contain a point of
smaller degree. For degrees \(2\le e<d\) this follows from
the strict case just proved with \(e\) in place of \(d\),
and for degree one from Faltings's theorem for curves.
Every remaining fiber is a single closed point of degree \(d\).
This proves the criterion.

## 5. Both binary orbits on the power cover

The orbit of \(\omega_6\) spans \(P\), since the differences
contain every root and its class generates \(P/Q\). Thus the
integral norm columns generate \(240P\subset Q\). For the auxiliary
32nd-power map on the torus their image is exactly
\(B=16Q/32Q\), since \(3P\subset Q\) has odd index.
By [the isogeny theorem](E6_ALL_ISOGENIES.md) this is the full
group of total translations. Its nonzero binary characters
have the form \(16v\mapsto(f,v)\bmod2\), for \(f\in P/2P\)
nonzero. They must be tested on \(B\) itself. Every binary
character of \(Q/32Q\) restricts trivially to \(B\).

The following finite calculation gives the complete support
distribution. In Dynkin coordinates take \(A=3C_{\rm E6}^{-1}\).
For each \(f\in\{0,1\}^6\) keep those \(w\omega_6\) with
\(f^t A(w\omega_6)\) odd. The checker constructs the orbits
by simple reflections and obtains

| Representative \(f\) | Number of characters | Branch points | Genus | Degree tested in §4 |
|---|---:|---:|---:|---:|
| \(\omega_2\) | 36 | 12 | 5 | 3 |
| \(\omega_6\) | 27 | 16 | 7 | 4 |

Both families are single Weyl orbits. On a general ordered line
the finite intersections are simple and distinct, and there
is no branch at infinity by even parity. These characters of
the attained totals give double covers of the line. No assertion
of quartic specialization for the full inverse group is needed.

Here is an exact open-set test for the geometric obstruction in
§4. Use the line \(a+tb\) in fundamental coordinates with
\[
          a=(1,3,7,17,41,97),\qquad b=(11,5,31,13,29,47).
\]
The 27 linear equations from the normal orbit all have distinct
finite roots on this line. For each row keep its indicated subset
of \(4d\) roots. For each partition into four blocks of size \(d\)
multiply the corresponding linear forms within each block.
The four polynomials would have to span a space of dimension two
if these were fibers of a rational function. The test of that
condition uses integer minors. It fails for every one of the
\(15400\) partitions for \(d=3\) and \(2627625\) partitions for
\(d=4\). In particular the required exclusions hold on a nonempty
Zariski open by finiteness of the tests. Weyl transport and
intersection of finitely many opens give the simultaneous result.
This witness tests branch configurations only.

Thus on a general ordered line over a number field, each of the
36 double covers of genus five has only finitely many cubic points
with the same residue field as their images. Each of the other
27 has the analogous finiteness for quartic points. The strict
case gives finiteness in all smaller degrees as well. This applies
over any fixed finite extension, including a field containing
the cyclotomic constants of the chosen cover. Section 4 is
independent of the E6 permutation results. Its external arithmetic
inputs are Mordell–Lang and Faltings's finiteness for curves.
These are internal deductions with no priority claim.

## Reproduction

~~~sh
python -B tools/check_e6_all_power_review.py
~~~

The [standard-library checker](tools/check_e6_all_power_review.py)
examines all 63 dominant normal supports, evaluates the full
character layers at the 80 angular zeros in
\(\mathbb Z[\zeta_6]\), and performs the two binary orbit and
pencil tests. The genus calculation uses the geometric local
orders proved above. The script verifies the resulting arithmetic.
