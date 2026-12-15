# Polynomial paths in E6, including the arithmetic endpoint

## 1. Result

Use the [joint classification](E6_ALL_CLASSIFICATION.md) for a
finite nonempty list of distinct nonzero dominant integral weights
of the simply connected group of type E6, in Bourbaki numbering.
Use the trace-normalized maps of the irreducible representations.
The actual torus has character lattice \(P\), and the effective
torus for an entry \(\lambda\) has lattice \(M=Q+\mathbb Z\lambda\)
with \(Q\) the root lattice. Its \(p\) effective inverses are the
packets. A packet has three lifts when \(M=Q\) and one otherwise.
Write \(G=\Gamma\) on the ordered Cartan, \(G=\Gamma\times W\) on
the Lie algebra with its Weyl marking.

**Path theorem (project deduction).** For every \(m\ge1\) the
geometric group over a general polynomial path
\[
                       h(s)=a_0+a_1s+\cdots+a_ms^m
\]
is \(G\). In the split number-field setting of
[the arithmetic theorem](E6_ALL_ARITHMETIC.md), take the path over
\(k\). Outside finitely many parameters in the inclusive range
\[
                              [k(s):k]\le 3m
\]
the full predicted group occurs over \(k(s)\). Add the one common
inversion of the triples exactly when triples occur and the actual
parameter field lacks \(\mu_3\). One can simultaneously require the
whole geometric group over \(E(s)\) for any **fixed** finite
extension \(E/k\) containing the forced constants.

More generally take a smooth projective geometrically integral
parameter curve \(Y\) and a prescribed effective divisor \(A\) of
degree \(m>0\) with base-point-free complete linear system. Use a
general vector of functions in \(H^0(Y,\mathcal O_Y(A))\), allowing
arbitrary pole multiplicities. The same conclusions hold, using
the degree and residue field of the point of \(Y\). Take \(Y,A\)
over \(k\) for the arithmetic conclusion. Generality depends on
these data and the list. The finite exceptions can depend on the
chosen path and extension.

**Sharp ramification bound.** Over the complex numbers let \(X\to Y\)
be the smooth complete curve for any proper subgroup \(H<G\) in
the degree-\(n\) coset action \(G/H\). With \(R_{\rm fin}\)
counting ramification away from the prescribed poles,
\[
             R_{\rm all}\ \ge\ R_{\rm fin}\ \ge\ 6mn.           \tag{1}
\]
The second inequality is strict on the Lie algebra. On the ordered
Cartan equality in the second is possible **exactly** for the point
fields in the table, up to conjugacy, when the entry occurs.
Both inequalities are equalities exactly when in addition each
pole multiplicity is divisible by the last column. The cycle
counts are for a single turn at infinity on an ordinary line.

| Weight | Adjoined point | \(n\) | Counts by cycle length | Period |
|---|---|---:|---|---:|
| \(\omega_1,\omega_6\) | Packet = actual | 1080 | \(1^{216}2^{432}\) | 2 |
| \(3\omega_1,3\omega_6\) | Packet | 262440 | \(2^{104976}3^{17496}\) | 6 |
| \(3\omega_1,3\omega_6\) | Actual | 787320 | \(3^{52488}6^{104976}\) | 6 |
| \(2\omega_2\) | Packet | 179712 | \(2^{89856}\) | 2 |
| \(2\omega_2\) | Actual | 539136 | \(6^{89856}\) | 6 |

Thus a strict complete ramification bound at \(6mn\) already
fails on the ordered quadratic path for the 27. The finiteness
proof at equality uses the torus coordinates and Mordell–Lang in
§7. The sharpness here concerns (1). We do not claim optimality
of \(3m\) as an arithmetic range.

## 2. General paths and the line and level checks

Select a common geometric finite étale open for the joint torsor.
The general path crosses each degree-\(e\) hypersurface component
of its complement transversely at \(me\) points, avoiding
codimension-two exceptions. Indeed the leading
coefficient at any pole is general by base-point-freeness. A
polynomial of degree \(e\) therefore has pole divisor \(eA\).
Away from the poles, constants give arbitrary values and one
nonconstant function separates first jets off a finite set in
characteristic zero. General values miss the bad locus at that
finite set. These statements follow simultaneously by incidence
dimension and the finite number of conditions. At each pole
of multiplicity \(a\) the direction is general and inertia is
the \(a\)-th power of the ordinary infinity meridian up to conjugacy.

The geometric group survives. For instance, choose a function
\(u\) of pole divisor \(A\) and a general affine line
\(a_0+u a_1\) avoiding the bad locus at each finite branch value
of \(u\). The full Galois normalization over a general projective
line is connected by Bertini on the projective target normalization.
Successive pullback hyperplanes have image dimension at least two
before each cut, and the general final curve avoids the singular
locus by normality and finiteness. The line splitting field is
disjoint from the Galois closure of \(\mathbb C(Y)/\mathbb C(u)\).
Their intersection can ramify only at infinity, impossible by
Riemann–Hurwitz for a nontrivial connected cover. Thus this vector
of functions already gives all generators. Small perturbations
preserve finitely many generating loops. On the connected Zariski
open of transverse intersections and general leading directions,
the punctures move locally without collisions, so the group is
constant up to conjugacy. One may enlarge the deleted set to a
hypersurface for this argument. This also justifies using the
ambient subgroups and adding their finite inertia indices with
the stated multiplicities.

I found no gap in the geometric steps of the
[line and level restrictions](E6_ALL_RESTRICTIONS.md) or in the
[generic constants argument](E6_ALL_ARITHMETIC.md), §§1–2.
The following details give useful checks on their scope.

* For parallel lines or pencils the target function field is
  purely transcendental of transcendence degree one over the
  function field of the space parametrizing the lines.
  The geometric group on a generic fiber is normal and contains
  horizontal inertia. A vertical divisor is translation invariant
  in the prescribed direction or a cone about the prescribed
  vertex, by dimension. For the pencil at zero one needs the
  nonconical sign component. At a nonzero vertex the homotheties
  at two distinct Weyl translates generate a line of translations,
  and their Weyl translates span. The normal subgroup generated
  by the chosen sign inertias lies in the total kernel since all
  total divisors are homogeneous hyperplanes. Independent signs
  and commutation with permutations supported in one entry and
  shift differences give that entire kernel. General radial lines
  kill every total because the sum of the integral order vectors
  in each entry is Weyl fixed and hence zero.
* For homogeneous \(f\) whose multiplicities have gcd one, choose
  a projective chart whose missing hyperplane divides no factor.
  The resulting orders have gcd one, proving geometric integrality of the
  generic level by the radial binomial equation. Thus any cubic
  class killed by passage to algebraic level constants comes from
  \(\mathbb C(f)\). Its nonzero finite level factors must have
  orders divisible by three by the Euler identity and homogeneous
  support of the total classes. The [sign review](E6_ALL_SIGN_DEGREE_REVIEW.md)
  supplies horizontal nonconical inertia here. For invariant \(f\)
  a total class can be represented by an invariant product of
  linear forms, taking exponents modulo three constant on each
  orbit and transporting oriented equations. An invariant cube has
  invariant cube root since \(W\) has no cubic character. This
  verifies descent of the lost relation.
* Over the split field, a nonzero integral order of the product
  of effective inverses gives a rational hyperplane normal. Its
  stabilizer fixes the vector and cannot reverse the normal.
  Transport equations with a common normalization across entries.
  After division by the cocharacter products the remaining
  constant is Weyl fixed in the adjoint torus. The differences
  \(s_i\alpha_j-\alpha_j=\alpha_i\) on neighboring nodes generate
  \(Q\), so the constant is one. Thus every geometric relation
  holds over the split field with the forced roots of unity.
  With triples, conjugation on the deck translations detects
  exactly the missing cyclotomic inversion. Over the quotient one
  can strip off a pure geometric Weyl element from any arithmetic
  element, leaving the ordered group. The geometrically integral
  generic orbit preserves this calculation over the Lie algebra.

## 3. When does one packet attain the finite bound?

Use an ordered general affine line and put \(m=1\) for now.
Every \(p\ge162\), by the end facets in the
[arithmetic proof](E6_ALL_ARITHMETIC.md), §4. In particular a
single internal node gives at least \(27\cdot3+72\cdot2=225\).
The single ray estimates \(90d\) on the long ends and \(54d\)
at node two only leave the 27, its dual, the adjoint and
\(2\omega_2\), with \(p=1080,1080,918,179712\), respectively.

Let \(Z\) normalize the projective target in the packet field.
Write \(B_\infty\) for reduced infinity there. The invariant
six-form \(\eta\) of the effective torus is a log canonical
section near the general curve \(C\) of the line. Here is the
argument verifying the sharper zero test of
[ordered logarithmic ramification](ORDERED_LOG_RAMIFICATION.md),
§6, for arbitrary E6 labels.

At a finite prime with nonzero torus order, take a character
basis of one radial character and five angular units. The maximal
pole height is positive since zero is interior to the orbit
polytope. The exposed face gradient vanishes on the angular
residues. Pairing with the order vector gives the face polynomial
itself. It is reduced in the angular Laurent ring. Indeed all
edges are Weyl translates of complete multiplicity-one simple
strings, with simple roots also on power covers. A repeated
factor would contribute a point face to every exposed edge. Its
contributions at adjacent vertices would then agree and, by
connectivity and refinement of normal fans under Minkowski sum,
its entire polytope would be a point. A vertex alone never vanishes.
Thus the five angular residues belong to a singular locus of
dimension at most three. In a log frame the matrix of character
differentials has rank at most four modulo the uniformizer.
Its determinant vanishes to order at least two, leaving a zero
of order at least one in the ordinary canonical bundle. Unit
characters give regularity immediately. At infinity there are
at worst logarithmic poles.

A general curve is transverse to the reduced boundary since the
boundary maps generically étale to the infinity hyperplane.
The conormal bundle of the five cuts is \(L^{-1}\) repeated five
times, \(L\) the degree-\(p\) hyperplane pullback. By adjunction,
restricting \(\eta\) as an ambient section gives a nonzero section
of \(\omega_C(B_\infty|_C)\otimes L^{-5}\). Its zero degree is
exactly \(R_{\rm fin}-6p\) by Riemann–Hurwitz.

If this is zero, no prime can carry a log zero since every prime
maps finitely onto a hypersurface met by the general line.
All characters are then units at finite primes. At each infinity
prime the five angular residues are algebraically independent by
the nonzero log determinant. Thus terms of minimal order cannot
cancel after grouping equal exponents. A general linear combination
of the target coordinates sees every nonzero weight, so each
weight monomial has poles bounded by the pullback of infinity.
By normality these monomials and 1 give global sections of the
hyperplane pullback. They have no common base point since their
span contains the target sections \(1,F\), for \(F\) the trace
gradient. Their projective image is the monomial closure of the
torus, by properness and agreement on a dense open. A singular
proper face zero would give a point of that closure with all of
\(1,F\) zero, by scaling along an exposing normal. This is
impossible. In particular equality forces full polytope degree.

Conversely for [the five full-volume entries](E6_FULL_VOLUME.md)
the [toric gradient morphism](FACE_NONDEGENERACY_CLASSIFICATION.md)
is finite to projective space, since the defining sections have
no base points and their bundle is ample. It is the normalization,
and its reduced boundary is the toric boundary. The invariant form
has no log zeros. This proves the equivalence, including the
strict finite inequality for every other weight.

The generic multiplicity at a toric facet is its primitive height
\(h\), the order of the section 1. Its degree over the infinity
hyperplane is its normalized facet volume by restriction of the
polytope bundle. This counts cycles of length \(h\), one per
point of the reduced fiber. For a one-node support only deletions
of other end nodes give facets, since every remaining component
must contain an active node. On the two lattices the heights follow
from the inverse Cartan rows, multiplying the end rows 1 and 6
by three on \(P\). For \(\omega_1\) the retained faces at 2 and
6 are the A5 simplex and the D5 vector cross-polytope. Their
normalized volumes in the corresponding root lattices are 1
and 16. On \(P\) the angular lattice index multiplies these by
3 and 1 respectively, since the normal lattice factor times the
angular index equals three. For \(3\omega_1\) scale the volumes
by \(3^5\) before the lattice adjustment. Use 72 and 27 translates
at 2 and 6. For \(2\omega_2\) all facets have the same height,
so the total degree suffices. This proves the table, with the
same argument on the actual torus for triples. At a pole of order
\(a\) each such cycle contributes \(h-\gcd(h,a)\) to ramification.

## 4. A gain when a subgroup fixes no packet

Use \(D_j=U_j\rtimes A_p\) from the
[coset comparison](E6_ALL_COSET_REVIEW.md), with \(U_j\) the
independent sum-zero shifts in this entry and zero for singletons.
Take any \(D_j\not\subset H\), on either base. Suppose the packet
projection of \(H\) fixes no letter in that entry. For an ambient
element projecting to a **nonidentity** packet permutation with
\(b=p-f\) moved letters, its proportion of moved cosets is at least
\[
           \left(1-\frac3{p-1}\right)\frac bp+\frac2{p-1}.       \tag{2}
\]
Equivalently the allowed fixed proportion is at most
\[
                       \frac{p+(p-4)f}{p(p-1)}.
\]

For an intransitive projection use a preserved subset of size
\(2\le l\le p/2\). The fixed fraction on \(l\)-sets satisfies
the stronger bound
\[
                     F_l\le\frac{p+f(f-2)}{p(p-1)} .           \tag{3}
\]
For \(l=2\) count pairs of fixed letters and two-cycles. For
\(f=0,1\) this is §2 of the coset comparison. Otherwise condition
on one fixed letter being included or excluded. Both remaining
sizes and their complements are at least two when \(l\ge3\).
Induction on \(p\) gives the bound with \(p-1,f-1\), and subtracting
this from (3) has numerator \(2(p-f)(f-2)\) over
\(p(p-1)(p-2)\). This proves (3) for all \(p\ge4\).
Since \(f\le p-2\), it implies (2). The gain is necessary to
distinguish subsets from single letters. There is equality in
(2) on pairs at both a transposition and a fixed-point-free
involution.

For a transitive imprimitive projection use a preserved equal-block
partition. With \(f=0\) use the fixed fraction \(1/(p-1)\) from
§3 of the comparison as an upper bound. For block size at least
three and \(f>0\), the block through a specified fixed letter
must be preserved, and its other letters are uniform. For \(f\ge2\)
use the same induction step of (3). For \(f=1\) the bound
\(1/(p-2)\) on those other letters suffices. With blocks of size
two, \(f=1\) is impossible for a fixed matching. For \(f\ge2\)
expose the edge at a moved letter. Its partner must be its
image, or the image edge must be a prescribed edge in the
remaining matching. Thus the fixed fraction is at most
\[
              \frac1{p-1}+\frac1{p-3}
                   \le \frac{3p-8}{p(p-1)}
\]
in our range, as required.

The primitive projections missing \(A_p\) and linked projections
with the independent shifts present have fixed fraction at most
\(1/(p-1)\) by §§4–5 of the comparison. When the projection
contains \(A_p\) but the shifts are missing there, §5 gives
\(1/3\) for \(b\le p/2\) and \(1/(p-1)\) for \(b>p/2\) as
upper bounds. Both suffice. These arguments allow the independent
\(W\) coordinate throughout.

Average (2) over powers. At each nonidentity packet value at
least half the powers retain the extra term. By §3 and the
[degree 24 sign bound](E6_ALL_SIGN_DEGREE_REVIEW.md), summing
over an ordinary ordered line yields
\[
        \frac{R_{\rm fin}}n
           \ge 6\left(1-\frac3{p-1}\right)+\frac{24}{p-1}
           =6+\frac6{p-1}.                                    \tag{4}
\]
This uses the sign of one entry only and allows simultaneous
action in the others.

## 5. Equality for the ordered cosets

Suppose first \(G=\Gamma\) and work on a general ordered line.
If every \(D_j\subseteq H\), a binary sign combination or a cubic
total character is killed by \(H\). The first has at least 24
distinct ramified values, the second at least 27 because the
oriented normal orbit has at least 27 members and contributes
as a whole. Thus \(R_{\rm fin}/n\ge12\) or at least 18,
respectively.

Otherwise fix \(j\) with \(D_j\not\subseteq H\). By (4) it
remains to treat \(H\) contained in a packet point stabilizer
\(P_j\). The coset action surjects onto that packet set with
equal fibers, so the normalized index at each value is at least
the packet index divided by \(p\). By §3 equality in (1) for
finite ramification requires a full-volume entry and no additional
finite ramification over its packet curve.

We show this last condition forces the coset field to be the packet
field itself or its actual one-point lift. Use the full ambient
torsor over the chosen open in the Cartan. Its map to its quotient
by \(P_j\) gives a \(P_j\)-torsor over the corresponding open
in \(T_M\). The group on the intermediate fiber \(P_j/H\)
factors through \(\pi_1(T_M)\). Indeed the packet map \(F_j\)
is finite on the torus, so every deleted divisor upstairs lies
over an affine divisor met by the general line. At its general
point the upstairs meridian is the lift of a power of a downstairs
meridian, the exponent being the packet cycle length. Equality
of normalized indices means that every cycle above every such
packet cycle has exactly the same length. Hence each upstairs
meridian is trivial on \(P_j/H\). These meridians normally
generate the kernel on passing to the full smooth torus, by
transversality of loops and bounding homotopies to the deleted
strata. Since \(\pi_1(T_M)\) is abelian, the transitive \(P_j\)
action on \(P_j/H\) factors through its abelianization.

That abelianization consists of the global packet signs, the
global totals \(B\), and, for triples, the additional shift
\(\delta\) of the one fixed packet. Indeed the stabilizer still
permutes the other \(p-1\) letters arbitrarily. Its commutators
give their alternating group and all pair differences on them,
by commuting a transposition with a sum-zero vector. The other
entries are unrestricted in permutation and give all their own
sum-zero spaces in the same way. These commutators exhaust
the kernel of the listed characters, which are jointly
surjective by adjustment of the other coordinates.

The extra \(\delta\) is unramified on \(T_M\) by the central
isogeny. No nontrivial global sign combination or total character
restricts to an unramified character there. Otherwise each of
at least 24 or 27 ramified meridians of that global character
would have **no fixed packet**. A fixed packet would put the
meridian into a conjugate of \(P_j\) with exponent one, forcing
trivial character value. Such motion costs at least \(p/2\)
at each value, contradicting \(R_{\rm fin}=6p\). Subtracting
any \(\delta\) component and taking characters of prime order
now leaves just the possible cyclic factor generated dually by
\(\delta\). Its kernel is precisely the actual point stabilizer.
Conversely that cover adds no finite ramification. This proves
all finite equality cases on the ordered line.

## 6. The ordinary Lie algebra and the marking

For \(H<\Gamma\times W\) compare on the same coset set, restricting
the action to \(\Gamma\) on the ordered line. It can split into
several orbits there. The finite index sum cannot decrease on
passing to the Lie line, by §5 of the
[arithmetic proof](E6_ALL_ARITHMETIC.md). Indeed a reduced
irreducible equation downstairs in homogeneous basic invariants
pulls back in both spaces with the same ordinary degree. The Lie
pullback is irreducible and reduced since its factors are invariant
by connectedness and absence of characters and hence descend.
The Kostant section ensures generic submersion. In the Cartan
a component of multiplicity \(e\) has inertia conjugate to the
\(e\)-th power of the downstairs meridian, so its index is
at most the Lie index before even allowing the multiplicity.
At infinity divide the path by its pole growth and diagonalize
near the general regular semisimple leading coefficient. The
marking is locally trivial and the ordered comparison uses the
appropriate power of infinity inertia.

When \(H\) contains \(\Gamma\), the nontrivial Weyl action gives
\(R_{\rm fin}\ge11n\) on the Lie line. Each proper Weyl subgroup
misses a reflection and at least one of each of ten pairs joined
by it in A2 subsystems. Double counting gives motion at least
\(11/36\) at each of the 72 simple reflection values. If \(H\)
contains every \(D_j\) but misses \(\Gamma\), every ordered orbit
has proper stabilizer killing a sign or a total, so §5 suffices.
Otherwise use (4) for any deficient entry with no fixed letter.
An entry with fixed letter gives the comparison with its natural
Lie packet cover, already strict unless it has full volume.

In the full-volume case the Lie meridian \(\tau\) at the reflection
discriminant must act nontrivially on the packets. Suppose it
were trivial. Its square gives trivial ordered inertia, so the
finite torus map is étale over the general point of a root wall.
The action of \(\tau\) on that fiber is the reflection action,
by continuation over a marked transverse double disc and descent
using the reflection at the center. Thus **every** such inverse
would be fixed. For a simple root \(\alpha\) the fixed torus is
\(t^\alpha=1\), connected by primitivity, with coroot pairings
of gcd one by a neighboring root. Finiteness makes each component
of the preimage of the wall dominate it. Generic étaleness makes
the pullback reduced. Consequently the Laurent equation
\(\alpha(F_j(t))\) would be a unit times \(t^\alpha-1\).
But it has more than two monomials already on the highest orbit.
Indeed the sum of squared projections of the orbit onto the
unit normal is its cardinality times \(\|\lambda\|^2/6\) by
Weyl irreducibility. Each term is at most \(\|\lambda\|^2\),
and the orbit has at least 27 members. This contradiction proves
the claim.

Thus in the packet comparison the excess at the reflection
discriminant alone is
\[
           72\,\operatorname{ind}(\tau)
              -36\,\operatorname{ind}(\tau^2)\ \ge\ 36 .
\]
This proves strictness on the Lie line even for the remaining
point projections. All finite sums just proved multiply by \(m\)
on the paths of §2, and the cycle counts of §3 supply the full
equality test. This proves (1).

## 7. A finiteness argument at equality

For a degree-\(n\) map \(f:X\to Y\) of smooth projective
geometrically integral curves over a number field, the strict
condition \(R_{\rm all}>2dn\) gives only finitely many degree-\(d\)
points whose image has the same residue field, by
[Song–Tucker, Proposition 2.3](https://people.math.rochester.edu/faculty/ttucker/Papers.dir/Song2.pdf#page=6).
This follows directly from (2.3.1) there by Riemann–Hurwitz.
The direction of the inequality in their Remark 2.4 is reversed.
A general equality assertion would be false, as illustrated by
[Kadets–Neftin, Remark 4.3](https://arxiv.org/pdf/2606.10584#page=21).

**Endpoint lemma (project deduction).** Let \(D_0\) be an effective
divisor of degree \(2d>0\) on \(Y\) and suppose there is a nonzero
inclusion of line bundles
\[
                     f^*(\omega_Y(D_0))\ \longrightarrow\ \omega_X ,
\]
where the twist is made on \(Y\) before pulling back. Suppose
there is a function \(q\) on \(X\) outside the geometric base
field \(\overline{k}(Y)\), with poles bounded by \(f^*A\) for some
effective \(A\) of degree \(m<d\). These geometric conditions imply
the same finiteness for degree \(d\).

Indeed suppose there were infinitely many such closed points,
viewed as effective degree-\(d\) prime divisors on \(X\).
Pick infinitely many with pairwise distinct image closed points
and avoiding all fixed exceptional sets, including the zeros of
the inclusion and the poles used in the lemma. Each has \(d\)
geometric points with distinct projections. By Faltings's
Mordell–Lang theorem applied to \(W_d(X)\subset\operatorname{Pic}^d(X)\),
we may keep infinitely many with classes on one translate of
an abelian subvariety contained in \(W_d(X)\). Translate the
Picard torsor by a rational divisor class to apply the theorem.
See [Kadets–Vogt, §2](https://arxiv.org/pdf/2208.01067#page=5)
for this use of Mordell–Lang. No assumption on the minimum
density degree is required here.

For any two of the retained divisors \(D,E\), the system
\(|D+E|\) moves. For a positive-dimensional translate the sum
class decomposes into two classes on that translate in infinitely
many ways, each with effective representatives over the algebraic
closure. A single effective divisor has only finitely many such
decompositions. For a point translate \(D,E\) are already distinct
linearly equivalent divisors. By Riemann–Roch, canonical sections
on \(X\) therefore have a nonzero linear dependence among their
evaluations at these \(2d\) points.

Write \(S=f_*(D+E)\), reduced of degree \(2d\). Trivialize the
fibers compatibly with the inclusion. There is a dependence also
on the evaluations of \(H^0(Y,\omega_Y(D_0))\) on \(S\).
The codimension of this evaluation image is \(h^0(S-D_0)\) by
duality. Hence \(S\sim D_0\) and the dependence is unique up to
scaling. Every coefficient is nonzero, since removing any point
makes the corresponding degree negative and gives surjectivity.

Let \(c_y\) be these nonzero coefficients, \(x_y\) the chosen
point over \(y\in S\). Multiply the sections from
\(H^0(Y,\omega_Y(D_0-A))\) after pullback and inclusion by \(q\).
These are again canonical sections on \(X\). Thus the vector
\((q(x_y))_{y\in S}\) annihilates their **base** evaluations
under the nondegenerate pairing weighted by the \(c_y\).
This annihilator has dimension \(h^0(A)\), again by duality,
since \(\deg(D_0-A)>0\) and \(S\sim D_0\).
It contains the evaluations of \(H^0(Y,\mathcal O_Y(A))\) by
multiplication of sections. Those evaluations are injective
since \(\deg S>m\), so they give the entire annihilator.

Fix \(D\) and vary \(E\). The \(d>m\) points of \(f_*D\) already
determine the interpolating function with poles bounded by \(A\).
Thus \(q\) agrees with the pullback of one such function at
infinitely many points, a contradiction. This proves the lemma.
On the polynomial line the unique dependence is just the one on
\(2d\) nodes for polynomials through degree \(2d-2\).

**Application to the torus.** We only need the lemma on a
full-volume packet curve. A rational point over its image on the
actual lift maps to such a point on the packet curve. Set
\(d=3m\) and \(D_0=6A\) with \(A\) the pole divisor of §1.
Write \(J\) for the log Jacobian determinant of the gradient
with respect to a torus character basis. Its zero divisor off
the poles on the packet curve is the finite ramification divisor.
Indeed a general path meets the branch transversely where the
finite map has local form
\((z_1,\ldots,z_6)\mapsto(z_1^e,z_2,\ldots,z_6)\).
One obtains this form at general smooth points of each ramification
prime by using the five parameters from its étale restriction
to the branch and absorbing a unit in the transverse coordinate.

At an infinity facet of height \(h\) the log Jacobian has pole
order \(6h\). The top coefficient is the face second-moment
determinant, nonzero by spanning and positivity at the identity.
Since the leading direction is general this holds at every point
used above infinity. On the normalized path the pole divisor is
therefore \(6f^*A\), also when a multiple pole splits a cycle.
For example, if the source transverse parameter has order \(b\)
there then \(hb\) is the order of the pulled-back infinity
equation, and \(J\) has order \(-6hb\).
Consequently
\[
                      \beta\ \longmapsto\ f^*\beta/J
\]
is the required inclusion of \(f^*(\omega_Y(6A))\) in \(\omega_X\).
At a finite ramification point the Jacobian zero cancels the
differential zero. At the poles the remaining allowance is the
ramification divisor over the poles.

Every weight monomial has poles bounded by \(f^*A\) by the same
facet orders. Some weight monomial lies outside the geometric
base field, since they generate the effective torus coordinates
and adjoining the inverse gives the degree-\(p>1\) packet field.
This supplies \(q\) and proves the endpoint in all equality cases.

Finally work first over \(E\) as in §1. The path torsor is
geometrically connected with the full predicted geometric group,
and the ambient arithmetic upper bound is the same over \(E\).
A drop at a good parameter \(s\) forces an \(E(s)\)-point above
it on some proper coset curve. Its field over \(E\) is exactly
\(E(s)\), of degree at most \([k(s):k]\). There are finitely
many subgroups and degrees. Apply the strict theorem or the
endpoint lemma as appropriate, and exclude the finite bad set.
Over \(k(s)\) restore the common inversion exactly as in §2.
This proves the arithmetic claim without an effective bound
on the exceptions.

## 8. Checks and limits

Run the [exact checker](tools/check_e6_all_path_review.py) in
the borel directory.

~~~sh
python -B tools/check_e6_all_path_review.py
~~~

It uses the cycle enumeration of the coset review to test 339559
nonidentity subset cases through \(p=30\) and 18680 equal-block
cases for \(12\le p\le24\), with the single-letter negative
control. It reconstructs all table rows from the Cartan matrix
by Weyl reflections and integer determinants. For the angular
volumes it lifts vertex \(i\) to height \(T^i\) for sufficiently
large \(T\) and detects lower simplices by the leading coefficient
of the barycentric height difference. The genus-zero interpolation
checks use the alternating binomial dependence on consecutive
nodes, with an altered value as a negative control. These finite
checks supplement the uniform arguments. The Mordell–Lang input
and the strict finiteness theorem are external.

A remaining question is how far the arithmetic degree range can
be raised for individual paths. The exact equality cases show
why a larger uniform range cannot follow solely from the strict
ramification test. One possible direction is to use several
independent monomials in the interpolation argument when the
evaluation dependence has dimension greater than one.
