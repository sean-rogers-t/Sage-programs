# A second check of ordered E7 line gonality

**Project deduction.** For every nonzero dominant integral weight of
simply connected E7, the smooth curve of unordered \(k\)-subsets of
inverse packets on a general ordered line, \(1\le k<p\), has
geometric gonality at least **105**. The proof below verifies
the [73 argument](E7_ALL_GONALITY.md) and gives an intermediate
bound of 94 without any extra computation specific to the
minuscule representation. The last improvement uses the projective
log-coordinate Hessian of the 56 and the scheme of base points of
a surface pencil. For growth with the highest weight see the
[separate extension and angular argument](E7_ALL_PENCIL_GROWTH.md).

Work over algebraically closed constants of characteristic zero.
Put \(N=\binom pk\), \(p\ge3636\). By the
[minimum calculation](E7_ALL_MINIMUM.md), either \(N\ge16832\)
or we have a singleton or its complement for \(\omega_7\),
with \(N=3636\). Complementation identifies the two curves, so
take \(k\le p/2\). We use the full symmetric **packet** action
of [the classification](E7_ALL_CLASSIFICATION.md). It persists
on a general ordered plane by applying Bertini to a resolution
of the Galois closure, whose general inverse plane meets the
étale open and is irreducible. This gives the full group over
that plane, a stronger input than mere connectedness of the
subset cover.

## 1. Canonical sections on the surface

Let \(Z\) be the finite normalization of the projective target
\(\mathbb P^7\) in the subset field, \(\widetilde Z\) a smooth
projective resolution, \(H\) the target hyperplane pullback,
and \(S\) the inverse of a general plane on the resolution.
Write \(f:S\to\mathbb P^2\) for the projection. Then \(S\)
is smooth irreducible and \(H^2=N\) there. Take the target
frame \(h=D\chi\) for the character \(\chi\), where \(D\)
denotes logarithmic differentiation. Write \(B=D^2\chi\),
\(J=\det B\), using fixed coordinates. For a packet subset \(I\)
we use
\[
         q_I=\sum_{i\in I}\chi_i^2,\qquad
         U_I=\sum_{i\in I} B_i/J_i .
\]
The scalar descends through the packet identification, and so
does each matrix entry because \(B,J\) both change sign under
twisted inversion. All are unchanged by kernel translations.

Here are checks of the three section properties needed below.

1. The identity \(d\chi=(h,d\log t)\) bounds the pole order of
   \(\chi\) by the maximum pole order of the coordinates of \(h\),
   by differentiation in a uniformizer. Thus \(q_I\) is a section
   of \(2H\). To check separation independently, if all singleton
   squares were identical, they would descend to a Weyl invariant
   polynomial of degree at most two in \(h\). It must be
   \(a(h,h)+b\) in the Weyl metric, by irreducibility. Comparing
   the coefficient of \(t^{2\lambda}\) gives
   \(a=(\lambda,\lambda)^{-1}\). At \(t^{2\lambda-\alpha_i}\)
   for an active node the two coefficients would be 2 and
   \(2a(\lambda,\lambda-\alpha_i)\), different. The weight just
   below the highest has multiplicity one and there are no other
   terms in this coefficient. Thus distinct subset sums are
   distinct in the splitting field. Indeed an equality would
   give a nonzero relation in the standard \(S_p\)-module, which
   by subtracting a transposition and conjugating gives every
   pairwise difference. Target quadratics and \(q_I\) therefore
   separate points on a dense open of \(S\).
2. Each entry of \(U_I\) times the affine target volume gives
   a section of \(K_{\widetilde Z}+2H\). The individual term
   times the volume is, up to sign, the wedge of six torus log
   differentials and a target differential. This is the cofactor
   identity for the log-coordinate Jacobian of the inverse.
   It suffices to check orders after adjoining all torus points.
   At a finite target valuation with an escaping inverse, choose
   one radial character and six angular units. The leading
   character face has positive pole height since zero is
   interior to the weight polytope. Its gradient vanishes on
   the angular residues, and the radial equation forces the
   face value to vanish too. Its Laurent polynomial is reduced.
   In fact all its edges are complete multiplicity-one strings,
   squarefree also on power covers. A repeated nonunit factor
   would contribute only point faces to all those edges. The
   summand in the Newton polytope decomposition would assign
   identical vertices to the two endpoints of every edge,
   forcing a point summand by connectivity. This uses the
   common refinement of normal fans, which ensures all vertices
   of each summand occur. Thus the angular residues lie in
   a singular locus of dimension at most four in a six-torus.
   The only possible log residue of a six-form involves five
   angular differentials and hence vanishes. Non-escaping
   points give regularity immediately.

   At a prime over infinity of multiplicity \(e\), the target
   differential has pole at most \(e\) in the log lattice, so
   the wedge has ordinary pole at most \(e+1\). A top form
   under a further extension of index \(a\) has new order
   \(a\,\mathrm{ord}+a-1\). Thus regularity over finite
   targets and the claimed infinity bound descend even over
   exceptional centers of the resolution.
3. Some entry is nonzero since vanishing for every subset
   would force all individual matrices equal by exchanges,
   then zero. Adjunction over five hyperplane sections
   identifies \((K_{\widetilde Z}+2H)|_S=K_S-3H\). A nonzero
   entry stays nonzero on the general plane inverse. The
   restriction here is that of a line bundle section. On
   the singleton surface the projective ratios of the
   restricted sections are exactly the entries of \([B]\)
   wherever defined.

In particular \(K_S-3H\) is effective. The argument for
reduced faces follows the [edge test](E6_ALL_PATH_REVIEW.md),
§3, with the extra angular coordinate accounted for.

## 2. A trace obstruction with repeated plane projections

Every dominant rational map
\(g:S\dashrightarrow\mathbb P^1\times\mathbb P^1\) of degree
\(a\) gives a relation with **every coefficient nonzero** among
canonical evaluations on a general fiber. Resolve the map and
trace a holomorphic two-form downstairs. At a prime of index \(e\)
its coefficient relative to pulled-back local volume has order
at least \(1-e\). In a splitting field the sum therefore has
order strictly greater than minus the order of the downstairs
uniformizer. It descends with nonnegative integral order, so
the trace is holomorphic and hence zero on the rational surface.
At a general fiber the coefficients are the nonzero inverse
Jacobian factors. The entire fiber can be taken in any prescribed
dense open of \(S\).

We claim \(a\ge5\). Suppose \(a\le4\) and put
\[
              c=[K(S):K(f,g)]\le a.
\]
The overgroups of the subset stabilizer \(S_k\times S_{p-k}\)
in \(S_p\) give only \(c=1\), \(c=N\), or \(c=2\) when
\(k=p/2\). Indeed an element moving the two blocks other than
by preserving or exchanging them gives a cross-block transposition
by conjugating a transposition inside one block. One such
transposition and the stabilizer generate \(S_p\). Exact
exchange is possible only for equal sizes, and enlarges by
two. Clearly \(c=N\) is impossible. At a general \(g\)-fiber
there are \(a/c\) distinct plane projections with \(c\) points
above each, by the generic degrees of the maps through the
joint image.

If \(c=1\), cubics in \(H\) separate any selected point from
up to three others by products of plane lines. If \(c=2\),
a section from \(2H\) using the first assertion of §1 separates
the selected point from its partner. A factor in \(H\) kills
the other projection, if present. In either case multiply by
a fixed nonzero section of \(K_S-3H\). The resulting canonical
section contradicts the trace relation. This treatment of
repeated projections is needed since \(q_I\) costs \(2H\).

### One more point for the minuscule singleton

For \(\lambda=\omega_7,\ k=1\) we have \(a\ge6\). We prove
that \([B]\) is generically finite to its image on the packet
variety. Its entries on the weight torus in a simple-coroot
basis are those of
\[
               B(x)=\sum_{\mu\in W\omega_7}
                        e^{\mu(x)}\,\mu\mu^t
\]
in formal log coordinates \(x\), with \(\mu\) a Dynkin-label
column. Take the highest coroot \(u\) with coordinates
\((2,2,3,4,3,2,1)\). Let \(C\) denote the Cartan matrix in
this paragraph and \(e_1\) the first standard column.
We have
\[
 \begin{split}
       Cu&=e_1,\qquad B(0)=12C,\\
       M(v)&=\sum_\mu\mu(u)\mu(v)\,\mu\mu^t,\qquad
       M(u)=4C+4e_1e_1^t .
 \end{split}
\]
These identities follow by the 56-element weight orbit below.
Alternatively the second moment is scalar in the Weyl metric,
with coefficient \(56(3/2)/7=12\). There are 24 weights with
\(\mu(u)=\pm1\), the rest zero. The operator for \(M(u)\)
has eigenvalue 12 along \(u\), and trace \(24(3/2)=36\).
By the D6 stabilizer it is scalar on the orthogonal complement,
where it therefore has eigenvalue four.

If \(M(v)\) is proportional to \(C\), then
\(M(u)v=M(v)u\) is proportional to \(Cu\). Hence \(v\)
is proportional to \(u\), and \(M(u)\) forces \(v=0\).
Thus the matrix \(B(0)\) and the seven matrices \(M(e_i)\)
are independent. At \(x=\epsilon u\), the seven first
derivatives of \(B\) have leading terms \(\epsilon M(e_i)\)
by inversion symmetry. Some eight-column minor including
\(B\) is consequently nonzero over the Laurent series field.
This proves full projective differential rank, hence generic
finiteness, and the projective map descends through \(j\).

On the open of quasi-finiteness, the family of pairs with
equal \([B]\) has dimension at most seven. For a pair with
distinct target points in \(\mathbb P^7\), imposing that
a plane contain both points has codimension ten among planes.
Thus on the general plane inverse, any two points in that
open with distinct plane projections have distinct \([B]\).
If \(a\le5\), then \(c=1\) since \(k=1\). A cubic can kill
three other points, and a linear combination of the matrix
sections of \(K_S-3H\) kills the remaining one while missing
the selected point. Again trace gives a contradiction.

## 3. Two moving pencils and one curve field

Suppose a pencil of degree at most \(d=104\) exists on the
geometric generic inverse line. On the general plane \(S\)
apply the dual evaluation kernel and Bogomolov argument of
[the extension proof](E7_ALL_PENCIL_GROWTH.md), §1, with
dimension two. This step is exactly the surface construction
of [the E6 argument](E6_ALL_PENCILS_REVIEW.md), §2. For
a pencil of degree \(d_i\le d\) it gives a quotient
\(\mathcal I_\Xi(A_i)\) with
\[
          0\le x_i=HA_i<N/2,\qquad x_i-x_i^2/N\le d_i.
\]
Hence \(x_i\le107\), since \(108-108^2/3636>104\).
The quotient sections are independent and give the original
ratio on the curve up to a target change. After removal of
fixed divisors the moving pencil has class \(L_i\) of
\(H\)-degree \(y_i\le x_i\). Its two sections have a finite
common zero scheme of length \(L_i^2\). Restricting that scheme
to the smooth line inverse gives the base divisor of the
restricted pencil, of length \(y_i-d_i\), so
\[
                    0\le y_i-d_i\le L_i^2.                   \tag{1}
\]
This uses the length of the quotient by the curve equation,
which cannot exceed the original length. The pencils may
come from **different** lines on the same surface.

Put \(s=y_1+y_2\). Hodge index and (1) give
\[
  2L_1L_2\le s^2/N-s+d_1+d_2\le (d_1+d_2)^2/N.
\]
Here \(d_1+d_2\le s\le214<N/2\), where \(s^2/N-s\)
decreases. In particular \(L_1L_2\le 2\cdot104^2/N\).
This is strictly below six if \(N=3636\), and strictly
below five for \(N\ge16832\). If the two ratios were
independent, their joint degree would be at most this
intersection, by intersecting general members away from
the base schemes. Section 2 excludes that possibility.
The same argument includes any rational pencil on \(S\)
of moving degree at most \(d\), by restricting to a general
line missing its base points.

For the intermediate estimate \(d=93\) the threshold on
\(x_i\) is 95 since \(96-96^2/3636>93\).
Even omitting (1), nefness of moving classes on a surface
gives \(L_1L_2\le2\cdot95^2/N<5\), enough by the first
part of §2 alone. With \(d=72\) the threshold is 73 and
the same bound is below three, confirming the numerical
step of the earlier proof.

Fix a first pencil on the geometric generic plane, resolve
it and let \(\psi:S'\to B_0\) be its Stein curve with
connected general fiber \(F\). Every other small pencil
under discussion factors through this same curve, since
the relative algebraic closure of the first pencil field
in \(K(S)\) is its Stein field. We may now take a new
independent general line on the plane. The line inverse
misses the finitely many resolution centers, so the degree
to \(B_0\) is \(b=H F>0\), and degrees of compositions are
exactly multiplied by \(b\). Such a general line has a
small pencil by the hypothesis and dominance of the flag
projections, so \(b\le d\). The order of these choices
matters because an extension made from a single line may
have base points on that line.

Adjunction gives \(g(F)\ge1+3b/2\), since \(F^2=0\)
and \(K_{S'}-3H\) is still effective.
For \(k<p/2\) the joint map \((f,\psi)\) is birational
to its image. Its generic degree is at most \(b\) by
restricting to \(F\) and intersecting with the plane
hyperplane, so it is below \(N\). The overgroup argument
in §2 forces degree one. Thus \(F\) has a birational
plane image of degree \(b\), giving \(g(F)\le(b-1)(b-2)/2\)
and \(b\ge6\).

For \(k=p/2\), use instead the sections of \(2H\) in §1.
Their restriction to \(F\) gives a birational model of
degree at most \(2b\), since the general point lies in the
open of separation. A general plane projection is birational
by the secant dimension bound for a curve. Hence
\(g(F)\le(2b-1)(2b-2)/2\) and \(b\ge3\). This last lower
bound applies to all \(k\) if one only needs the 73 estimate.

## 4. The intrinsic quotient and the ambient map

Use the subfield on the inverse line generated by **all**
functions of degree at most \(d\), with associated smooth
curve \(T\). Its degree from the inverse line is \(b'\)
with \(b\le b'\le d\). On general lines of a fixed plane
these functions are precisely pullbacks of the functions
of degree at most \(\lfloor d/b\rfloor\) on \(B_0\), by
§3 in both directions. Thus a single plane map induces the
intrinsic quotient on general lines of that plane. It is
unique up to target isomorphism. For any other such map,
compose with its low-degree generators. Each composition on
the plane has moving \(H\)-degree at most \(d\) as seen by
a general line. They all factor through \(\psi\) by §3,
and the subfield of \(K(B_0)\) they generate is determined
by restriction to one general inverse line, on which that
field embeds.

These statements hold after algebraically closed extension.
Each original generator keeps its degree. Failure of a bounded
degree function to factor through a fixed quotient is a
constructible condition on graphs of bounded degree, tested
by distinct values at two points of the same fiber. In
characteristic zero, equality on the general fibers gives
factorization, and hence equality on all fibers since the
maps extend between smooth complete curves. Existence of
such a failure over larger algebraically closed constants
would give one already over the original constants.

The curve field of \(T\) is generated by finitely many
functions of degrees at most \(l=\lfloor d/b'\rfloor\).
Finiteness of the generating list follows by taking degrees
over the first function. Its genus is at most \((l-1)^2\).
Indeed for the last field enlargement of degree \(a\ge2\),
the old generators on the preceding curve have degrees at
most \(l/a\). The joint map with the new function, of
degree \(c\le l\), gives a birational image in the product
of that curve and a line. Induction and adjunction give
\[
             g(T)\le a(l/a-1)^2+(a-1)(c-1)\le(l-1)^2.
\]
The difference in the last inequality at \(c=l\) is
\(l(a-1)(l-a)/a\), nonnegative since \(a\le l\).

We need the fixed-point comparison
\[
                 b'\max(2g(T)+2,4)<N.                          \tag{2}
\]
For \(k<p/2\) one has \(l\le17\) and
\(b'(2g(T)+2)\le2d^2/b'\le2\cdot104^2/6<3636\).
For \(k=p/2\) one has \(l\le34\) and the same bound with
denominator three is below \(\binom{3636}2\le N\).
Also \(4d<N\). The 73 proof uses only \(b'\ge3\),
giving \(2\cdot72^2/3<3636\) even without the split into
two cases.

We checked the compatibility argument of
[the E6 review](E6_ALL_PENCILS_REVIEW.md), §3, with (2).
Over a general point of a base line the \(N\) points give
at least \(N/b'\) distinct values on \(T\). This exceeds
the number of fixed points of a nonidentity automorphism
by (2), using Riemann–Hurwitz in genus at least two, the
bound four in genus one and the bound two on a projective
line. Induct in dimensions three through seven. Normalize
the target of the map from a varying general hyperplane
by agreeing on its intersection with a fixed general
hyperplane. By the preceding dimension's uniqueness, this
comparison is possible and unique. On the intersection of
two varying hyperplanes the comparison automorphism fixes
all values over a general point of the triple intersection,
so is trivial. The three hyperplanes can be taken independently
generic, choosing each map before comparison independently
of the other two. Thus even in dimension three the single
triple point is general for the count on the pairwise lines
and avoids indeterminacy.

The normalized map over the generic hyperplane descends to
its field of definition with the fixed data adjoined. In fact
it is invariant under all automorphisms of an algebraically
closed overfield fixing those data, by uniqueness. Descent
of the rational functions follows by writing numerator and
denominator in a finite monomial span and descending the
invariant vector space of representations of their ratio by
row reduction. In characteristic zero the fixed constants are
the original field. Agreement on double incidence now descends
through the projective space of hyperplanes containing a
general point, since a rational function in two independent
sets of hyperplane variables taking the same value from each
set is constant in those variables. Uniqueness follows by
restricting any two maps first to the fixed and then to the
varying hyperplane and comparing on their overlap. This gives
a rational map \(Z\dashrightarrow T\), unique up to target
isomorphism.

## 5. Weyl kernel and the boundary contradiction

The Weyl group acts on \(T\) by uniqueness. The kernel contains
a nonscalar element. In genus at least two use
\(g(T)\le1089\) and \(84(1089-1)<1451520=|W|/2\) in
the Hurwitz bound. In genera zero and one an elementary
abelian group of order 16 of even sign changes in a D5
subsystem cannot inject. Commuting projective involutions
have rank at most two by the centralizer of one involution,
and on a genus-one curve translations of order two have
rank two with cyclic origin stabilizer. This sign subgroup
fixes the complementary subspace, so contains no negative
scalar.

A nonscalar Weyl element moves some root line, because
a sign choice on the simple roots preserving all pairings
has constant sign on the connected diagram. In our quotient
the reflections in two different lines thus agree. The
stabilizer of a root contains D6 and acts transitively on
the 30 perpendicular root lines and on the 32 other lines
by the root calculation below. Either relation identifies
all simple reflection images, using the connected graph of
adjacent simple nodes or its connected complement. Hence
the even subgroup \(W^+\) acts trivially on \(T\).

On the normalized graph of \(Z\dashrightarrow T\) we have
\(H^6 L=b'\) for any fiber \(L\), by intersecting over a
general line missing the codimension-two indeterminacy image.
For every \(W^+\)-orbit of primes above generic infinity:

* If vertical, they are in a single fiber of the graph map
  to \(T\), so the sum of their residue degrees is at most
  \(b'\).
* Otherwise the sum of their ramification indices is at most
  \(b'\), by intersecting the pullback of infinity with
  \(H^5 L\) for a general fiber. Each prime contributes at
  least its multiplicity since the general fiber on it meets
  the quasi-finite open over infinity. All further contributions
  are nonnegative.

Here is a second way to check the color bookkeeping in
[the pole proof](E7_ALL_GONALITY.md), §4. At one fixed
prolongation over generic infinity let the orders of the torus
representatives divided by the pole order of the target,
up to sign, be the packet colors. The decomposition group
preserves each color value. A prime in a subset field is
a decomposition-group orbit of subsets in the full Galois
extension, so determines the multiset of colors of its
elements. This agrees with the residue polynomial test in
the pole proof, which recovers squared linear forms by the
identity \(d\chi=(h,d\log t)\). Changing the prolongation
amounts to a common Galois relabeling. Weyl transformations
therefore carry prime multisets to their Weyl translates.
The even subgroup has the same color orbits as \(W\), since
\(-1\in W\) has odd determinant and fixes all colors.

For all weights except \(d_2\omega_2\), deletion 2 gives
a facet with a single active A6 component, so its toric
prime lies over generic infinity by the angular covariance
test. Its orbit supplies 288 colors, equally frequent.
For their common multiplicity \(m\), take \(\min(m,k)\)
from one color, then at most \(m-1\) from each other reserved
color, with all outside packets available. If \(k>m\) the
capacity is \(p-287\ge k\). Thus the most frequent reserved
color is unique, forcing a prime orbit of size at least 288.

For \(d_2\omega_2\) use deletion 1, giving 63 root lines.
For \(k\ge2\) distinguish an unordered pair. Use both with
no other color if \(k\le2m\), or fill both and allow up to
\(m-1\) on all remaining reserved colors if \(k>2m\).
Capacity in the latter case is \(p-61\). The two distinguished
colors are recovered as a pair, forcing orbit size at least
\(63\cdot30/2\).

For a singleton use the actual facet prime of deletion 1.
The height is \(2d_2\) by the coordinates of \(u\) in §2.
It is primitive in the sense that the normal order vector
takes value one on the first simple root in either lattice.
Twisted inversion, if present, exchanges opposite valuations
and preserves index and residue degree on passage to packets.
The angular degree is at least two. For \(d_2\ge2\) use the
active A1, whose logarithmic derivative has degree \(d_2\)
by the simple roots of \(1+x+\cdots+x^{d_2}\).
For \(d_2=1\) take the D4 subdiagram on \(2,3,4,5\).
Triality gives the vector end. On the vector torus every
sign tuple with nonzero sum has vanishing first derivatives
of the log character and invertible diagonal Hessian.
There are ten such tuples giving five distinct points
after simultaneous sign on the root torus. In both cases
apply [the angular restriction lemma](E6_ALL_GROWTH_REVIEW.md),
§3, to pass back to D6. The additional angular lattice
index can only increase the degree. Thus either count gives
at least \(63\cdot2=126\).

All bounds exceed \(b'\le104\), completing the contradiction.
No addition across different vertical fibers has been used.

## Reproduction and limitations

Run the [exact checker](tools/check_e7_all_gonality_review.py)
with Python 3.

~~~sh
python -B tools/check_e7_all_gonality_review.py
~~~

It regenerates the 126 roots and the orbits of nodes 1, 2
and 7 by simple reflections in Dynkin coordinates. It computes
the two D6 suborbits, checks both moment matrices in §2 and
the rank eight assertion independently by rational elimination,
and checks the numerical thresholds including the fixed-point
and genus inequalities. The geometric deductions use the
arguments above. No assertion of exact gonality is made.
