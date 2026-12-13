# E7 packet signs away from the highest-root ray

## Result

For the simply connected complex group of type E7 take any finite
list of distinct dominant highest weights each having at least
one positive label outside node 1.

For each weight take the sign of the Springer–Cayley permutation
of **pairs**. These are central pairs when the center is killed,
and twisted inverse pairs \(t,z/t\) otherwise, with \(z\) the
nontrivial central element.

**All signs occur independently.** This holds even with arbitrary
positive individual target scalings, on the ordered Cartan, on the
common quotient by the Weyl group and on the Lie base. In particular,
whenever alternating containment holds individually, the simultaneous
geometric group is the direct product of the full even-total signed
permutation groups on the individual sets of pairs.

This covers 126 of the 127 nonempty supports. The omitted family
is \(d\omega_1\), with individual sign already
[known](WALL_FOLD_E7_PARITY.md). For the original trace normalization, the
[last-ray proof](WALL_E7_LAST_RAY.md) now includes this family as
well. We leave individual alternating containment open on the
remaining walls.

This is a project deduction. Starting from
[Kostant–Michor](https://arxiv.org/abs/math/0109066),
[Rogers](https://arxiv.org/abs/1701.01538) and standard Weyl theory,
we extend the [strict plane comparison](E7_SIGNED_PLANE.md) across
the walls retaining its octagon (Sections 1–5) and include the
first family of squares by a different choice of corners (Section 6).
Three points require new checks.
The D6 radial error can start at order one. Either retained module
may disappear. Even a nontrivial retained module can give decay of
the reconstruction function at a facet.

## 1. The ordered comparison

We use the notation and lattice verification of the strict comparison.
In Bourbaki indices retain \(J=\{2,3,4,5,7\}\) of type D4 and A1.
The commuting even vector sign changes of D4 and the reflection in
node 7 have a fixed plane with projected simple roots \(\beta,\gamma\)
from nodes 1 and 6, of squared lengths \(1,1/2\) and product \(-1/2\).
The B2 Weyl action lifts. The projected vertex is
\(\eta=a\beta+b\gamma\), where in terms of the labels \(l_i\)
\[
 a=(2,2,3,4,3,2,1)\cdot l,\qquad b=(2,3,4,6,5,4,2)\cdot l .
\]
For Sections 1–5 assume \(a<b<2a\). In particular the vertex
is neither parallel nor perpendicular to any B2 root. Set \(A=a+b\)
and order the list by decreasing \(A\), breaking ties freely.

For each map we construct a real ordinary fold with an odd pair
meridian, even for each **later** map. We use the
[weighted parity specialization](WEYL_PARITY_AUDIT.md) over the
specified smooth sheet. A nonconical divisor has no generic escape
by the residue argument for the log gradient. Thus its meridian
sign counts generic critical inverses on packets weighted by \(e-1\)
for ramification index \(e\). General points there have Hessian
kernel the specified conormal by separability and symmetry.
For faithful maps the quotient involution has finite fixed locus
in the torus, irrelevant over the generic divisor.

At a smooth real plane fold sheet invariant by the chosen involutions,
specialize this count with the symmetries and ordinary conjugation.
Nonfixed packets contribute evenly. The fixed-pair argument of
[the strict proof](E7_SIGNED_PLANE.md) uses only lattices, so still
applies. Briefly a twisted exchange by conjugation violates reality
on an odd-central character, or swaps opposite cones at the boundary.
A Weyl generator exchanging the two real lifts would give square
\(-1\) on a fixed odd character. At the boundary both lifts would
lie on opposite cones. Refine the fan at these characters as in
that proof, so the relevant character is a unit there. Hence one
can use the real fixed torus, taking the identity component in the
faithful case. On this plane \(x=t^{-\beta},y=t^{-\gamma}\) are
independent letters. A fixed boundary limit would give a nonzero
invariant rational order annihilating the target by log residue
and averaging in its pointed cone. We choose the target off rational
lines of the plane, excluding this. Thus odd sign forces a real
plane critical point at the same target with the prescribed normal.
Our own ordinary fold contributes exactly one by simple lifting
over its smooth sheet. Another ordinary fold contributing by
specialization over that sheet must give the very same full image
germ, as its critical graph maps locally isomorphically to its
own smooth germ.

## 2. The real fold

Write \(\Phi=\chi_\lambda\), with map \(D\Phi/c_\lambda\) the log
gradient divided by a positive scalar. In transverse log coordinates
\(Z\) the vertex expansion is
\[
  \Phi=x^{-a}y^{-b}H(Z)(1+xV_1(Z)+yV_6(Z)+O((x,y)^2)).
\]
The retained top character \(H\) has the labels on \(J\). Both first
layers \(H V_i\) have positive values on real \(Z\). Indeed lower
once at the omitted node if active. Otherwise lower from an active
retained node along a path in its connected attachment, ending
at the omitted node. Such a path exists by the two support conditions.
Write \(b_i=V_i(0)>0\).

As in [the E6 wall comparison](WALL_E6_JOINT.md), prescribe a real
plane kernel \(v=v_0+\epsilon v_1\), with \(\eta(v_0)=0\),
\(\eta(v_1)=1\) and \(\epsilon\) small positive. Write
\(u_1=\beta(v_0),u_6=\gamma(v_0)\), opposite in sign. At \(Z=0\)
the kernel equations give a unique small solution
\[
 x=\frac{a\epsilon}{(A-1)b_1u_1}+O(\epsilon^2),\qquad
 y=\frac{b\epsilon}{(A-1)b_6u_6}+O(\epsilon^2).
\]
Indeed apply the implicit calculation there to \(D_v\Phi\)
after stripping the top monomial. The plane Hessian has corank
one and the third derivative on \(v\) starts, in the normalization
by the top term, with
\(-\epsilon(au_1^2+bu_6^2)/(A-1)\).
The target has pole order \(A\) with leading line \(\eta\),
pairing with \(v\) of pole order \(A-1\) and first change of direction
of exact order one. In particular the rational-line exclusion holds
for very general small parameters.

By Weyl symmetry each transverse simple factor contributes a
scalar Hessian, without mixed terms. Call the factor active if
its retained top is nontrivial. Active scalars normalized by the
top term have nonzero limits by the positive second moments.
For inactive factors use the following facts.

* On an inactive A1 only the \(y\)-layer has a nonzero second
  moment, proportional to its dimension. Every weight there has
  pairing \(1\) or \(-1\), since the only lowering affecting
  the isolated node is the single use of node 6 and its resulting
  length-one string at 7.
* On an inactive D4 each first layer consists of copies of one
  eight-dimensional triality module. The two modules have the
  same second moment per dimension. Indeed the degree-one layer
  embeds in, or equivalently by semisimplicity is a quotient of,
  the tensor of the retained module with the corresponding
  negative root layer. This follows by ordering the lowering
  operators. The root layers are the triality modules at nodes
  3 and 5, the latter tensored with the doublet. Hence the scalar
  starts with a nonzero multiple of \(b_1x+b_6y\). The linear
  term survives since \(a/u_1+b/u_6\ne0\) by \(a\ne b\) and
  \(a u_1+b u_6=0\).

This proves ordinary folding on the full torus. The pairing with
the normal proves nonconicality.


## 3. No other fixed competitor away from the matching vertex

Take a competitor with data \(a',b', A'\le A\), including the
same map. If there are arbitrarily small parameters with real
plane competitors, take a Puiseux arc by real curve selection in
the algebraic target and kernel equations. As in the strict proof,
move its exposing direction into a positive chamber. If \(w_1,w_6\)
are now its nonnegative letter orders in \(\epsilon\), then
\(h=a'w_1+b'w_6\ge A\).

At equality the normal pairing stripped of its top monomial has
order exactly one. Its two log derivatives before stripping vanish
by the kernel assumption. Thus each letter times the corresponding
ordinary derivative of the stripped polynomial is its positive
top exponent times that polynomial, forcing both orders at most one.
Hence \(A'=A,\ w_1=w_6=1\). The leading line identifies the vertex
up to sign, including both exponents by its height. The opposite
vertex is impossible since the signs of its two small letters would
be the same as in Section 2, as both the normal evaluation on the
vertex and both direction evaluations negate. The monomials then
have the same sign by integrality, giving opposite leading targets.
At the matching vertex we have the unique solution from Section 2.

For \(h>A\) the scaled limiting gradient vanishes. This requires
a multiple real nonzero root on an edge, by pairing with the exposing
direction and differentiating angularly. With radial parameter
\(t\to0\) and angular log displacement \(u\to0\), write
\(\Phi'=t^{-L}p(t,u)\) locally, using a prime for the competitor.
Put \(r=\operatorname{ord}_t\epsilon,\ d=Ar\). Both leading
target components are nonzero since our chosen vertex avoids
root lines and their perpendiculars. The radial and angular
derivatives therefore have pole order \(d\), as does \(\Phi'\)
by differentiating along the arc. Its log Hessian is bounded
in order by that same pole, testing on the tangent and the kernel,
independent in the limit. Consequently
\[
  0<r<L/A\le L/A',\quad 0<s=\operatorname{ord}_t p=L-d,\quad
  p_{uu}=O(t^s),\quad p_u/p\longrightarrow e\ne0,
\]
and \(p_u/(Lp-tp_t)\) first changes at exact order \(r\).

On the D5 times A1 edge use [the same coset proof as in the
strict comparison](E7_SIGNED_PLANE.md), with \(L=b'\) and
\(r<2/3\). The [D5 bound](E6_AXIS_SESSION.md) excludes orders
other than at most two or eight. The former contradict the second
derivative condition. In the eightfold case all D5 shifted labels
are even. The proof of the displayed expansion (3) in the strict
comparison uses only **positive shifted labels**. In particular
if the first odd parity change requires node 7, the first such
loss remains \(P_6+P_7\), for \(P_i=l'_i+1\), by the unique shortest
lowering, including \(P_7=1\). Thus up to analytic units \(V,W\),
either \(p=u^8 V\) or
\[
                    p=u^8 V+t^k uW+O(t^{k+1}),\qquad k\ge1 .
\]
Both fail the derivative bounds. In the latter case the first
derivative has too low an order unless \(7\operatorname{ord}u=k\),
when the second does.

### D6 with radial error of order one

Here \(L=a'\) and \(r<1/2\). By the
[D6 edge bound](E7_D6_EDGE.md) and [pin analysis](E7_D6_PIN.md),
the multiple angular zero has order at most four, or order six
or sixteen at the negative pin where \(p\) is even in \(u\).
These order bounds apply to every retained weight. Order sixteen
is excluded by the last argument of the pin analysis even for
\(P_1=1\). Indeed all shifted D6 labels are even. For even \(P_1\)
one gets pure \(u^{16}\) times a unit by doubling. For odd \(P_1\)
the terms before defect \(2P_1\) after the top have half-integral
D6 shifted coordinates and order two, giving
\[
             p=u^{16}V+t^{P_1}u^2W+O(t^{2P_1})
\]
with units as above. The comparison of the two derivatives there
is independent of the size of \(P_1>0\).

Here is the needed refinement for orders three, four and six.
In contrast with the strict case we may only assume an error
divisible by \(t\). We show that \(u\) and all nearby roots of
\(p_{uu}\) have order at least \(1/2\), or the arc is impossible.

For orders three or four this follows immediately from the leading
power. Below \(1/2\) the second derivative has a unique leading
term of strictly lower order than \(p\). For order six write
\[
 p=u^6 V(u)+t(c_0+c_2 u^2+O(u^4))+O(t^2)
\]
with \(p\) even. Set \(q=\operatorname{ord}u\), allowing infinity.
For \(q<1/4\) the second derivative again leads too early. For
\(q\ge1/4\), \(c_0\ne0\) gives \(p_u/p\to0\), so \(c_0=0\).
Now if \(c_2\ne0\), the second derivative bound requires
\(q=1/4\) and cancellation between \(30u^4 V(0)\) and \(2tc_2\).
This leaves \(p_u\) of order \(5/4\) while \(p\) has order at least
\(3/2\), impossible. Thus \(c_2=0\). Below order \(1/2\) the term
\(30u^4 V(0)\) must then lead with order strictly below that of
\(p\). This proves the assertion for the arc and for the roots.

For completeness choose a nearest Puiseux root \(v\) of \(p_{uu}\).
By factoring its Weierstrass polynomial, \(p_{uu}\) still has order
at least \(s\) on the formal segment from \(u\) to \(v\). Each
linear factor keeps at least its order since
\(\operatorname{ord}(v-u)\) is maximal. If already a root use \(v=u\).
Integrating shows \(p_u,p\) agree at both points modulo
\(O(t^{s+1/2})\). The same holds for \(tp_t\) by total derivatives
and subtraction of angular terms. In particular \(p_u/p\) at \(v\)
tends to the same nonzero constant. For orders up to four the
Weierstrass polynomial has degree at most two, so \(v\) is at
worst half-integral in \(t\). For order six it is an even quartic.
Thus \(v^2\) is at worst half-integral. No conjugate of \(v\)
over its square can negate it, since \(p_u/p\) is odd with a nonzero
constant limit. Hence \(v\) itself is at worst half-integral.
It follows that the target ratio at \(v\) is constant modulo
\(O(t^{1/2})\), and consequently at \(u\) as well, contradicting
\(0<r<1/2\).

This completes the location proof. In particular for the selected
map itself the only real fixed contribution is the specified fold,
so its meridian is odd.


## 4. Recovering the retained labels even with inactive factors

Suppose a second sign at that meridian is odd. By Sections 1–3 it
comes with the same \(a,b\) and **identical ambient image germs**
at arbitrarily small corresponding folds.

First identify which factors are active. Use the normal component
of the second derivative on any unit tangent in that transverse
factor. As in [the E6 wall argument](WALL_E6_JOINT.md), this is
\(D_v B/B^2\) where \(B\) is the scalar transverse Hessian of
\(\Phi/c_\lambda\). Indeed the factor directions are tangent to
the critical divisor by symmetry, and their lift divides by \(B\).
For an active factor this quotient is \(O(\epsilon^{A+1})\).
For an inactive factor its absolute value has exact order \(A-1\).
In fact after division by the leading monomial both \(B\) and
\(D_v B\) then have order one. For the latter use the same layer
test as in Section 2, now weighting the two layers by
\(-u_1,-u_6\). In the D4 test the contributions add. Hence the two
lists of active factors must coincide.

Now work with one active factor at a time, setting all other
transverse variables to zero in the source and target. This still
compares identical image germs. Indeed near each specified fold
the omitted transverse block is invertible, and its output
vanishes identically on the slice by symmetry. Solve by the
implicit function theorem. The restricted critical condition
therefore gives exactly the required slice, including when the
omitted block is inactive in the top term.

Use \(Z\) only in this factor, with \(H,V_1,V_6\) restricted
accordingly, and \(\xi=\nabla\log H(Z)\). By the
[transverse calculation](WALL_E6_JOINT.md) we obtain equality
of the positive analytic germs in \(\xi\)
\[
         c_\lambda^{-1}H(Z)V_1(Z)^a V_6(Z)^b .
\]
To recall the mechanism, put \(Y=F_\beta/a\),
\(w=F_\gamma/(bY)-1\). Use \(w\) and the transverse target divided
by \(Y\) to parametrize the critical sheet up to the corner.
The transverse derivative tends to \(D^2\log H\), positive
definite since this factor is active. Setting \(X=xV_1/a,\ T=yV_6/b\),
the plane equations start with \(X-T=w,\ aT+bX=0\). Thus
\(w^A Y\) extends, giving the displayed expression times a
nonzero constant depending only on \(a,b\). Equality of the
germs near the small folds extends to the corner.

As \(\xi\) varies over the interior of the retained weight
polytope for this factor, real \(Z\) is determined uniquely
by strict convexity and coercivity after subtraction of the
interior linear form. To recover the polytope from the positive
function it suffices that at the relative interior of each
facet the function tends to infinity **or to zero**. Indeed if
two polytopes differ, a ray from zero can hit such a boundary
point still inside the other polytope. Analytic continuation
from zero in their common interior contradicts the finite positive
value at that point.

Here is the facet verification, including the possibility of
decay. As a relative facet interior is approached, \(Z\) escapes
with limiting direction the facet normal by concentration on the
exposed face. Make that normal dominant. Up to positive scale it
is a fundamental coweight at a node \(j\) of the factor, since
the highest-weight face consists of the parabolic orbit hull on
the zero pairings. Likewise each component left in that factor
after deleting \(j\) contains an active node. Measure exponents
in this coweight direction and let \(L_i\) denote the full E7
simple coefficients of the highest weight, so \(L_1=a,\ L_6=b\).

Take the full highest weight and a lowering path to each omitted
node \(i=1,6\) giving a first layer, as in Section 2. Write \(d_i\)
for the number of lowerings at \(j\) on that path. Measuring \(H\)
at its top and \(HV_i\) at those terms gives the lower bound
\[
                       L_j-a d_1-b d_6
\]
for growth of the displayed function. To see it, the fundamental
coweight in the factor pairs to one with \(\alpha_j\) and to
zero with the other retained simple roots. Its pairing with the
full highest weight minus \(a\alpha_1+b\alpha_6\) is \(L_j\).
The remaining losses on the two paths cost just \(d_1,d_6\).

* For a D4 facet the paths avoid \(j\) unless it is the attachment
  of an inactive omitted node (label zero) and that node cannot
  be reached from the other retained factor. Indeed otherwise lower
  directly, via the other factor, or through an active label in the
  surviving attachment component. If \(j=3\) must be used to reach
  1, \(L_3=2a\) and we lose only \(a\). If \(j=5\) must be used
  to reach 6, both labels at 6 and 7 vanish, giving \(L_5=3b/2\)
  and a loss of only \(b\). The two attachments are distinct.
* For the A1 facet \(j=7\), only node 6 can require going through
  7. This happens exactly when 6 has label zero and D4 is inactive.
  In that case every weight in the \(y\)-layer has lost at least
  one at 7. Without such a lowering no first step towards 6 is
  possible, since node 1 cannot be used. Thus the estimate is
  **exact** and equals
  \[
        L_7-b=(l_7-b)/2<0 .
  \]
  Here the orbit inversion gives the other facet as well. The
  function tends to zero. In all other A1 cases the estimate
  \(L_7\) is positive.

The estimates have strict sign and hence suffice by continuity
of support functions in neighboring directions. We recover each
active polytope, thus each retained label from its dominant vertex.
Together with \(a,b\) this determines all seven labels. The
same comparison fixes the scale if required. Hence no distinct
later map has odd meridian on the chosen branch.

## 5. Consequences for octagons and checks

The triangular signs prove independence. With individual alternating
containment the [lift result](WALL_LIFTS.md) gives each full group.
The packet sizes exceed six by [the facet bound](WALL_E_REVIEW.md).
The joint packet image is then the product of symmetric groups by
Goursat and independence of signs. As in
[the E6 argument](WALL_E6_JOINT.md), the derived groups are perfect
with sole simple quotient the alternating group, by the three-cycle
commutators on shift differences. Their independence follows from
the packet projection. This gives the full product, and total flips
remain zero after the [base changes](UNIFORM_MONODROMY_TRANSFER.md).

The [exact checker](tools/check_wall_e7_joint.py) tests the facet
argument on all supports via the first-layer tensor rule, the
inactive-factor moments against Freudenthal weights, and the
cancellation at the possible quarter-order pin. These complement
the [earlier checks](tools/check_e7_signed_plane.py) of lattices
and edge cosets. The analytic and geometric steps are deductions
above. We do not claim arithmetic monodromy.

## 6. Adding every weight supported on 6 and 7

Keep the same plane. Write the root directions as
\(\beta=e_1-e_2,\ \gamma=e_2\), with equal orthogonal \(e_i\)
of squared length \(1/2\). At \(m\omega_6+n\omega_7\) the
projected vertex is \(a(e_1+e_2)\) where \(a=2m+n>0\).
The polygon is a square. Use lowering letters
\(x=t^{-e_1}, y=t^{-e_2}\), again independent. Use **height
\(A=2a\)**, the sum of the two vertex exponents in this frame.
Mix these entries into the preceding order by decreasing height.
The weight \(\omega_7\) then comes last when included.

### The full corner fold

The retained top is the dimension \(n+1\) module at node 7.
The character after removing the top monomial is polynomial in
the new letters by the square bound. The first layers agree on
the plane by the reflection swapping the letters. They are nonzero
as follows below. Hence the real plane calculation of Section 2
applies verbatim with both exponents \(a\). In particular the new
target has leading line through the square vertex and a genuine
first order change in direction.

Here we need the second layers to check
both transverse blocks. Write \(C=n+1\), \(M\) for the dimension
at \(x\) and \(N\) for that at \(x^2\). Let \(T_2,T_{11}\) be
second moments on a simple D4 coroot at \(x^2,xy\). The following
table is for these coefficients after removing the monomial but
without division by \(C\).

| label | \(M\) | \(N\) | \(T_2\) | \(T_{11}\) |
|---|---:|---:|---:|---:|
| \(m=0\) | \(8n\) | \(37n-35\) | \(40(n-1)\) | \(68n-60\) |
| \(m=1\) | \(16C\) | \(102n+32\) | \(104n+24\) | \(200n+80\) |
| \(m\ge2\) | \(16C\) | \(137C\) | \(144C\) | \(260C\) |

Here is one derivation. Total degree is the loss at node 6.
Use D5 times A1, deleting that node. Write \(S\) for the spinor
at 5, \(V\) for the vector, and \([j]\) for the A1 module of
highest label \(j\). The first two root spaces by degree, taken
with their full retained action on lowering operators, are
\(S[1],V[0]\). This is the standard root count, also checked
by the script below. The spinor splits between the letters as
two D4 triality modules. The vector has two scalar pure extremes
and a third triality module in the middle.

Cancel the retained Weyl denominator coset by coset. The leading
term gives \([n]\) multiplied through degree two by
\[
                  1+S[1]+\operatorname{Sym}^2(S[1])+V[0].
\]
For \(m=1\) subtract the degree-two module of D5 highest weight
twice the spin weight, tensored with \([n+2]\). For \(m=0\)
subtract \(S[n+1]\,(1+S[1])\) beginning in degree one, then add
\((\bigwedge^3 V)[n+2]\) in degree two. Indeed the coset
\(s_6\) has cost \(m+1\). Every other lowering of the indexing
weight \(\omega_6\) first lowers at 6, then at 5 or 7. For
\(m=0\) we have \(n>0\) so only the further lowering at 5
fits, giving \(s_6s_5\) in the numerator. These are exactly
the displayed shifts of the retained highest labels.

For example the twice-spin module has D4 layers of dimensions
\(35,56,35\) with coroot moments \(40,60,40\), from the
traceless pure squares and the mixed tensor minus the third
triality module. Here \(S\otimes S\) decomposes into the
vector, third exterior power and twice-spin module by the
minuscule rule. The third exterior power has middle dimension
64 and middle moment 64. With triality moment 4 and the
ordinary tensor and symmetric square rules this gives the table.
Each degree-one D4 moment is \(M/2\).

Along the plane critical arc put
\(s=(x-y)/2,\ (x+y)/2=k s^2+O(s^3)\), using the kernel
calculation for the vanishing linear term. The sum and difference
log directions in the plane Hessian give, just as in Section 2 of
[the E6 comparison](WALL_E6_JOINT.md),
\[
        2M k+8N=\frac{4M^2}{C}\left(1-\frac1{2a}\right)^2 .
\]
Indeed the three entries after stripping have leading terms
\(4a^2 C\), \(2M(1-2a)s\) and \((2Mk+8N)s^2\). Thus the
transverse D4 coefficient in order two is
\(Mk+2T_2-T_{11}\). In the three rows respectively it equals
\[
 -\frac{8(n-1)(n+19)}{n+1},\qquad
 \frac{16(7n^3+18n^2+28n+32)}{(n+2)^2},\qquad
 -\frac{8(n+1)(a^2+64a-16)}{a^2}.
\]
Only the minuscule entry fails this test.

For \(n>0\) the A1 block already has a nonzero constant term.
For \(n=0\) its degree-one moment is 16, with degree-two pure
and mixed moments \(288,512\) if \(m\ge2\), and \(8,64\)
if \(m=1\), by the same decompositions. Its second coefficient
on the arc is therefore \(32k+64\) in the first case (strictly
negative since \(k=-9/4-16/m+2/m^2\)), and \(32k-48=272\)
in the second. This proves ordinary folding in all the asserted
new cases except the last entry, which will use compact parity.

### Location in a mixed list

Select any entry except \(\omega_7\), and test against itself
or a later entry, now allowing both kinds on either side. In the
equal growth case the argument of Section 3 is unchanged. The
two orders are at most one in the appropriate frame. At equality
of heights the vertex lines distinguish squares from octagons,
and the sign test and uniqueness at the surviving vertex apply
in both frames, allowing a swap of the square letters.

For greater growth only D5 and D6 edges occur, with **only D6
for competing squares**. The D6 proof is unchanged. Indeed the
selected leading direction has two nonzero components in that
frame even for a selected square. The competing radial exponent
\(L=a'\) satisfies \(L/A'\le1/2\), enough for the strict
\(r<1/2\) since growth is greater. In particular all D6 bounds
cover the minuscule competitor as well.

On a D5 edge only a selected square needs attention. If its
leading direction is radial, then \(p\) still has order \(s=L-d>0\)
and \(p_u,p_{uu}=O(t^s)\), just as in the nonparallel proof.
Indeed the kernel is angular at the limit, independent of the
arc tangent. Our D5 exclusion only uses these bounds.

Otherwise it is angular. Use the **parallel** argument in
[the E6 comparison](WALL_E6_JOINT.md), Section 3. For clarity
we track the arithmetic and the available remainder. The hypotheses
there are the following.

1. The selected height \(A=2a\) is even. The radial order
   \(r\) of the parameter lies in \((0,2/3)\), since the competing
   D5 radial exponent \(L=b'\) is strictly below \(2A'/3\).
   The two components of the target have orders \(-d+r,-d\)
   with \(d=Ar\), and the angular coordinate of the kernel
   after radial normalization has order \(r\).
2. For a double edge zero the required resonance
   \(L=(A+1)/2\) is impossible by integrality.
3. The eightfold pure case is excluded as there. For the perturbed
   case use \(p=u^8V+t^k uW+O(t^{k+1})\). Here \(k\) is odd
   (either \(P_6\) or \(P_6+P_7\) as above). The retained D5
   labels are all odd. Hence \(L=b'\) is **even** by its row,
   and \(L>k\) since the first five entries already contribute
   at least twenty.

Only a gap of one is needed in this last argument. To check this
directly write \(q=\operatorname{ord}u\). For \(7q<k\) the
angular and mixed terms force \(q=r<2/3\), so the radial pure
term of order \(8q\) precedes \(k+1\) and the determinant does
not vanish. For \(7q>k\) the scaled mixed entry starts at \(k\)
by \(L>k\), so the scaled radial entry must have order
\(k+r<k+1\). This excludes \(q\ge1\), and for \(q<1\)
the radial leading order is \(k+q\) when below \(k+1\).
Thus \(q=r\). The required angular order \(k-r<k\) must be
\(6q\), impossible. When \(7q=k\) the angular and mixed orders
first give \(q\le r\), so \(k=1,3\) and the radial coefficient
through \(k+q\) is unaffected. Exactly the three entries in
the E6 proof then force \(7L=8k\) or \(7(L-k)=Ak\).
Integrality excludes the first and parity the second.
This exhausts all competitors away from a matching vertex.


### Matching squares

The matching vertex already determines \(a\). For a selected
square the argument gives oddness on its own pairs. To compare
distinct squares with odd meridians on this same branch, the
image germs agree at their corresponding folds. Just as in
Section 4 the second fundamental form detects \(n=0\).
Indeed for \(n=0\) the A1 scalar after stripping starts in
order two, but its derivative along \(v\) still has exact order
one, by the equal second moments in the first layers
and the opposite signs of the two letters and of
the respective direction evaluations. For \(n>0\) the block
is active and the earlier comparison applies.

For two active A1 blocks restrict to that factor. We recover
the positive function of Section 4 with both exponents \(a\)
and top \([n]\). For \(m>0\) each layer ratio is eight times
the doublet character. Thus the function grows to infinity
at the ends of the interval. For \(m=0\) each first layer is
eight copies of \([n-1]\) by the subtraction above. The exponent
at real infinity is \(n-2a<0\), so the function tends to zero
there. Either case recovers the interval and hence \(n\).
This also determines \(m\). Thus the meridian is even for
every distinct later entry.

Finally the minuscule entry has its own odd meridian by the
[compact calculation](WALL_FOLD_E7_PARITY.md). Its lower
height already excludes it from every earlier test. This proves
the theorem for the combined lists by the same triangular argument.

The [checker](tools/check_wall_e7_joint.py) also verifies the
root layers, checks the tables symbolically by tensor and
exterior powers, and tests them against separate truncated E7
Freudenthal calculations. The remaining ray \(d\omega_1\)
has lowering directions \(e_1\pm e_2\), of index two, and a
first layer in their midpoint. The independent real-letter fold
argument does not carry over directly to it. The
[last-ray proof](WALL_E7_LAST_RAY.md) uses stationary slopes and
compact ordering to resolve this difficulty with the original
target normalization.
