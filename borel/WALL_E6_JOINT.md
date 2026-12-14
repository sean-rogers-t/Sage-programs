# Independent packet signs for every E6 list

**E6 update, 13 December 2026.** The [all-weights theorem](E6_ALL_CLASSIFICATION.md)
and [proof guide](E6_ALL_GUIDE.md) supersede earlier finite
qualifications on the E6 **group**. All nontrivial irreducibles
are covered, including central triples and joint lists. A single
local packet exchange in every weight remains a separate question.

## Theorem

Work over the complex numbers with the simply connected group of type E6.
Take the trace-normalized Springer–Cayley maps of any finite list of
**distinct nonzero dominant integral highest weights**, using the same
ordered Cartan target. For each map a packet consists of all translates
of an inverse by the kernel of the representation. These are singletons
or triples. Take the sign of the monodromy on packets.

**All the signs occur independently, even keeping every total rotation
zero.** There is no restriction on support, size, or relationship between
the weights. In particular this includes a representation and its dual
when distinct. The conclusion holds also on the simultaneous Weyl
quotient and the Lie base.

Thus in any such list for which the individual packet actions contain
the alternating groups, the joint action on the actual inverse points
has the following description.

* All packet permutations occur independently.
* All triple rotations occur subject exactly to their vector of sums
  belonging to the simultaneous [norm subgroup](GENERAL_ROTATION_FORMULA.md).
  Use the columns of affine hyperplane orders of the products of effective
  inverses, with missing orders zero, reduced modulo the simply connected
  cocharacter lattice. Their span over the field of three elements is the
  subgroup in question.

This applies in particular to **mixed lists** drawn from the strict
chamber, all fundamental rays and any of the additional ranges with the
proved individual action. In the general E6 classification it leaves
just the problem of alternating containment for individual packet groups.
It does not establish that containment on the outstanding supports.

These are project deductions. Published inputs include
[Kostant–Michor's construction](https://arxiv.org/abs/math/0109066),
[Rogers's formula](https://arxiv.org/abs/1701.01538), the Weyl character
formula and standard highest weight theory. We extend the earlier
[strict branch comparison](E6_JOINT_BRANCH.md). New issues are the
triangular polygons, a possible first-order error at a double boundary
zero, recovery of the retained representation when end labels vanish,
and two genuine failures of the specified plane test. We need no
assertion that every character has a single critical divisor. Instead
we construct a triangular system of signs, allowing arbitrary other
branch divisors and their ramification multiplicities.

## 1. The real plane and the ordering

Fix root length squared two and use Bourbaki indices. In the common
target identified with weight space the torus map is
\(F=D\Phi/c_\lambda\), with \(\Phi=\chi_\lambda\), \(D\) log
derivative and \(c_\lambda>0\) the scalar in the trace form.
Use the effective torus of lattice \(Q+\mathbb Z\lambda\), \(Q\)
the root lattice. By the [deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md)
its points are exactly the packets.

Use the elementary abelian group of even changes of signs in the
central D4 on \(J=\{2,3,4,5\}\). Its full fixed torus is the connected
plane torus of the [signed plane proof](E6_SIGNED_SESSION.md). This
lattice check uses only that the effective lattice lies between \(Q\)
and the weight lattice. The two end roots project onto simple roots
\(\beta_1,\beta_2\) of a scaled A2 on that plane, with Weyl changes
of frame induced by E6. The integral plane coordinates given by
these roots have a unique real lift on the effective torus, by odd
index. In the dominant frame the projected top weight is
\(\eta=a\beta_1+b\beta_2\), where, for Dynkin labels \(l_i\),
\[
 3a=4l_1+3l_2+5l_3+6l_4+4l_5+2l_6,\qquad
 3b=2l_1+3l_2+4l_3+6l_4+5l_5+4l_6.
\]
The polygon is the A2 orbit hull. Use the following two conventions
for its vertex coordinates and **height** \(A\).

* Except on the rays at 1 and 6, \(a/2<b<2a\). Use
  \(\gamma_i=\beta_i\), \(a_1=a,\ a_2=b,\ A=a+b\). The polygon is a hexagon.
* At \(d\omega_1\) the polygon is a triangle. Use its two outgoing
  directions for lowering, \(\gamma_1=\beta_1,\ \gamma_2=\beta_1+\beta_2\).
  Thus \(a_1=a_2=2d/3,\ A=4d/3\). At \(d\omega_6\) swap the
  simple roots. These triangle directions again give a basis.

In either case \(\eta=\sum a_i\gamma_i,\ A=\sum a_i>1\).
The lowering letters \(x_i=t^{-\gamma_i}\) give a polynomial after
stripping the vertex monomial \(U=t^\eta\).

Put the two minuscule weights of dimension 27 **last** in either order.
Immediately before them put \(\omega_1+\omega_6\), of dimension 650.
Order all remaining weights by decreasing \(A\), breaking ties
arbitrarily. Call these remaining weights ordinary entries in this
proof. Every such entry has \(A\ge2\). We construct for each entry a
nonconical meridian odd there and even for every **later** entry.

### The parity implication we will use

For clarity the relevant argument of the
[weighted specialization proof](WEYL_PARITY_AUDIT.md) applies to
any of these maps over a nonconical branch, counting each geometric
critical inverse with weight \(e-1\) for ramification index \(e\).
There is no generic escape on that branch by the residue of
\(d\Phi=c_\lambda F\cdot d\log t\), so this is the sign exponent.
Generic critical inverses over a divisor have differential of rank
five by separability, and the prescribed conormal belongs to its
kernel by symmetry of the log Hessian.

Select a smooth local image sheet at a real plane ordinary fold of
one map. Take a target on no proper rational line in the plane.
The sheet is stable under the sign subgroup and ordinary conjugation.
If any map has odd meridian there, specializing its weighted generic
critical cycle over **that sheet** gives a real fixed-plane critical
inverse with that target and prescribed kernel normal. Indeed after
specializing along real sign parameters on the sheet, nonfixed points
contribute evenly, with multiplicities. A fixed boundary limit on a
complete equivariant toric model would yield a nonzero invariant
rational cocharacter annihilating the target. Take an approaching arc,
use the residue identity, and sum the order vectors in the same
strongly convex cone under the group, as in the cited proof.
The conormal equation persists by closure. A specified ordinary fold
giving the sheet contributes one, since its critical restriction has
a unique local inverse over that sheet. Thus if it is the only real
fixed competitor for its own map, its meridian is odd.

If a competitor furnished by such specialization is also an ordinary
fold, its full local image germ must equal the prescribed one. Indeed
the generic critical points under consideration specialize over the
chosen germ. At the ordinary fold the critical graph maps locally
isomorphically onto its own smooth image germ. A graph dominating
the chosen germ and specializing there forces equality by dimension.
Equivalently lift the critical section uniquely by the transverse
outputs and Jacobian in successive complete local charts. This is the
same use of a **specified** sheet as in the strict comparison.

## 2. An ordinary ambient fold at the projected vertex

For every ordinary entry write the character on the plane as
\[
       C U\left(1+b_1 x_1+b_2 x_2+O(x^2)\right),\qquad b_i>0.
\]
Here \(C\) is the dimension of the top D4 module. In a hexagon, a
single lowering at an active end gives the requisite term. At a
missing end lower along the path from an active inner node to
that end. In a triangle the two first layers are the two triality
orbits of size eight from [the triangle proof](WALL_DET_E6_RAY_PARITY.md).

Choose a real plane functional \(v=v_0+\epsilon v_1\) with
\(0\ne v_0,\ \eta(v_0)=0,\ \eta(v_1)=1\). Put \(u_i=\gamma_i(v_0)\).
Both are nonzero, of opposite signs. Holding \(v\) fixed when taking
derivatives, the equations for it to lie in the plane Hessian kernel
are \(x_i\partial_i f=a_i f\) with
\(f=(v\cdot D\Phi)/(CU)\). They have a unique small real solution
for small positive \(\epsilon\),
\[
           x_i=\frac{a_i\epsilon}{(A-1)b_i u_i}+O(\epsilon^2),
       \qquad f=-\frac{\epsilon}{A-1}+O(\epsilon^2).
                                                        \tag{1}
\]
This is the two-letter implicit calculation of the signed plane
proof. The linearization differs from an invertible diagonal by
the matrix \(I-(a_i)_i{\bf1}^t\) of determinant \(1-A\).
The plane Hessian divided by \(CU\) tends to \(\eta^{\otimes2}\).
The cubic along \(v\) starts at
\(-\epsilon\sum_i a_i u_i^2/(A-1)\) in this normalization.
Mixed entries against D4 vanish by symmetry. The target has pole order
\(A\), its pairing with \(v\) has pole order \(A-1\), and its projective
direction changes away from the vertex to exact first order, by
\(v_0\cdot D\Phi/(CU)=-A\epsilon/(A-1)+O(\epsilon^2)\).
Hence very general points satisfy the rational-line exclusion.

We must check the transverse D4 Hessian. It is scalar in orthonormal
coordinates by the full D4 Weyl action. If any retained label is
positive its quotient by \(U\) tends to the nonsingular second moment
of the retained irreducible character. Otherwise the first layers are
two eight-dimensional triality modules, since any active end has
shifted label at least two. Their Hessian on a simple D4 coroot,
after division by \(U\), gives \(4(x_1+x_2)\) at first order.
For a hexagon with unequal end labels this suffices, since the
ratio of the two letters tends to \(-a^2/b^2\ne-1\).

For the balanced two-end weight \(d(\omega_1+\omega_6)\) and
the triangle \(d\omega_1\) or its dual, we have \(d\ge2\)
by the two exceptions put last. Write \(a_1=a_2=L\). Up to degree
two every layer is obtained from the inverse Weyl denominator after
D4 cancellation. In fact the first use of an active reflection costs
at least \(d+1\) in total lowering degree. This is total end deficit
in the balanced case, and deficit at the active end in the triangle.
The projected roots at the first two steps give the following data.

* Each pure square gives the symmetric square of its triality module,
  of dimension 36 and coroot second moment 40.
* The mixed term gives the tensor product of the two triality modules,
  of dimension 64 and coroot second moment 64. In the balanced case
  also include the eight roots projecting to \(\beta_1+\beta_2\),
  giving another triality module with coroot second moment 4.

Set \(s=(x_1-x_2)/2,\ (x_1+x_2)/2=k s^2+O(s^3)\) along (1).
The plane Hessian determinant condition gives
\[
                  16k+8\cdot36=256(1-1/(2L))^2 .
\]
Indeed in the sum and difference of log directions the radial pivot
after stripping \(U\) tends to \(4L^2\), the mixed coefficient starts
at \(16(1-2L)s\) and the angular coefficient at \((16k+8\cdot36)s^2\).
The transverse coefficient of \(s^2\) is therefore
\[
  8k+80-64-4{\bf1}_{\rm balanced}
       =128\big[(1-1/(2L))^2-1\big]-4{\bf1}_{\rm balanced}<0 .
\]
This proves the full ordinary fold test and hence nonconicality by the
nonzero normal pairing. Both exceptional dimension families at \(d=1\)
really lose this test. In fact the transverse Hessian then vanishes
along the local plane critical curve, as checked below.


## 3. Forcing the same projected corner

Take the branch in Section 2 for an ordinary entry \(\lambda\).
Test another map \(\mu\) of height \(A'\le A\), including
\(\lambda\) itself. Use primes for its data. In testing an odd meridian
at the competitor it suffices to study the real plane possibilities
from Section 1. To prove oddness for \(\lambda\) we also need to
exclude other real solutions for itself. Competitors for arbitrarily
small \(\epsilon\) yield a Puiseux arc by real curve selection,
since the target and kernel equations, including the selection (1),
are algebraic. Fractional powers are taken on a common cover. We
give the comparison including the boundary estimates, as a missing
end label permits a lower-order correction there.

Use an A2 Weyl change so the competitor's exposing cocharacter is in
a closed dominant chamber. Write \(w_i\) for the nonnegative orders
in \(\epsilon\) of its two lowering letters in our convention, so the
monomial height \(a'_1w_1+a'_2w_2\) is at least \(A\).

At equality, after removing its vertex monomial the prescribed
normal pairing has exact order one. Its stationary equations
\(x_i'\partial_i f'=a'_i f'\) therefore give \(w_i\le1\),
since the coefficients of the polynomials remain bounded.
Consequently both orders are one and \(A'=A\).

Greater height requires a multiple real torus zero on an edge.
Indeed the leading gradient must vanish, forcing the face value
and angular derivative to vanish by homogeneity, impossible at a
vertex. For triangles there is no such real zero by the
[projected-edge proof](WALL_DET_E6_RAY_PARITY.md), also valid for
\(d=1\). For hexagons write \(x\to0\) for the radial lowering
letter, \(u\to0\) for local log displacement of the other letter
from its real limit, and \(s=-\log x\) in the sense
\(\partial_s=-x\partial_x\). Absorb constants and use local power
choices in \(P=x^{-L}p(x,u)\) for the competitor character, with
\(p\) analytic in integral powers of \(x\). Here \(L=a'_i\)
on the radial side. In orders measured in \(x\), put
\[
       r=\operatorname{ord}\epsilon,\quad d=Ar,\quad
       q=\operatorname{ord}u,\qquad
       0<r<L/A\le L/A'<2/3 .
                                                               \tag{2}
\]
Allow \(q=+\infty\). Both target and normal directions vary projectively
to exactly order \(r\).

The [D5 real edge theorem](E6_AXIS_SESSION.md), **using its bound two**,
and the first cosets of the [wall proof](WALL_FOLD_E6_PARITY.md)
give exactly the following alternatives. The double-zero argument
in this note uses the stronger D5 bound because it simplifies the
additional cases of (2).

1. \(p=u^2 V+O(x)\).
2. \(p=u^8 V\).
3. \(p=u^8 V+x^h u W+O(x^{h+2})\), where \(h\ge1\) is the
   omitted shifted label, odd, and the five retained labels on D5
   are all odd. The inverse Cartan row gives \(L>h\) and
   \(3L\) an even integer.

Here \(V,W\) are analytic units. For the last remainder, after loss
\(h\) the next loss is separated by at least the shifted label at the
omitted end's neighbor, hence at least two. All remainders are analytic
divisibilities, also after angular differentiation.

### Nonparallel edges

If the leading target is not parallel to the edge, \(P_s\) has
order \(-d\). Along the arc use a dot for \(x\,d/dx\).
Since \(\dot P=-P_s+\dot uP_u\), \(P\) has the same order.
Both Hessian rows are \(O(x^{-d})\) by testing against the arc
velocity and the moving kernel normal, independent at the limit.
Consequently \(p\) has positive order \(L-d\), with
\(p_u,p_{uu}=O(p)\). This excludes a double zero or pure eightfold
zero immediately. In case 3 the first derivative has strictly smaller
order than \(p\) unless \(7q=h\), where the second derivative does.
For instance if \(7q>h\) the term \(x^h W\) in the first derivative
leads and all terms of \(p\) have order strictly greater than \(h\).

### Parallel edges

The leading direction of the **selected** map must be root-parallel.
This requires a balanced hexagon \(a=b\) by the three positive root
directions. Then \(A\) is even, since \(2(l_1-l_6)+l_3-l_5=0\)
and \(A=2(l_1+l_6+l_2+2l_4)+3(l_3+l_5)\).
The competitor need not be balanced. Now
\[
     \operatorname{ord}P_u=-d,\quad
     \operatorname{ord}P_s=-d+r,\qquad
     D^2P(1,\delta)^t=0,\quad \operatorname{ord}\delta=r .
                                                               \tag{3}
\]

At a double zero suppose first \(q>r\). Differentiating along the arc
gives \(\dot P_u=(\delta+\dot u)P_{uu}\), so
\(\operatorname{ord}p_{uu}=L-d-r\). This is zero at a double zero.
Then \(p_u\) has order \(r\), impossible since it is \(O(u)+O(x)\).
Otherwise \(q\le r<1\), so the quadratic gives the leading values of
\(p_u\) and the scaled mixed and angular entries. Thus \(q=r\) from
the kernel and \(L=(A+1)q\) from the angular gradient.
We must have \(2q=1\). Indeed the determinant relation requires the
scaled radial entry \(x^L P_{ss}\) to start in order \(2q\).
An order-one radial correction from \(x\) would have to vanish
if \(2q>1\). All higher corrections, including \(xu\), have order
greater than \(2q\). Thus unless \(2q=1\) only the pure quadratic
contributes there. It gives nonzero scaled determinant coefficient
\(-2L^2V(0,0)^2\) on \(u^2\). But \(2q=1\) forces
\(L=(A+1)/2\), impossible with \(A\) even and \(3L\) integral.
This step is needed when the omitted label is zero.

In case 2 the same pure-power determinant coefficient with 8
in place of 2 excludes the arc away from the pin, and on the pin
the gradient is zero. In case 3 apply the following order argument,
included to track the larger possible \(r\) and \(h=1\).

* If \(7q<h\), the pure power leads in the mixed and angular
  entries, giving \(q=r<2/3\). Thus \(8q<h+1\) and the pure
  term leads also in the radial entry. Its determinant is nonzero.
* If \(7q>h\), the mixed entry after scaling has order \(h\)
  since \(L>h\). The required radial and angular orders are
  \(h+r,h-r\). The first excludes \(q\ge1\) and forces \(q=r\)
  otherwise. The angular order below \(h\) can only be \(6q\),
  contradicting \(7q>h\).
* If \(7q=h\), put \(c\) equal to the leading coefficient of \(u\),
  \(Z=V(0,0)c^7/W(0,0)\), \(b_0=L-h\).
  The scaled radial, mixed and angular entries after division by
  \(W(0,0)\) have coefficients at orders \(h+q,h,h-q\)
  \[
       c(L^2 Z+b_0^2),\qquad 8L Z+b_0,\qquad 56 Z/c .
  \]
  Here one first needs \(q<1\) for the radial formula. The other
  two bounds hold without it and give \(r\ge q\) by (3), so
  \(q<2/3\) and \(h=1,3\) are the only cases to test.
  If \(r>q\) both of the first two coefficients vanish, giving
  \(7L=8h\), impossible since \(3L\) is integral. Therefore
  \(r=q\). Cancellation in the angular gradient would need
  \(Z=-1/8\). At this value the determinant coefficient is
  \(-(7L-8h)^2/8\ne0\). Hence \(d=L-h\) and
  \(7(L-h)=Ah\). This forces \(L\) integral by \(3L\) integral,
  so \(L\) is even. Now the two sides have different parity.

This excludes every greater-height competitor.

### Identification at equality

The leading target identifies the vertex line. A triangle vertex
lies on a chamber wall and a hexagon vertex lies strictly inside.
Within either kind, equality of heights determines the actual
vertex up to sign. At the opposite vertex the two lowering directions
are the negatives of the original ones up to a permutation.
By (1) the signs of the competitor's small letters agree after
that permutation, since the vertex evaluation on \(v\) and the two
direction evaluations on \(v_0\) all negate. Thus its monomial
\(U'\) and \(U\) have equal signs, by cubing if necessary. This is
incompatible with matching the target since all normalizations
are positive. Only the same oriented vertex remains.

For the selected map itself, (1) and uniqueness of the real lift now
give only the original fold. By Section 1 this proves oddness of its
meridian. For a triangular match the vertex already identifies the
weight. For hexagons a match forces the same ordered \(a,b\), with a
unique small real solution for the specified normal on the competing
plane. We next distinguish these weights using the ambient germs.


## 4. Recovering the retained D4 module on the walls

Suppose both maps are ordinary entries, the hexagon vertex agrees,
and the competing meridian sign is odd. On infinitely many real
parameters tending to zero the competitor must be a specializing
point as in Section 1. The exclusions above put it at its own
ordinary fold for all sufficiently small such parameters, by
Section 2. Therefore the **six-dimensional** local image germs agree.

### If the top modules are nontrivial

Let \(z\) be the D4 log coordinate, and \(H(z)\) the retained
irreducible D4 character with labels \((l_j)_{j\in J}\).
For real \(z\), \(H\) is positive. Write
\[
 \Phi=U H(z)(1+x_1 V_1(z)+x_2 V_2(z)+O(x^2)).
\]
Thus \(H V_i\) is the **actual** first layer at the corresponding
end, an exponential sum with positive coefficients, and
\(V_i(0)=b_i\). These ratios need not equal the strict-case triality
characters. We use their positivity without such an identification.

As in [transverse reconstruction](E6_JOINT_BRANCH.md), compare the
positive real functions
\[
 {\cal R}(\xi)=c_\lambda^{-1}H(z)V_1(z)^a V_2(z)^b,\qquad
               \xi=\nabla\log H(z).                              \tag{4}
\]
We recall why these agree as germs. Use target coordinates \(F_1,F_2\)
in the \(\beta\) basis and \(F_J\) in D4, and set
\[
   Y=F_1/a,\quad w=F_2/(bY)-1,\quad \xi=F_J/Y,\quad
   X=x_1 V_1/a,\quad T=x_2 V_2/b.
\]
Then \(Y=c_\lambda^{-1}U H(1+O(x))\),
\(w=X-T+O(x^2)\), \(\xi=\nabla\log H+O(x)\).
In the derivative with log columns for the two lowering variables
and log differential \(dY/Y\), the determinant starts up to sign with
\((aT+bX)\det D^2\log H\). In fact the transverse rows have order-one
log-letter columns and the whole \(w\)-row has positive order.
The Hessian is positive definite on the real D4 space by covariance
and irreducibility. Hence the critical graph extends smoothly in
ordinary letter coordinates at this corner, parametrized by \(w,\xi\).
It has \(X=aw/A+O(w^2),\ T=-bw/A+O(w^2)\).
Thus \(w^{3A}Y^3\) extends analytically and its restriction to \(w=0\)
is the cube of (4) times a fixed nonzero constant depending only on
\(a,b\). Equality of the local image graphs at the small parameter
extends to this chart by analytic continuation. Taking real cube
roots proves the asserted equality.

Let \(P\) be the convex hull of the weights in \(H\). Its interior
is the image of the real space under \(\nabla\log H\), bijectively
with analytic inverse. Indeed the Hessian is positive definite and
for interior \(\xi\) the strictly convex function
\(\log H(z)-(\xi,z)\) tends to infinity at infinity by the support
bound. The gradient takes values in the interior by positivity.

We claim (4) tends to infinity as \(\xi\) approaches the relative
interior of **each facet** of \(P\). This is the key modification
on the walls. Let \(v\) be the outward normal. Then \(z\) leaves
every compact and its direction tends to that of \(v\). Indeed every
limiting direction must expose a face containing the limit of \(\xi\)
by concentration of the positive exponential weights.
Use the D4 Weyl group to make \(v\) dominant. Then up to scale it is
the fundamental coweight at one node \(j\in J\), and every component
of \(J-\{j\}\) contains a positive retained label. This follows by
exposing the highest-weight orbit under the simple reflections
perpendicular to \(v\). A component without a positive label fixes the
highest weight and contributes no dimension. The functions \(H\)
and \(HV_i\) are all D4 invariant.

Write \(\nu_i\) for the D4 fundamental weight at the attachment
\(j_i\) of end \(i\), indexing the ends as 1 and 2 in the projected
frame. It is the negative D4 projection of the corresponding end
root. Let \(h\) be the support height of \(H\) at \(v\).
The growth exponent of \(V_i\) there is at least
\[
                    (v,\nu_i)-{\bf1}_{j=j_i,\ l_{\rm end}=0}.
\]
Here the endpoint label is that of end \(i\). To see this, start at
the full highest weight. If the end is active, lower there once.
If the end is inactive and \(j\ne j_i\), start at a positive label
in the attachment component avoiding \(j\) and lower successively
along the path to the end. If \(j=j_i\), use any positive retained
label in the same construction, spending one on \(j\). Each step
is a genuine lowering since at its first use the position has
positive coroot pairing. These terms occur in \(HV_i\), giving
the claimed exponents after subtracting \(h\).

Consequently the growth exponent of (4) at \(v\) is positive.
In detail, \(h+a(v,\nu_1)+b(v,\nu_2)\) is the ordinary E6
simple-root coefficient \(L_j\) of the full highest weight, by
orthogonal projection. This is positive. If the indicator subtracts
\(a\) or \(b\), the corresponding end label is zero, so
\(L_j=2a\) or \(2b\) by the end Cartan equation. At most one subtraction
occurs. Positivity in direction \(v\) persists for nearby directions
by continuity of support functions and gives divergence of (4).
No assertion about divergence at **every vertex** of \(P\) is needed.

The two functions agreeing as germs agree throughout the common
convex interior of their polytopes. Both interiors contain zero.
If the polytopes differ, a ray from zero meets one boundary while
still inside the other. Perturb the ray to hit a relative facet
interior. The divergence just proved contradicts analyticity inside
the other polytope. Equal polytopes give equal dominant D4 vertices,
recovering all four retained labels. The projected vertex then gives
the remaining two labels.

### If a top module is trivial

If both are trivial the projected vertex determines the two end
labels. If just one is trivial, the second fundamental forms of the
two image germs disagree. Here is the comparison in fixed target
coordinates at the common prescribed normal \(v\).

In unit D4 directions let \(B\) be the transverse Hessian scalar
of \(\Phi/c_\lambda\) and \(C_v\) its log derivative along \(v\).
The normal component of the second derivative of the image along
a unit D4 target tangent equals \(C_v/B^2\). Indeed at this fold
every transverse direction is tangent to the critical divisor by
D4 symmetry of the determinant. Lift the unit vector there by
dividing by \(B\). The normal kills the first derivative of the
map, so no acceleration term enters the formula.

For a nontrivial top module \(B/U\) has a nonzero limit and
\(C_v/U=O(\epsilon)\), by \(\eta(v)=\epsilon\). Thus the quotient
is \(O(\epsilon^{A+1})\). For a trivial top, \(B/U=O(\epsilon)\)
and \(C_v/U\) has **exact** order one. In fact the linear layers
have equal nonzero transverse moments and contribute a nonzero
multiple of \(-u_1x_1-u_2x_2\), of exact order one by (1).
Hence the absolute quotient is bounded below by a positive constant
times \(\epsilon^{A-1}\). Both use \(|U|\) comparable to
\(\epsilon^{-A}\). This contradiction finishes recovery.

## 5. The two corner degeneracies

For a selected ordinary entry and a later minuscule competitor,
the height comparison already rules it out. The same is true of
the 650 except for the following details.

* If \(A<4\), the 650 has larger height. Its D5 edge at either
  end is the vector character \(y+8+y^{-1}\) up to a monomial,
  with simple real torus zeros. Thus greater growth remains impossible.
  At equal growth an edge would have radial order \(A/2\ge1\)
  and also at most one by stationarity. Even at equality the leading
  plane Hessian must be singular, since it kills the nonzero limiting
  normal. In a frame with symmetric angular exponents the gradient is
  proportional in radial and angular coordinates to
  \[
                         (2D,\ D'),\qquad D=y+8+y^{-1}
  \]
  with prime denoting a log derivative. Plane degeneracy requires
  \(D D''=(D')^2\), so \(y+y^{-1}=-1/2\), impossible for real
  nonzero \(y\). Equivalently the scaled determinant is proportional
  to \(8(y+y^{-1})+4\). This argument is independent of the
  target direction and of logarithmic radial shear. A vertex
  match at equal growth forces its two orders one by the implicit
  stationary equations (1) applied to the 650, since its vertex
  line coincides with the limiting target line. Its evaluation on
  \(v\) has a nonzero linear term even if the heights differ.
  Both orders one would force \(A=4\).
* If \(A=4\), a matching vertex with the 650 has \(a=b=2\).
  The only other possibilities are \(2\omega_2,\omega_4\).
  Already the leading scalar of the plane target in (1) distinguishes
  them. After common factors the scalar is
  \((C/c_\lambda)b_1^2 b_2^2\), and in order
  \(\omega_1+\omega_6,2\omega_2,\omega_4\) its values are
  \[
                        1024/75,\quad 7168/50625,\quad
                        32768/77175 .
  \]
  Here we use the actual trace normalization. The values can be
  obtained by counting weights, including their squared coroot
  pairings for \(c_\lambda\). Equal growth forces both small letters
  as in (1) with no need for transverse nonsingularity of the 650.
* For \(A>4\) the earlier comparison excludes the 650 outright.

Finally for the 650 itself take the compact fold from the
[self-dual wall proof](WALL_FOLD_E7_PARITY.md). Its odd branch
is preserved by the nonidentity diagram automorphism, since that
operation fixes the source on the indicated circle
\(\omega_1^\vee+\omega_6^\vee\). Neither 27 branch is so preserved.
Indeed the two maps have opposite images of the critical locus
under torus inversion. Each has just one nonconical branch,
with one general effective critical inverse and with scalar
stabilizer of order three, by
[the minuscule calculation](EXCEPTIONAL_MINIMAL_MONODROMY.md) and
[the scalar comparison](WALL_FOLD_FUNDAMENTAL.md). Equal trace
scalings hold for the dual pair. Thus their two odd divisors are
distinct and exchanged by the diagram involution. This proves the
required triangular assertion even in these last positions.

## 6. Finishing the group statement

All selected branches are nonconical. A meridian at a general point
of each has zero total in **every** factor by the norm rule. The
triangular matrix of signs with ones down its diagonal proves their
independence. This argument allows a competitor with additional
critical divisors and even many folds on the chosen branch.

Where all individual alternating containments are known, the
[lift theorem](WALL_LIFTS.md) applies. There are at least seven
packets by the [facet bound](WALL_E_REVIEW.md). The joint packet image is the full
product by Goursat, since every nontrivial common quotient with
another symmetric group would give a sign relation. As in
[the large-weight proof](PRIMITIVITY_SUFFICES_E.md), the derived
group contains the product of the zero-total alternating groups
including shifts. Indeed each such individual group is perfect
and has just the alternating projection as simple quotient.
Its shift differences are supplied by commuting three-cycles
with differences. Hence a failure of independence in the derived
group would already be visible on its alternating product projection.
The independent zero-total signs now give the full zero-total
permutation and shift group. The simultaneous norm computes the
rest. On forgetting the marking the vector of allowed totals does
not grow, since modulo the ordered subgroup any added value factors
through the reflection group and has exponent three. Transfer to
the Lie base is the [usual one](UNIFORM_MONODROMY_TRANSFER.md).

## Checks and limits

The [joint checker](tools/check_wall_e6_joint.py) computes the
exceptional weights directly, including the failed corner tests
and the three normalized constants. It checks transverse moments,
the edge order comparisons, and the facet estimate over all supports
against Weyl orbit and lowering calculations. These are independent
controls on the formulas. The weighted parity specialization,
analytic continuation and Galois arguments are deductions on paper.
A second internal review checked the geometric comparison, including
the order-two D5 bound and the facet argument.
We make no claim here about joint signs in other types or arithmetic
monodromy. A proof of individual alternating containment on every
E6 wall would now close both the individual and simultaneous
geometric classifications in this type.
