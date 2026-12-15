# Audit of the joint-sign argument for E8

This note reviews the assembly of the [joint sign proof](E8_ALL_SIGNS.md).
It checks the critical component being used, the passages between
generic and specialized fibers, and reconstruction on the wall.
It takes the separate individual-group and local edge exclusions
as indicated inputs. All monodromy conclusions are project deductions.

## 1. Which divisor carries the chosen fold?

Use the common Euclidean target \(V\) and \(F=c^{-1}D\chi_\lambda\)
for a nonzero irreducible weight, \(c>0\). The trace projection
and the torus weight formula give this normalization after
one common linear identification of the Cartan with \(V\).
Changing \(c\) is an individual target homothety. It preserves
each individual group, while the list comparison must and does
track \(c\). The E8 weight and root lattices coincide, the
representation kernel is trivial, and there is no paired sheet
identification.

Let \(B\) denote the Zariski closure of the image of the
critical component through a chosen ordinary fold. The
component is unambiguous because at a rank-seven fold the third
derivative along the kernel is nonzero, so the differential
of the determinant is nonzero. Thus a unique simple prime
passes through the point. The restriction of \(F\) to that
prime has rank seven there. Its image is a divisor, and
ramification along the prime has index two generically.
A nonzero pairing of the target with the fold normal rules
out a cone, even if other local germs pass through the
point. A radial vector field tangent on the smooth locus
of a cone is tangent on the whole chosen smooth image germ
by density.

This component is the distinguished \(K\) in each individual
argument.

* On the eight rays the full determinant is reduced irreducible
  by the [end](WALL_DET_END_RAYS.md) and
  [internal](WALL_DET_INTERNAL_RAYS.md) ray results.
* On the 22 simple supports use the reciprocal-letter prime
  of [the simple-vertex analysis](WALL_FACE_SIEVE.md),
  including the [strict case](ADE_REGULAR_DETERMINANT.md).
  On the 225 mixed supports use the prime of
  [the mixed-vertex analysis](E8_ALL_VERTEX.md).
  In either case the product of the other factors admits
  a normalization \(A_*\) in the lowering letters
  \(x_i=t^{-\alpha_i}\), with nonnegative exponents and
  constant coefficient one. For the mixed case this follows
  directly from the orbit hull. Translate the dominant vertex
  to zero. Every difference from this vertex has nonnegative
  simple-root deficits because the vertex maximizes throughout
  the dominant chamber. All those differences are integral.
* Give cost one to nodes 1 and 8 and zero to every other node.
  The full determinant after removing \(t^{8\lambda}\)
  has nonnegative coefficients up to one common scalar,
  by Cauchy–Binet with the positive character multiplicities
  and squared real weight determinants. It is nonzero by
  the Hessian at the identity, so its minimum-cost part at
  all letters one is nonzero. Minimum parts multiply,
  including for Laurent polynomials. The minimum part of
  \(A_*\) is precisely its restriction to \(x_1=x_8=0\).
  Thus this restriction is nonzero at the six retained
  letters one. The chosen octagonal arcs approach that point,
  so \(A_*\) is a unit on them for small nonzero parameter.
  This also handles support 18. The two exceptional choices
  of chart, on \(p\omega_1\) and \(q\omega_8\), are on rays.

This argument identifies an actual prime of the full determinant
without any assertion that all other primes contract. It also
shows that both the prime and its image are stable under the
symmetries fixing the chosen fold, since no other critical
component passes through it.

## 2. Which points contribute to a meridian?

Fix such a nonconical \(B\) and consider the same or another
entry of the list. At a generic point of \(B\) the torus map
is finite by the [log-residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
Indeed any divisorial escape would give a linear hyperplane
through zero. In particular the general point can be chosen
away from all escape loci of the finite list. For each
ramification prime \(C\) with image dense in \(B\) let \(e_C\)
be its generic index and \(f_C\) its generic degree over \(B\).
Then the sign exponent on a small meridian is
\[
                        \sum_C (e_C-1)f_C \pmod2 .
\]
At general points the restrictions to \(B\) are separable.
Over a transverse disk each of the \(f_C\) geometric points
contributes a cycle of length \(e_C\). Contracted divisors
miss a general point of \(B\). Other critical divisors with
the same image **must** be included in the sum. The argument
also works for a symmetry-stable subfamily of these primes.

Here the meridian is taken at a general point of the algebraic
divisor. The chosen fold at a special plane point specifies
a *sheet of its image*, which is used to compute the parity.
A count of the closed critical fiber at that special value
would in general give a different calculation.

### Odd specialization over that sheet

For completeness, the following field version checks the
weighted specialization in [the parity proof](WEYL_PARITY_AUDIT.md)
and the [odd-field construction](E8_HARMONIC_BOUNDARY.md).
Use the even sign changes \(S\) on the first six coordinates.
Use ordinary real structure for the real corners and the
involution \(s_{2\beta}\circ\mathrm{conjugation}\) on the last
ray as in [the end proof](E8_ALL_ENDS.md). In the latter
case work with the corresponding real forms. This is possible
because the involution commutes with \(S\), preserves the
maps and fixes the chosen germ. The two-dimensional plane
target is then real in the first coordinate and purely
imaginary in the second.

Take \(k=\mathbb R((\epsilon))\) for the chosen arc parameter.
On the chosen fold's critical prime, projection of the image
to seven free coordinates is étale near the chosen point.
Choose tangent coordinates \(z_1,\ldots,z_7\) diagonalizing
\(S\) over the real form. They can be taken as linear
projections centered at the arc value by splitting off the
normal direction equivariantly. The implicit solution gives
a generic point of the chosen image in
\[
                 k((z_1))\cdots((z_7)).
\]
Indeed its seven free coordinates are algebraically independent
even after extending constants, and the image is geometrically
irreducible. The implicit critical section is equivariant by
uniqueness. Thus the family of geometric critical points over
this field has the required degree, with the prescribed
weights \(e_C-1\).

If the weighted total is odd, some field factor has odd
degree, odd weight and is \(S\)-stable. Orbits of other
factors have even total or cancel in pairs. In an own-map
test the chosen ordinary section contributes one and may be
removed first. Extend the outer Laurent valuation and repeat
on residues. At each stage the valuation extension is unique
by completeness. The residual degree remains odd by the
degree formula in residue characteristic zero. The \(S\)
action preserves all these valuations.

The torus coordinates remain units during the seven
specializations. To check this, complexify the real form
by adjoining \(\mathrm i\) if necessary. The odd-degree
extensions and their successive residues remain of odd
degree over the complexified bases. At the first nonzero
order vector of the torus characters, it is a rational
cocharacter fixed by \(S\), hence in the plane. The target
is integral at this valuation. Taking the residue of
\(d(\chi_\lambda/c)=\langle F,d\log t\rangle\) along the
valuation shows that the specialized target annihilates
this vector. Further reduction of the target to the arc
gives the same identity. At real corners this contradicts
the nonconstant projective ratio. On the last ray the two
nonzero outputs are real and purely imaginary, so cannot
annihilate a nonzero rational plane vector. This excludes
boundary specialization independently of any singular
points of the closed critical fiber.

At the final residue the \(S\)-action is trivial, since the
order of its image divides both an odd extension degree and
a power of two. The point is therefore fixed by \(S\).
The residue is a finite odd-degree extension of \(k\), with
real constant residue and odd ramification over \(\epsilon\).
Choosing a uniformizer and absorbing the leading real unit
by an odd root embeds it in real Puiseux series. This
preserves the given real structure. All fixed torus points
occur on the connected plane torus. The difference lattice
calculation in [the end review](E8_ALL_ENDS_REVIEW.md)
recovers the entire D6 root lattice, so there are no missed
torsion components.

No second field factor can end at the chosen own-map fold.
Locally only the chosen critical prime occurs and its map
to the seven free coordinates is étale. In the first
reverse valuation step Hensel uniqueness forces the lifted
point to be the chosen critical section. The same holds
at the next step because the nonvanishing Jacobian remains
a unit there. Induction recovers the same seven-variable
section. This also explains why one can remove exactly
one contribution before applying the oddness test.

### Why the pulled-back sheet equation has a square

At a generic contributing point the derivative has rank
seven by separability on the critical divisor. Its image
is the branch tangent space. Therefore the chosen graph
equation pulls back with zero differential there, and the
log Hessian kills the specified normal by symmetry.

One must retain the incidence with the source of the chosen
sheet during specialization. Use the étale seven-coordinate
chart of that critical source and form the fiber product
with the competing torus along the seven free outputs. It
is étale over the competing source and has dimension eight.
The difference \(L\) of the last outputs is algebraic here.
The generic matching pair belongs to \(L=dL=0\) and has
seven independent free coordinates. Its closure is a divisor because
the image coordinates of the competing map are dominant on
any such étale chart of the full torus, so \(L\) does not
vanish identically. Keep the finite union of these dominating
components over the Laurent coefficient field. Their equations
survive the seven specializations. The selected first point
stays in the chart by the implicit section, and the second
stays in the torus by the residue argument.

Hence \(L=dL=0\) along a divisor through the final pair. In
a smooth local ring in characteristic zero this forces
multiplicity at least two on that prime. At a general point
a simple local parameter has nonzero differential. The square
divisibility persists on completion and under restriction
through the point unless the restriction vanishes identically.
This supplies the input to the scaling argument. A target
and a kernel at one special point alone would not suffice.

At a matching ordinary fold of the competing map this argument
also proves equality of the two image germs. Write its local
map in the chosen free coordinates as
\((z,u)\mapsto(z,u^2+b'(z))\), using formal coordinates and
a harmless scalar extension. With \(b(z)\) the chosen graph,
a repeated factor of \(u^2+b'(z)-b(z)\) divides \(2u\).
It forces \(b'=b\) formally. This conclusion does not require
the special target to be smooth on the whole algebraic divisor.

## 3. Recovering an inner weight and its scale

Use the projected lattice basis
\(\beta=(e_8-e_7)/2,\ \gamma=e_7\). Let
\(a,b\) be the coefficients of \(\lambda\) at 1 and 8 in
the simple root basis. When the retained weight \(\mu\ne0\),
\(a>b>a/2\) by the two inverse Cartan rows. The ordered
chamber coordinates of the vertex in \((\beta+\gamma,\beta)\)
are \(b,a-b\), positive and distinct. This is the reason
both components in either edge frame are nonzero. Use the
selected corner of height \(A=a+b\). Its pairing with
the prescribed normal has pole order \(A-1\), whereas its
target has pole order \(A\).

For a competing inner weight ordered no earlier, set
\(A'=a'+b'\le A\) and use an exposing chamber with lowering
letter orders \(u,w\ge0\). Then \(h=a'u+b'w\ge A\) since
pole cancellation can only reduce the height. The strict
case requires a multiple real zero on an edge. The leading
radial derivative is a nonzero multiple of the edge
character, and the angular derivative tests its first
derivative at the same point. A positive angular letter
is excluded by positivity. The [scale audit](E8_ALL_VERTICAL_REVIEW.md)
checks the transfer to arbitrary walls, including the
E7 pin. The remaining inputs for this case are as follows.

1. Exceptional vertices do not affect the nonvertical
   polynomial or critical-value exclusion. The preimage
   of each such vertex under the transverse polynomial
   gradient has real codimension at least two by
   [the corner lemma](E8_ALL_COMPETITOR.md). One can fill
   holes in the closure before invoking the harmonic
   boundary obstruction there.
2. The [independent restricted-operator calculation](E8_ALL_COMPETITOR_JETS_REVIEW.md)
   suffices for a nonzero quadratic. The surviving terms
   for a zero quadratic start with degree four by
   [the fourth moments](E8_ALL_MOMENTS.md). The pure radial
   case uses sign transfer with the
   [low-degree test](E8_ALL_QUARTIC.md).
3. For the nonradial case, degrees \(4,6,8,10\) use that
   same low-degree test. All larger degrees use either
   the [surviving even part](E8_ALL_COMPETITOR_QUARTIC.md)
   or [pure odd argument](E8_ALL_ODD_QUARTIC.md). The mixed
   parity case belongs to the first of those two because
   the odd part and its gradient vanish with two zero
   coordinates. The possible coordinate factor in a pure
   odd leading term is treated by the
   [full axis calculation](E8_ALL_AXIS_CONTACT.md).

Those inputs are needed only for the strict height inequality.
They make no assumption that all critical points in the
specialized fiber are regular, or that two different
characters have the same corner ratios.

At equality let \(P\) be the competing potential's derivative
along the prescribed normal after stripping the top monomial.
Its order is one by matching the target. The stationary
equations give \(xP_x=a'P,\ yP_y=b'P\), holding the normal
fixed during differentiation. Since each coefficient of \(P\)
is bounded and the letters have nonnegative order, \(u,w\le1\).
Thus \(A=h\le A'\le A\), and positivity forces \(u=w=1\).
Matching the line and the height now gives the same two
exponents, up to a simultaneous opposite vertex. At opposition
both simple evaluations on the normal and the leading vertex
evaluation negate. Positivity of the two first-layer masses
leaves unchanged the leading signs of the two small letters.
The top monomial has the same sign by integrality, whereas
the target direction has reversed. This contradicts positive
scales. At an open octagonal vertex there is no residual
signed permutation of the last two coordinates preserving
the vertex. One can therefore use the original D6 coordinates
on both sides without a diagram twist.

### Explicit coefficient of the reconstructed graph

Write \(x=t^{-\beta},y=t^{-\gamma}\) and
\[
   \chi=x^{-a}y^{-b}H_0(z)
       (1+xU_1(z)+yU_8(z)+O((x,y)^2)).
\]
The positive ratios here are the actual first layers of
[the D6 comparison](WALL_E8_JOINT.md), §1. Their real values
at zero are positive even for inactive end labels. Let \(R\)
be the \(\beta\)-component of \(F\) divided by \(a\), \(w\)
the \(\gamma\)-component divided by \(bR\) minus one, and
\(\xi\) the transverse output divided by \(R\). Put
\(X=xU_1/a,\ T=yU_8/b\). Direct differentiation gives
\[
    w=X-T+O((x,y)^2),\qquad
    \xi=\nabla\log H_0(z)+O(x,y).
\]
Taking the determinant in \((\log R,w,\xi)\) in log letters
gives the first-order equation \(aT+bX=0\). Cross terms
from the transverse block are of higher order since the
leading transverse block is invertible and \(w\) has zero
constant term. Thus \(X\sim aw/A,\ T\sim-bw/A\) as germs
with \(\xi\) free. In particular
\[
  \left.w^A R\right|_{w=0}
    = \frac{(-1)^b A^A}{a^{2a} b^{2b}}
       \frac{H_0(z)U_1(z)^a U_8(z)^b}{c},
      \qquad \nabla\log H_0(z)=\xi .
\]
The powers of \(a,b\) include the normalization of both
plane outputs. No scale occurs inside \(\xi\).

At the matching competitor the critical inverse is again an
ordinary fold, so the completed image germs agree by §2.
The common center has \(w(\epsilon)\) of order one and
\(\xi=0\). For each transverse Taylor coefficient of the
difference of \(w^A R\), substitution of \(w(\epsilon)\)
gives zero. A nonzero power series in \(w\) with constant
coefficients cannot do so, by its lowest order. This proves
equality of the displayed limiting germs.

The retained log gradient maps the real Cartan onto the
interior of the full weight polytope. The two limiting
functions agree on the intersection of their convex
interiors by analytic continuation. If the polytopes differed,
some open set of rays from the origin would hit one boundary
strictly inside the other. Indeed the radial functions of
full-dimensional polytopes containing zero in their interiors
are continuous. Choose one such ray away from the finitely
many possible exceptional vertices. Divergence on that ray
is impossible for the other analytic function. Thus the two
polytopes coincide. Their unique dominant vertex recovers
\(\mu\), and the orthogonal plane projection recovers the
rest of \(\lambda\). The common nonzero coefficient recovers
\(c\). The unique small plane solution of the stationary
equations at the given normal is then the original section,
which had been removed.

## 4. Checking the other rows of the sign matrix

The [end analysis](E8_ALL_ENDS.md) and its
[second calculation](E8_ALL_ENDS_REVIEW.md) handle the three
supports with \(\mu=0\). In particular an ordering by the
inner height across **all** families is unnecessary.

* At an inner selected corner, a matching octagonal end vertex
  gives the wrong transverse curvature order. Equal-growth
  edges at an unrestricted end height are excluded by the
  squarefree opposite-vertex path on the full seven-coordinate
  edge polynomial. Both checks use the dominating incidence
  of §2. Larger-growth edges are excluded by D7 and E7
  multiplicities on these particular ends.
* Next order all \(p\omega_1+q\omega_8\) with \(p>0\) by
  decreasing \(6p+4q\) when \(q>0\), or \(4p\) when \(q=0\).
  The second height is in the orthogonal square letters.
  The same two stationary inequalities apply to an equal-height
  competitor of no greater height in its own letters. In
  particular a chamber wall cannot give a missing extra
  competitor at a square vertex. For an unrestricted
  highest-root ray competitor use the transverse curvature
  test. Once its transverse moment vanishes, the stationary
  radial equation gives a rational angular letter, excluded
  by the monic integral polynomial with constant one.
* Finally take \(q\omega_8\) in decreasing \(q\), keeping the
  real structure of §2 with one circle letter. The first
  output and projective departure force equal \(q\), and the
  absolute leading ratio determines \(c\). The opposite
  imaginary choice combined with the negative real radial
  letter agrees at leading order and must be checked. The
  next coefficient divided by \(P'(\mathrm i)\) is
  \(8/3-8\) for \(q=1\), and \(32(4q-1)/(2q)^2\) otherwise.
  It is nonzero, so only the original section remains.

Consequently even a list containing distinct scales on a
single representation is covered. The parity exclusion
applied to the marked prime by itself shows that its degree
over \(B\) is odd, since its generic ramification index is
two. Applied to all contributing components, it gives odd
meridian sign on the selected entry and even signs on
every later entry. Two such selected branch divisors cannot
coincide, since meridians about general points of the same
irreducible divisor have the same sign vector. This conclusion
does not preclude an even contribution from another entry on
that divisor.

## 5. From signs to all permutations

The [ray review](WALL_E_REVIEW.md), [simple theorem](WALL_FACE_SIEVE.md)
and [mixed argument](E8_ALL_BRANCH.md) with its prime and width
inputs give individual symmetric groups on the ordered base.
The numbers of sheets are at least 240 by the facet estimate
in the ray review. Restricting to a common open preserves
these projections. The triangular meridians generate the
full product of signs by linear algebra over \(\mathbb F_2\).

For an independent group check, project the joint group to
the first \(m-1\) factors. Inductively this gives their product.
A proper subdirect subgroup with the last symmetric group
would identify a common nontrivial quotient by Goursat's
lemma. Every nontrivial quotient of the last symmetric
group here has a sign quotient. The resulting last sign
would be a character of the first product, hence a product
of its signs. This contradicts triangular independence.
Thus the whole product acts. Exact repetitions carry the
diagonal action with the natural identification of sheets.

The simultaneous Weyl quotient has the same full group.
Over the free Weyl open its marked pullback gives the ordered
problem, so no subgroup larger than the product on labelled
factors is available. For the Lie target, equivariance forces
every inverse to centralize the regular semisimple value.
Conjugating identifies the inverse on this open with the
pullback of the simultaneous quotient. The generic orbit
\(G/T\) is geometrically integral, so the target field
extension is regular and does not shrink the finite geometric
splitting group. This verifies the transfer in this
center-free case directly, as in
[the general transfer argument](UNIFORM_MONODROMY_TRANSFER.md).

The audit checks the assembly of these implications. It does
not assert that every mixed determinant is irreducible, that
a general critical value has one critical lift, or that the
symmetric degree is given by a new closed formula.
