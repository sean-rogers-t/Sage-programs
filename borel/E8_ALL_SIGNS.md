# Independent signs on all E8 walls

Work over a common ordered complex Cartan with simply connected
E8, roots of square length two, and Bourbaki numbering. Use the
[trace projection](https://arxiv.org/abs/math/0109066) and
[explicit weight formula](https://arxiv.org/abs/1701.01538)
in the form
\[
                        F_{\lambda,c}=D\chi_\lambda/c
\]
on the torus with character lattice \(P=Q\), allowing any
\(c>0\). Here \(\lambda=\sum d_i\omega_i\ne0\) is dominant
integral, the character is irreducible and \(D\) is logarithmic
differentiation. The trace value of \(c\) is the scalar second
moment in a unit direction.

**Theorem (project deduction).** For a finite list of distinct
pairs \((\lambda,c)\), the joint geometric monodromy maps onto
the entire product of their permutation sign groups. In fact
there is a triangular list of meridians. A selected irreducible
nonconical branch for one pair cannot be the selected branch
for another. The theorem neither requires nor proves uniqueness
of the nonconical branch or of a critical inverse.

## 1. Selecting an odd contribution

Retain the D6 on nodes 2 through 7. Call a weight inner if
its retained weight \(\mu\) is nonzero. The plane fixed by
even sign changes on the first six orthonormal coordinates
has a connected fixed torus with projected root basis
\(\beta=(e_8-e_7)/2,\ \gamma=e_7\). The differences of half-roots
under sign pairs give the full D6 root lattice, which is exactly
the kernel of this projection on \(Q\). In this basis the
exponents \(a,b\) of the projected highest weight are rows
1 and 8 of the inverse Cartan matrix applied to the labels.
Explicitly
\[
 a=(4,5,7,10,8,6,4,2)d,\qquad b=(2,3,4,6,5,4,3,2)d .
\]
For inner weights \(a>b>a/2\). The polygon has the eight
signed permutations of the vertex as its vertices, and the
vertex line is neither parallel nor orthogonal to a plane
wall. Order the inner pairs by decreasing \(A=a+b\), breaking
ties arbitrarily. Place all other pairs later, ordered by
[the end-family argument](E8_ALL_ENDS.md), §§5–6.

At each inner vertex use the actual two first layers
\[
 \chi=x^{-a}y^{-b}H_0(z)
       \left(1+xU_1(z)+yU_8(z)+O((x,y)^2)\right)
\]
with \(x=t^{-\beta},y=t^{-\gamma}\) and transverse log
coordinates \(z\). Here \(H_0=\chi_\mu\) and \(H_0 U_i\)
is the character of the tensor with the attached D6 minuscule
module, deleting its top summand if \(d_i=0\), by
[the first-layer computation](WALL_E8_JOINT.md), §1.
Both ratios at zero are strictly positive. For instance when
an end is missing, lower once along the path from any active
retained node to that end. The full D6 Weyl group fixes the
plane and the top has positive definite transverse log Hessian.

Take \(v=v_0+\epsilon v_1\) with
\(\beta(v_0)=b,\ \gamma(v_0)=-a,\ (a\beta+b\gamma)(v_1)=1\).
The [corner calculation](E8_ALL_ENDS.md), §1, gives the unique
small real solution of \(D^2\chi\,v=0\) on this plane,
\[
       x\sim\frac{a\epsilon}{(A-1)b\,U_1(0)},\qquad
       y\sim-\frac{b\epsilon}{(A-1)a\,U_8(0)} .
\]
The kernel is one dimensional and the cubic on it is nonzero,
so this is an ordinary fold. Its target has pole order \(A\),
projective variation of order one, and pairing with the moving
normal of pole order \(A-1\). The latter proves nonconicality.

Apply [weighted specialization](WEYL_PARITY_AUDIT.md) to
the **specified smooth image sheet**. Escape at a divisorial
value is confined to conical loci by
[the logarithmic residue argument](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
At an ordinary general point of this branch the sign exponent
is the sum of \(e-1\) over all critical inverses dominating it,
where \(e\) is the ramification index. This includes other
critical components with arbitrary ramification. The selected
fold has local contribution one. Test any later map for odd
total contribution and the same map for an odd *remaining*
contribution after removing this one section.

In either event the [odd-degree specialization and incidence
argument](E8_HARMONIC_BOUNDARY.md) supplies a real Puiseux
competitor on the fixed plane with this target and prescribed
kernel. To specify the use of that argument on the walls,
discard even weights in the sign sum and take the union of the
remaining generic critical covers with one copy each. Work over
the real constants, with the given positive scales. The marked
ordinary section, when present, splits off over the completed
parameters by étaleness onto its image sheet. The odd set of
remaining points has a sign-stable field factor of odd degree
over the iterated Laurent field. Successive residues preserve
odd degree. An escaping order would give a fixed rational
cocharacter orthogonal to the vertex target, impossible since
its direction varies. Thus the final residue gives an actual
fixed point, real after Puiseux extension. It cannot be the
excluded ordinary section by local uniqueness. Retaining the
dominating incidence gives a repeated divisor in the pullback
of the chosen sheet through this point, even for higher
ramification. Merely solving the kernel equation at a
special point would not suffice.

## 2. An inner competitor of larger growth is impossible

Write \(u,w\ge0\) for the two lowering-letter orders in an
exposing chamber of the competing octagon, and
\(h=a'u+b'w\) for its growth. Its own height is
\(A'=a'+b'\le A\). Pole order forces \(h\ge A\).
If \(h>A\), both letters cannot have positive order since
the top gradient is nonzero. Thus the limiting face is an
edge. Cancellation of the radial and angular leading outputs
requires a multiple zero of the edge character on the real
angular line. Its angular letter is negative by positivity.
We give the dependencies of the exclusion, as two assumptions
in the earlier strictly dominant proof fail on walls.

1. Use [the edge scales](E8_SCALE_SESSION.md), including the
   pin addendum, with the actual positive first-layer ratios.
   The leading target has both radial and angular components
   nonzero. On D7 all nontrivial angular root exponents are
   \(\pm1\), so the regular drift derivative is nonzero.
   On E7 off the pin the only possible zero would require
   \(y+y^{-1}=-17/8\), excluded for a character zero by
   [the 11-adic calculation](E8_E7_PIN.md). At the E7 pin
   use the extra \(2\partial_u/u\) term in the radial
   equation. This avoids any assumption that the shifted
   omitted Dynkin label is at least two.
2. At the main radius the coefficient of the selected graph
   is determined by
   \[
      g(\xi)^A=H_0(z)U_1(z)^a U_8(z)^b,\qquad
                   \xi=\nabla\log H_0(z).
   \]
   The [boundary argument](E8_ALL_COMPETITOR.md) proves
   divergence except possibly at finitely many vertices.
   It also proves that the exceptional vertices cannot spoil
   the polynomial or angular critical-value obstruction.
   Thus [the common reduction](E8_ALL_VERTICAL.md) leaves
   only a transverse repeated divisor in \(Q-g(\nabla H)+g(0)\),
   with invariant initial form. The [restricted E8 operators](E8_ALL_COMPETITOR_JETS.md)
   put \(Q,H\) in explicit spaces of top degree 38. This
   uses the **whole** Weyl numerator.
3. A nonzero quadratic, of either sign, is excluded by the
   [quadratic test](E8_ALL_COMPETITOR_JETS.md) with
   [sign transport](E8_ALL_VERTICAL.md). An independent
   [stronger homogeneous test](E8_ALL_COMPETITOR_JETS_REVIEW.md)
   also treats this case. If the quadratic vanishes, the
   [moment calculation](E8_ALL_MOMENTS.md) forces a nonzero
   quartic. A radial quartic uses the same sign transport
   with the fourth power and [the low-degree test](E8_ALL_QUARTIC.md).
   This step matters because the Hessian can vanish exactly.
4. For a nonradial quartic, put \(l=\operatorname{ord}_0 H\).
   At \(l\le10\) use [the low-degree certificate](E8_ALL_QUARTIC.md).
   Above ten use the [nonzero even part](E8_ALL_COMPETITOR_QUARTIC.md)
   or the two independent arguments for the pure odd part,
   [four coordinates](E8_ALL_ODD_QUARTIC.md) and
   [projective polars](E8_ALL_ODD_POLAR.md).
   In all degrees the only remaining square requires
   \(H_l\) odd, \(Q_{4l-4}=0\), a coordinate hyperplane,
   and a quartic proportional to \(e_2(Y_i^2)\). The
   [stationary-value calculation](E8_ALL_AXIS_CONTACT.md)
   excludes its persistence using nonconstancy of the full
   corner function on the vector axis. No sign propagation
   for an indefinite quartic is used.

This exhausts the larger-growth case. The operator and
quartic calculations are finite in the orders of the local
expansions, with no bound on the two highest weights.

## 3. Equal growth recovers the entire pair

Suppose \(h=A\). Strip the competing leading monomial from
its pairing with \(v\), writing the result as \(P(x',y')\).
Then \(\nu P=1\). The stationary kernel equations give
\(x'P_{x'}=a'P,\ y'P_{y'}=b'P\). The polynomial has bounded
coefficients so \(u,w\le1\), even if one letter is a unit.
Now \(A=h\le A'\le A\) forces \(u=w=1\). Height and leading
line identify the projected vertex up to opposition since
it is in an open chamber. At the opposite vertex the normal
evaluations and the vertex pairing both reverse, so the
small letters have the same leading signs. The integral
monomial has unchanged sign and the gradient reverses,
impossible for positive scales. Thus the exponents \(a,b\)
and chamber agree.

The matching vertex has its own ordinary fold by §1, with
unique small solution for the given normal. Its image germs
must agree with the chosen ones by the dominating incidence.
In the common unscaled target frame let \(R\) be the first
plane component divided by \(a\), take \(w\) now to mean
the ratio of the similarly divided second component to \(R\)
minus one, and use the transverse output divided by \(R\).
Then \(w^A R\) extends to \(w=0\) with value a common
nonzero constant depending on \(a,b\) times \(g(\xi)^A/c\).
This follows by the [two-letter expansion](E8_SCALE_SESSION.md),
equations (1)–(3). The transverse ratio is \(\xi\) on the
limiting face. The graphs agree as germs over the vertex
series field. Comparing each transverse Taylor coefficient
at \(w(\epsilon)\) of order one gives identical limiting
analytic germs at \(\xi=0\).

These two functions extend real analytically over their
respective polytope interiors. If the polytopes differ,
an open set of rays reaches one boundary inside the other.
Choose a ray avoiding the finitely many exceptional vertices.
Divergence on that ray contradicts equality by continuation.
Thus the polytopes coincide. Their unique dominant vertex
recovers \(\mu\). Together with \(a,b\) this gives all eight
labels since the orthogonal projection to the plane and the
retained component determine the weight. The remaining
coefficient identifies \(c\). For the identical pair the
small solution is the excluded section, a contradiction.

## 4. Finish the sign argument

The [end-family result](E8_ALL_ENDS.md), §§2–4, excludes
every end competitor at this inner corner, with no height
restriction. Its §§5–6 then give the remaining triangular
rows, including repeated weights with distinct positive
scales. Thus each selected meridian has odd sign on its own
entry and even sign on every later entry. This proves
surjectivity by triangular elimination over \(\mathbb F_2\).
In particular two selected irreducible branches cannot be
equal, since their general meridians would give equal rows.

There is also a statement about the distinguished **source**
prime. On rays use the [end](WALL_DET_END_RAYS.md) and
[internal](WALL_DET_INTERNAL_RAYS.md) arguments. For simple
and mixed supports the complement to the distinguished prime
can be normalized to a polynomial in the lowering letters
with constant term one by the [simple](WALL_FACE_SIEVE.md)
and [mixed](E8_ALL_VERTEX.md) vertex arguments. At an inner
corner it remains a unit. Give letters 1 and 8 cost one and
the others cost zero. The determinant initial after stripping
the highest monomial has positive value with all letters one,
by its Cauchy–Binet expansion. By multiplicativity the
complement initial has nonzero value there. This is precisely
its value with letters 1 and 8 zero and the others one, the
corner limit. For end weights see §7 of the end argument.
Hence the ordinary fold lies on the distinguished prime.
The same parity argument applied solely to the component
through that fold gives odd generic degree onto its branch.
This last refinement is not required for sign independence.
