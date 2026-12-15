# Two growing labels in F4, including every proportional direction

## Result

Take the original Springer–Cayley map on complex \(F_4\) attached to
a nonzero irreducible dominant weight. Fix any bound for its third
largest ordinary Dynkin label. Outside a finite set depending on
that bound, the geometric monodromy on **actual inverse points**
is the full symmetric group, over the ordered Cartan, simultaneous
quotient and Lie algebra bases. There are no central lifts in F4.

More generally take a rational affine space of weights as in the
[E sparse theorem](WALL_FIELD_SPARSE.md). If each varying coordinate
is covered by a nonnegative direction on at most two nodes in its
direction space, possible exceptions lie in finitely many proper
rational affine subspaces. In particular on each three-label wall
of F4 only **finitely many rational affine lines** can still support
infinitely many failures. On such a line all three labels must grow
proportionally. These are ineffective statements. For single fundamental
rays we have the stronger exact results on [ends](WALL_FOLD_F4_END_SYMMETRIC.md)
and [inner nodes](WALL_FOLD_F4_INNER_SYMMETRIC.md). The strict case
was already [settled](IRREDUCIBLE_MONODROMY_CLASSIFICATION.md).

This is a project deduction. Published inputs include the
[Kostant–Michor map](https://arxiv.org/abs/math/0109066), the
[Rogers weight formula](https://arxiv.org/abs/1701.01538) and
the Weyl character formula. We prove an auxiliary irreducibility
theorem using two different leading matrices near a root pole.
The second retains two regular terms that disappear from the first.
It is important for proportional growth, where artificially varying
the two phases separately would change the problem.

## 1. Reduction and scope

Use precisely the notation and proof of the
[sparse theorem](WALL_FIELD_SPARSE.md), with these changes.

* For a direction on one node use the F4 proof in the
  [shifted theorem](WALL_SHIFTED_RAYS.md). For two nodes we establish
  the three required unrestricted assertions below, for **every**
  dominant background. Thus the specialization at each actual index
  in the sparse proof is legitimate, including when other labels vary.
* The uniqueness of the factor receiving all positive phase widths
  works without any simply laced hypothesis. Indeed if directions
  \(\sigma,\tau\) had different owners, the simultaneous projection
  of \(\Delta\) onto them would be a Cartesian product by Minkowski
  addition. But its vertices all come from the simultaneous Weyl
  orbit of \((\sigma,\tau)\), hence have fixed inner product. The
  two individual orbits span and average to zero, so their full
  product cannot have this property. Once every lifted ordinary
  edge belongs to one factor, the connected graph on all vertices
  finishes the argument as there.
* Ignore every binomial prime of the actual critical determinant,
  counting multiplicity. Their **combined** width is bounded by
  the [binomial theorem](WALL_F4_BINOMIAL.md) on the walls. We can
  restrict to walls by the strict result. Apply the log tangent
  argument to the other selected primes. It works also against a
  competing binomial prime. At a root mirror use the regularized
  gradient in Section 5 of the shifted proof, applying the normal
  substitution simultaneously to all powers. On the second side
  all those normal coordinates are constant on the smallest coset
  and the replacement represents the actual tangential derivatives.
  The kernel of projection of the minimal joint coset to the second
  side is zero in the tangent by conormal independence on the first.
  Both ambient dimensions here are the same. Thus both projections
  are onto and finite, ruling out a binomial competitor (its normal
  is a root from a fixed list). This comparison is for **one weight**.
* The rational graph on logarithmic tangents therefore again acts
  by one matrix \(B\) in all copies, and its transpose preserves
  the projected polytope. To check the homothety scalar is one
  use an ordinary edge as in the sparse proof. Here is an alternative
  justification of the edge independence of \(G_v,G_w\) needed
  there. Their leading contractions with \(y\) agree and are nonzero.
  Different mirror lists give different leading vectors by poles.
  For identical lists their first corrections differ by a nonzero
  multiple of the edge root, while the leading vector cannot be
  parallel to this fixed root by spanning. Thus the leading target
  on the edge cannot vanish at a torus root.
  Summing the outer squares of the projected edge vectors gives a
  scalar positive matrix by irreducibility. Hence \(B^*\) is orthogonal.
  It preserves root lines and cannot exchange lengths. Indeed it
  is rational in root coordinates, whereas the root lengths have
  ratio \(\sqrt2\). Even if just one length occurs among the edges
  it then preserves all roots of that length. In F4 this suffices
  for both. In the standard model the long roots are \(\pm e_i\pm e_j\).
  The short ones are the unit vectors in the dual of their lattice.
  Conversely the short lattice is generated by the \(e_i\) and a
  half sum, and the long roots are the shortest nonzero vectors of
  its dual. This proves preservation of the character lattice.
* As in the sparse proof, equality of targets along the phase divisor
  now holds on a translated graph on the original tori and extends
  identically by the determinant width. The graph acts as a deck
  transformation after power substitution. The [deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md)
  makes it trivial. All selected meridians thus give actual swaps.
  The discarded width is bounded and [adjunction](WALL_ADJUNCTION.md)
  proves symmetry. The affine-subspace induction is the one in
  the sparse theorem.

## 2. The auxiliary two-node problem

Write the two active direction nodes as \(i,j\), the direction as
\(\sigma=a\omega_i+b\omega_j\) with arbitrary positive integers,
and \(V\) for its free phase torus. Use \(x\) for the coefficient
torus, \(I\) for the **other** nodes, and \(\lambda\) for an arbitrary
dominant background. Over an algebraically closed characteristic-zero
constant field \(k\) we consider the log gradient and log Hessian in
\(x\), with phases held fixed, of
\[
       \Psi=\sum_{v\in W\sigma} f_v(x)V^v,\qquad
       f_\sigma=h_\lambda(x)\prod_{\beta\in R^+\setminus R_I^+}
                                           (1-x^{-\beta})^{-1}.
\]
Here \(h_\lambda\) is the full Levi character and the other
coefficients are the Weyl translates. Write \(G_v,C_v\) for the
first two log derivatives divided by \(f_v\). We need

1. irreducibility of the Hessian determinant in the Laurent phase
   ring over \(k(x)\), up to units,
2. nonvanishing of the third derivative along the kernel line at a
   general determinant zero,
3. nonzero pairing there of the kernel with the gradient.

The phase polytope is \(4\operatorname{conv} W\sigma\). At
\(x=\exp(\epsilon y)\), put \(B_v=w(R^+\setminus R_I^+)\) for
\(v=w\sigma\), \(N=|B_v|\) and \(P_v=\prod_{\beta\in B_v}\beta(y)^{-1}\).
Write \(g_v,H_v,Q_v\) for its first, second and third **ordinary**
derivatives divided by \(P_v\), with \(Q_v(n)\) denoting the cubic
contraction. After uniform rescaling the vertex Hessian becomes
\[
 P_v[H_v+\epsilon\{t_v(y)H_v+g_v t_v^t+t_v g_v^t\}
                  +O(\epsilon^2)],                                 \tag{1}
\]
where \(t_v=w\tau\) and \(\tau\) is the \(W_I\) average of
\(\lambda+\rho\), positive on the two active nodes and supported
there. These facts, including invertibility by real positivity,
are the [identity expansion](WALL_SHIFTED_RAYS.md).
In particular
\[
 C_v^{-1}G_v=-\epsilon y/(N+1)+
   \epsilon^2 H_v^{-1}t_v/(N+1)\pmod{\epsilon^2 k y,\epsilon^3}.
\]
The correction here is understood over the field of \(y\). In each
case the tests below verify injectivity on the two-dimensional space
of \(\tau\)'s of a difference \(H_v^{-1}t_v-H_w^{-1}t_w\bmod y\).
So the inverse-gradient vectors do not all coincide. Given (1) of
the numbered requirements, this proves requirement 3 by adjugate
divisibility. Indeed multiplying the gradient by the adjugate and
dividing by the determinant would otherwise give a Laurent vector
constant in phase by the Newton bound. Multiplying through and
comparing vertices contradicts the difference test.

Throughout, irreducibility in an initial calculation with all stated
vertex coefficients nonzero passes upwards when the entire Newton
width is retained. This follows by reducing any factorization after
normalizing valuations. Newton widths can only decrease on reduction
and are additive. The same reasoning in a face ties the contributions
along all its edges to one factor. A nonzero cubic test at a simple
initial determinant zero passes upwards as well. One can lift that
zero, retaining other units generic, by the implicit function theorem.
Equivalently use polynomial tests on every adjugate column, which
would vanish on all such lifts if requirement 2 failed. All roots
and reductions here use exact field operations.

## 3. Nonadjacent nodes

For each nonadjacent pair the simple two-node face is a rectangle.
In the letters \(X=V^{-a\alpha_i},Z=V^{-b\alpha_j}\), write \(d_v\)
for \(1,X,Z,XZ\) on the vertices \(1,s_i,s_j,s_i s_j\) acting on
\(\sigma\). Up to common units the limiting face determinant is
\[
               F=\det\sum d_v P_v H_v .
\]
Here and below numerical assertions refer to the [rectangle tests](tools/check_wall_f4_phase.py).

* For \(14\) it is geometrically irreducible of bidegree \((4,4)\).
* For \(13,24\) it has the two geometrically irreducible factors
  \(S=\sum d_v P_v\) and \(F/S\), of bidegrees \((1,1),(3,3)\).
  To see divisibility, let \(D\) be the product of all positive
  root forms. The four polynomials \(D P_v\) are, up to Weyl signs,
  products of the two transformed inactive simple forms. One inactive
  node touches both active ones, and the other touches just one.
  Temporarily order \(i,j\) so the latter touches \(j\). In the
  \(y\)-variables their signed sum with weights \(d_v\) is a quadratic
  \(P\) in at most **three** linear forms over \(k(X,Z)\). Indeed
  the form at the shared node changes by adding multiples of
  \(\alpha_i,\alpha_j\), independently, and the other changes by
  adding a multiple of \(\alpha_j\). Summation in \(X\) combines
  the shared form and \(\alpha_i\) into one form, leaving just the
  other form and \(\alpha_j\). At \(P=0\) the Hessian of \(P/D\)
  kills a vector. For detail take a nonzero constant direction \(u\)
  killing those three forms. If \(A=D_y^2(P/D)\) here denotes the
  ordinary Hessian, then \(Au=-(\partial_u\log D)\nabla(P/D)\)
  at \(P=0\), while \(Ay=-(N+1)\nabla(P/D)\) by homogeneity.
  These directions are independent generically there, hence the
  determinant vanishes. For example \(u\) kills \(\alpha_j\) and
  generic \(y\) does not. This proves divisibility since \(S=P/D\)
  is irreducible by the two-by-two coefficient test.
* For these last two pairs the two factors necessarily join after
  allowing the first correction in (1). At a transverse intersection
  of the factors with a matrix of corank one and kernel vector \(n\),
  the determinant variation there is proportional to
  \[
                 \sum d_v P_v\, t_v(n)g_v(n).
  \]
  Indeed the \(t_v(y)\) term is a scalar and a change of the two
  letters, by commutation of the two reflections, hence contributes
  zero at the intersection. The tests find two such intersections
  giving independent functionals on \(\tau\). They lift by transverse
  intersection, so the independence holds for generic \(y\) in
  characteristic zero. One first-order variation is therefore nonzero.
  A splitting over \(k(y)((\epsilon))\) would reduce to the two
  factors and its linear correction would vanish at their intersection.
  This excludes splitting. Even geometric splitting is impossible.
  Over a finite ramified extension one can normalize factors by
  their vertex coefficients. Each reduction would still have to take
  one of the two distinct absolutely irreducible factors. No Galois
  operation permutes these reductions since the degrees distinguish
  them, so the normalized factors would descend. Thus the unpowered
  rectangle is absolutely irreducible.
* In all three rectangles each coordinate zero edge has a simple
  nonzero root. Hence on the normalized curve there are places with
  orders \((1,0),(0,1)\) of \(X,Z\). The simple roots persist under
  deformation. Extracting arbitrary roots of \(X,Z\) therefore
  retains irreducibility by Kummer theory. Indeed no product of
  powers is an \(m\)-th power unless both exponents are multiples
  of \(m\). Also a smooth torus zero of \(F\) with nonzero cubic
  is certified, giving requirement 2 once the edges propagate.

The resulting one-factor assignment on every translated rectangle
ties all edges incident at a vertex. An inactive reflection either
fixes one of the chosen edges (use the translated rectangle sharing
that edge) or touches both nodes. In the latter case one of the
bonds to it is single, so its translate of the corresponding edge
is tied by a triangular face. Indeed edge fractions of any summand
agree around a triangle by closure. The inactive stabilizer is
generated by these reflections. Applying this argument at each
vertex and using connectivity gives irreducibility, as required.

The rectangle checker specializes \(y\) modulo 257. It verifies
that the proposed large factor has primitive coefficients in one
letter and an irreducible specialization of full degree in the
other. Hence it is irreducible over the prime field. A smooth
rational point gives geometric irreducibility by Galois transitivity
on components. All bidegrees survive so these assertions lift to
generic \(y\). The same check uses actual adjugate columns and
normalized reciprocal-product cubic derivatives.

## 4. Adjacent nodes and the second polygon at the pole

Use the following orientations \((i,j,k)=(2,1,3),(3,4,2),(2,3,1)\).
Expose the rank-two phase polygon on \(i,j\), and approach the
coefficient mirror \(x^{\alpha_k}=1\) with normal parameter
\(h=\log x^{\alpha_k}\). Use ordinary tangent coordinates in the
Lie algebra of the mirror. They can be taken from the other three
simple roots, since F4 has trivial fundamental group of the adjoint
root datum. Exactly the terms at \(\sigma,s_j\sigma\) are regular.
Indeed in this rank-two orbit the mirror root pairs to zero precisely
at vertices of deficit zero at \(i\), by its one attachment.
All other terms have simple poles there. The generic nonzero leading
terms follow from the positive Levi dimension near the identity.

Multiply by \(h\), and multiply the normal Hessian row and column
each by \(h\). Take the reduction. A pole term has normalized
matrix
\[
     \begin{pmatrix}2&-g^t\\-g&L\end{pmatrix}
\]
where \(g,L\) are the normalized tangential log derivatives of its
residue. Next let the mirror point approach the identity as
\(\exp(\epsilon y)\), \(y\) tangential. Scale the three tangential
rows and columns by \(\epsilon\). Up to common scalar the limit at
a pole vertex \(v\) is
\[
 M_v=A_v\begin{pmatrix}2&-g_v^t\\-g_v&L_v\end{pmatrix}.           \tag{2}
\]
Now \(A_v\) is the product of reciprocals of the root forms from
\(B_v\) projected to the mirror, dropping the pole root but
retaining its sign. \(g_v,L_v\) are the normalized ordinary first
and second derivatives of \(A_v\). This uses the leading term of
the *residue*. Its degree is \(1-N\). The matrices are nonsingular
by the common-vector calculation in the [E chord argument](WALL_FIELD_ADJACENT.md).
In particular the reduced phase polytope is four times the polygon
of the surviving vertices.

The closest pole vertices to the deleted side are
\(v=s_i\sigma,\ w=s_j s_i\sigma\), of common \(i\)-deficit \(a\).
They give a new long edge parallel to \(\alpha_j\). Its length in
root units is \(l=b-a C_{ji}>s=b\), with Cartan rows indexed by
coroots. Put \(z=V^{-\alpha_j}\). We show that **all** factors along
this long edge are taken by the same original determinant factor,
even though (2) on this edge has a common scalar summand.

Set \(V^{-\alpha_i}=h^{1/a}/u\) and reduce again from the original
polygon, allowing a root of the parameter. Divide out the common
vertex monomial and powers of \(h\), keeping the same row and
column scalings. The two regular terms now survive alongside the
two closest pole terms. All farther terms disappear. The regular
matrices have zero normal row and column in this limit. On the
mirror scale \(u\) further by \(\epsilon^{1/a}\) before taking
the homogeneous limit. Indeed a regular tangential Hessian after
row and column scaling has common order \(-N\), one lower than
the polar one. Up to units the determinant is thus
\[
     D(z,u^a),\qquad
     D(z,t)=\det\left[M_v+z^l M_w+
        t\begin{pmatrix}0&0\\0&E+z^s B\end{pmatrix}\right],        \tag{3}
\]
where \(E,B\) are the ordinary tangential Hessians of the two
regular reciprocal products on the mirror. All root signs are
kept. This is cubic in \(t\). The next section proves that it
remains irreducible over \(k(y)\) in Laurent \(z,u\).

We explain precisely how this second limit controls the first.
Alternatively introduce \(\epsilon\) **after** taking the \(h\)
initial with variable \(u\). At \(u=0\) the latter has the entire
long edge as constant coefficient. Its degree in \(u\) is at most
\(3a\) since the normal row needs a pole term. The \(\epsilon\)
reduction retains this degree and the \(z\) width \(4l\) (all
exponents are in \([0,4l]\) by (3)). Thus its irreducibility lifts
to the \(h\) initial. Reducing with \(h\) while leaving both
original phase variables fixed gives instead the first polygon
above. Its initial at minimum \(i\)-deficit and the initial at
minimum \(u\)-degree of the second polygon coincide on the long
edge. This holds factor by factor up to units. Indeed in the
coordinates (normal valuation, \(i\)-deficit) the two ordered
minimizations expose the same point of the lower hull, as just
computed for the product. The weight-one normal valuation is
modified by adding deficit divided by \(a\) in the second case,
and the final tie is broken in favor of the **larger** deficit.
At either exposure each factor has the same minimizing pair,
by uniqueness in Minkowski addition of an exposed point. The
remaining coefficients in \(z\) multiply. Hence only one original
factor contributes on the long edge, with multiplicity one.

For a single bond the first polygon is the trapezoid of the E
chord proof. Its long base receives positive length from every
nonpoint summand, by closing the sides. Width in the coroot
direction \(\alpha_j^\vee\) is retained from the original hexagon,
and no original edge is perpendicular to that measurement. Thus
only one factor receives any edges of that hexagon.

For the double bond use coordinates with simple roots
\(e_1-e_2,e_2\). The original vertices are signed permutations
of \((A,B_0)=(a+b/2,b/2)\). The first reduction deletes
\((A,\pm B_0)\). The remaining hexagon retains the full vertical
width. Its right vertical edge is the long edge. Every summand
of positive vertical width contributes to it. Indeed orient that
edge upwards. All other edges are horizontal or run downwards,
and the directed edges of each summand close. So every nonhorizontal
original edge belongs to the same factor. This includes both
simple edges at \((A,B_0)\). In all orientations each inactive
generator fixes at least one of the two simple edges, so the
translated-face argument from Section 3 applies again. This proves
irreducibility of the entire phase determinant given (3).

## 5. Why the second polynomial is irreducible

Use the [transition checker](tools/check_wall_f4_transition.py).
First the constant term factors over \(k(y)[z]\) up to units as
\[
              (1+c z^l)\det(L_v+c z^l L_w),
                  \qquad c=A_w/A_v.                               \tag{4}
\]
Indeed \(e=(1,-y/N)\) is taken by both normalized pole matrices
to \(((N+1)/N,0)\). The first factor is irreducible since \(c\)
has order \(1\) or \(-1\) at a linear form. The second is irreducible
of degree \(3l\). Here are details of that finite test.

* Over \(\mathbb Q(y)\) the cubic \(\det(L_v+q L_w)\) has group
  \(S_3\), by specializations modulo 257 with factor degrees
  \(3\) and \(1,2\), respectively. Its discriminant takes both
  nonzero square classes at the same prime. Thus it cannot be
  constant times a square of a rational function. Indeed such
  a representation over algebraically closed constants would
  already be of that form over the rationals by unique factorization.
  Taking the Gauss valuation gives the same property for the
  nonzero reduction, inconsistent with the two witnesses. So
  geometric monodromy, a normal subgroup, contains an odd element
  and equals \(S_3\). The argument works with any independent
  variables and good evaluation points at one prime. It explains
  the arithmetic criterion for cubics used below as well. The
  modular factorizations give the stated permutations by specialization
  at simple roots and ordinary Frobenius, or by lifting the
  evaluations to rational points and using the unramified cycle test.
* A second test gives \(L_v\) of corank one and \(L_w\) invertible,
  with \(n^tL_w n\) and the normalized third derivative of \(A_v\)
  on the kernel \(n\) both nonzero, away from all denominators.
  Thus the determinant at zero parameter has a simple zero as
  \(y\) varies (differentiate in direction \(n\)). It lifts to
  characteristic zero at a smooth point, giving an order-one place
  of \(q/c\) in the cubic root field. Hence adjoining an \(l\)-th
  root has degree \(l\). This proves the claim for all powers.
* The cubic derivative is nonzero also on the combined pole
  pencil at a simple root, checked using the two reciprocal products.
  Equivalently use the preceding simple-zero test and openness.
  In (2) the kernel at a tangential cubic root has zero normal
  coordinate by the direct sum, since the scalar root is distinct.
  The normalized tangential third derivatives are exactly the
  homogeneous limits of the correspondingly scaled actual ones.
  Consequently this test proves requirement 2 by lifting first on
  the long edge, then the polygon and the full phase equation.

No factor of (4) divides all coefficients in \(t\). The cubic
coefficient is proportional to \((1+c z^l)\det(E+z^s B)\).
The second factor of (4) cannot divide it by degree and coprimality.
Modulo the first factor of (4), the quadratic coefficient is up to
a unit
\[
             (g_v-g_w)^t\operatorname{adj}(E+z^s B)(g_v-g_w).
\]
As a polynomial in \(z^s\) its constant and linear coefficients
are both nonzero by the tests. If \(l/\gcd(l,s)>2\), it cannot
vanish at every root of the binomial by degree. In the remaining
case the two opposite values exclude vanishing by the linear
coefficient.

It remains to prove the cubic \(D(z,t)\) irreducible in \(t\)
over \(k(y,z)\). This is done below. Then (3) is irreducible also
after replacing \(t\) by \(u^a\). Indeed on its curve the parameter
\(t\) has an order-one zero over a simple nonzero root of (4), by
implicit solution for \(z\) there. Eisenstein at this place suffices.

### Single bond

Here \(B=-E\). Reflection at \(j\) fixes every inactive root, so
the two regular reciprocal products are negatives by alternation.
Absorb \(1-z^s\) into \(t\). Already at \(z^l=1\) the cubic has
full degree and is geometrically irreducible in the mirror variables
by the arithmetic cubic test above. A monic factorization over
\(k(y,z)\) would specialize by integrality without losing degrees.

### Double bond

The following bounded-degree argument makes the proof uniform in
the two exponents. Write \(U=z^l,V=z^s\) temporarily as two
parameters in (3), and take the affine chart \(y=(1,y_2,y_3)\).
This suffices by homogeneity and rescaling the cubic variable.
Over \(k(y_2,y_3)\) with \(U,V\) fixed constants, use the following
[modular tests](tools/check_wall_f4_mod.py).

For each prime
\[
            d=5,7,11,13,17,19,23,29,31,37
\]
take a good prime \(p>100\) congruent to one modulo \(d\), as
specified in the checker. With \(g\) of order \(d\) in the residue
field, the two Frobenius tests succeed at all
\[
      (U,V)=(g,g^b),\quad 0\le b<d,\ b\ne1,\qquad (1,g).
\]
They use the **same pair** at each of its two test points. In
particular for any integer powers \(L=l/\gcd(l,s),S=s/\gcd(l,s)\)
with \(d\nmid L-S\), choose a root of unity \(z_0\) whose
powers \(z_0^l,z_0^s\) reduce to such a pair, allowing order
\(d\gcd(l,s)\) for \(z_0\) when necessary. More precisely choose
\(z_0^{\gcd(l,s)}\) of order \(d\), choosing the reduction of this
last root so the first nonzero exponent modulo \(d\) gives \(g\).
The test for the cubic uses coefficients in the \(d\)-th cyclotomic
field, with a place of residue field \(\mathbb F_p\) at that
chosen root. The same discriminant argument proves geometric
irreducibility over the mirror variables. Specialization then
settles the proposed \(l,s\).

For clarity about the unbounded exponents, here is a degree bound
which only uses existence of a minor. It does not require computing
a huge matrix. Clear all mirror denominators in the matrix of (3)
using the cube of the product of at most 24 projected
root forms **counted with their original multiplicities**, omitting
zeros. This clears the reciprocal products and their first two
derivatives. The four coefficients \(c_i\) of the determinant in
\(t\) thus have degrees at most 288 in the two free \(y\)'s and
four in \(U,V\). Replace the cubic by the monic polynomial
\[
       R(T)=T^3+c_2 T^2+c_3 c_1 T+c_3^2 c_0 .
\]
The bounds are now 864 and 12. Its discriminant \(D_0\) has bounds
3456 and 48.

In the separable cubic algebra look for horizontal elements for
both ordinary \(y\)-derivatives, of the form
\[
   H/D_0,\qquad \deg_T H\le2,\qquad \deg_y H\le5184.
\]
The unknowns are the coefficients of \(H\). Clear denominators by
requiring, modulo the monic \(R\), for each derivative denoted by
subscript \(i\),
\[
  (H_i R_T-H_T R_i)D_0-H R_T(D_0)_i=0 .
\]
This is a linear system with fewer than \(3\cdot5200^2\) columns
and parameter degrees below 200, by direct multiplication and monic
reduction from \(T\)-degree at most four.

Over algebraically closed constants, irreducibility implies that
the only horizontal elements are constants, by separability of
the function field. Conversely, if there is a rational root \(r_0\),
it is polynomial by normality, of degree at most 864 in \(y\) by
comparing highest degrees. Its idempotent
\[
          \frac{R(T)/(T-r_0)}{R'(r_0)}
\]
is horizontal and belongs to the indicated ansatz. Indeed
\(D_0/R'(r_0)=R'(r_0)(r_1-r_2)^2\) for the remaining roots.
Their squared difference is polynomial of degree at most 1728
by the symmetric equations, and the stated bound follows by
multiplication. This nonconstant algebra element gives a second
independent solution. A reducible cubic always has a rational root.

At one good characteristic-zero specialization from the tests,
the system thus has rank one less than the number of columns.
Some minor of that size is a nonzero polynomial in \(U,V\), of
degree less than \(200\cdot3\cdot5200^2\). Also \(c_3,D_0\) have
some nonzero coefficients of smaller degree. If \(L\) exceeds
this bound, substitution of \(z^l,z^s\) cannot annihilate any of
these polynomials. Distinct monomials could coincide only with a
difference of at least \(L\) in a \(V\)-exponent. The horizontal
kernel still has dimension one over algebraically closed constants
containing \(z\), proving irreducibility. Otherwise some listed
prime does not divide \(L-S\), since their product exceeds the
bound. This finishes the double-bond case and the theorem.

