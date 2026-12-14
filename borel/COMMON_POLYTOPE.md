# Degrees and simple branching for general characters in a Weyl polytope

## 1. A sufficient lattice condition in every simple type

Work with a simply connected complex simple group, Weyl group
\(W\), weight lattice \(P\) of rank \(r\), and the trace form
and torus coordinates of [the perturbation theorem](COMMON_QUADRATIC_PERTURBATION.md).
Take a full-dimensional \(W\)-invariant lattice polytope
\(\Delta\subset P_\mathbb R\) with the following properties.

1. It contains \(2\omega_j\) for each fundamental weight.
2. For each proper nonempty face \(F\) there is a lattice
   point \(\mu\in F\) for which \(W\mu\cap F=\{\mu\}\).

Take a **common** direct sum \(R\) varying the multiplicities
of all irreducibles with dominant highest weights in \(\Delta\).
Fix finitely many representations \(U_i\) supported on this
polytope, identifying duplicates modulo constants in their
characters. Use the trace-normalized maps of \(U_i\oplus R\).

**Theorem (project deduction).** On a nonempty Zariski open
of these multiplicities, interpreted at nonnegative integral
points, each torus map is finite and has degree
\[
                        N=r!\operatorname{vol}_P(\Delta).
\]
The joint inverse group on actual points is the product of
the \(S_N\)'s on the ordered, quotient and Lie bases. The
reduced ordered affine branch is of degree \(rN\). All
its components are nonconical, and each has one ordinary
fold over its general point, separate from the other maps.
If \(r\ge2\) and \(\Delta\) contains every \(4\omega_j\),
the affine branch for each map is irreducible.

For each facet \(F\) write \(\nu_F\) for the primitive
outward normal in \(\operatorname{Hom}(P,\mathbb Z)\), \(h_F\) for the height and
\[
              n_F=(r-1)!\operatorname{vol}_{P\cap\ker\nu_F}(F),
                       \qquad L=\sum_F n_F .
\]
The height is positive since zero is interior by irreducibility.
A general ordered affine line has connected inverse curve
whose smooth projective model has \(n_F\) poles of order
\(h_F\) for every facet and genus
\[
                         1+\frac{(r-1)N-L}{2}.
\]
These are assertions for a general sum of representations.
An individual irreducible with the same weight polytope
can have a different degree and branch behavior.

The [regular E8 criterion](COMMON_POLYTOPE_E8.md) gives
necessary and sufficient diagram tests for the full-volume
conclusion at any strictly dominant E8 highest vertex.
The [stabilizer criterion](COMMON_POLYTOPE_STABILIZERS_REVIEW.md)
handles regular Weyl polytopes in every type and tracks
the exponent lattice. A [separate extension](COMMON_POLYTOPE_REVIEW.md),
§6, treats large divisible dilations on connected reductive
groups.

## 2. The linear system and its boundary

The span of the allowed irreducible characters is exactly
the Laurent polynomials supported in \(\Delta\) and invariant
under \(W\). The highest orbit has coefficient one, and all
other weights of an irreducible lie in the convex hull of its
highest orbit. Triangularity in dominance order gives the
assertion. This space contains the fundamental characters
\(u_j\) and their squares. Choose an independent complementary
space to these \(2r\) parameters, and regard its coefficients
as fixed extra terms common to all \(U_i\). The proof of
the perturbation theorem works for arbitrary such complex
polynomials. It also works over the algebraic closure of
the complementary parameter field, or one can use the same
dimension argument with those parameters retained. Thus a
nonempty open in the full family has the conclusions there.
The addends \(U_i\) are fixed translations in this linear
space, so any additional general conditions on the individual
characters can be imposed simultaneously.

On each proper face the restricted system contains a single
monomial by condition 2, using its orbit sum. Thus the general
face character has no singular torus zero. Directly, divide
by this monomial and vary the constant freely. The remaining
regular function has finitely many critical values, since on
each irreducible component of its critical locus the
differential vanishes and characteristic zero makes the
function constant. The bad parameters form a constructible
set, with smaller dimension by this fiber bound. This
also handles zero-dimensional faces.

Use the projective normal toric variety of \(\Delta\), its
ample polytope line bundle and the sections \(1,D\Phi\)
for a chosen character \(\Phi\). Suppress the invertible
trace normalization. The toric inputs are the usual
polytope, orbit and section descriptions, as in
[Cox, Little and Schenck, Toric Varieties](https://dacox.people.amherst.edu/toric.html)
and [the face argument](FACE_NONDEGENERACY_CLASSIFICATION.md).
On a proper orbit the first section vanishes. The gradient
sections restrict to the face gradient, so radial contraction
forces the face value to vanish at a common zero, and the
remaining equations force singularity. There are no such
points. The sections therefore give a morphism to projective
\(r\)-space. Its pullback of \(\mathcal O(1)\) is ample, so
its fibers are finite, since otherwise a curve therein
would have degree zero. The degree is the top intersection
of this bundle, \(N\). One can read the leading coefficient
of the Hilbert polynomial directly from the number of
lattice points in the dilates. The affine inverse image is
exactly the torus.

## 3. All affine ramification

We check that no component was lost by using the free torus
in the perturbation argument. Outside a set of codimension at
least two the only nonfree points have stabilizer generated by
a reflection. This follows by taking fixed spaces in the log
tangent representation. A generic point of each such divisor
has local quotient coordinates \(s,z_2,\ldots,z_r\) where
\(s=x_1^2\) for the reflecting log direction and the others
are tangent log coordinates. The global \(u_j\)'s are also
local quotient coordinates. Their differentials span the
cotangent space on the wall. Varying the linear coefficients
in \(u\) makes the normal second derivative nonzero, since
at least one coefficient of \(s\) is nonzero. Holding the
first derivatives in the \(u\)-coordinates fixed by adjusting
the linear terms, independent squares allow addition of an
arbitrary diagonal form in \(du_j\). Choose \(r-1\) independent
restrictions to make the tangential Hessian invertible.
The mixed terms with the reflecting direction vanish by
symmetry. Thus the wall is not a determinant component for
general coefficients, including on translated reflection
components.

All determinant components now meet the free chart. Since the
map is finite their images are divisors. In the universal
critical incidence \(y(v)\ne0\) generically by independence
of \(y,[v]\) in the perturbation proof. Hence at fixed
general parameters every branch has normal pairing nontrivially
with position at its general point. This excludes conical
components by Euler homogeneity. Thus the perturbation theorem
applies to all of them.

For the irreducibility refinement the character space includes
every polynomial of degree at most four in \(u\). Indeed all
its monomial supports lie in the convex hull of the \(W\)-orbits
of the \(4\omega_j\) and zero. For two free points in different
Weyl orbits the first and second derivatives in \(u\) at both
points can be prescribed independently. Put their coordinates
at \((0,0),(1,0)\) in affine coordinates \(X,Z\). Prescribe
the first and second derivatives in \(X\) using a quartic
in \(X\) by cubic Hermite interpolation of its derivative.
Terms linear in \(Z\) times cubics prescribe the transverse
first and mixed second derivatives, and terms quadratic in
\(Z\) times linear functions of \(X\) give both transverse
Hessians. Thus both log Hessians are free by the chain rule.

The incidence of two such critical points over the parameters
is irreducible. Over the open of point pairs the evaluation
of the two symmetric matrices is a surjective vector bundle
map, so locally this is a product with affine space and two
irreducible determinant loci. Irreducibility of singular
symmetric matrices follows for instance from the parameterization
\(AA^{\mathsf T}\) with \(r-1\) columns. The incidence
dominates the parameters since a general critical divisor
has dimension \(r-1>0\). If the generic critical divisor
had more than one **geometric** component, pairs on the
same component and pairs on different components would
give two distinct unions of components in the generic
fiber, both invariant under the absolute Galois group of
the parameter field. Deleting the orbit diagonals removes
none of them by positive dimension. That contradicts the
irreducibility of the total pair incidence. Geometric
irreducibility persists on an open by
[constructibility and spreading](https://stacks.math.columbia.edu/tag/0553).
The closure of the free critical locus accounts for every
critical component. Its image gives the asserted irreducible
affine branch.

## 4. A general affine line

At infinity, lower-dimensional faces miss a general target
direction by dimension. The map from each complete facet
divisor to the target hyperplane at infinity is finite,
of degree \(n_F\) by the same leading Hilbert coefficient.
At general points it is étale in the angular directions.
The source is smooth in the open orbit of the divisor by
primitivity of the normal in the normal toric variety.
The section 1 has order \(h_F\) there. Consequently a
general line has exactly the stated points and orders
at infinity. In local coordinates retaining the angular
targets its radial parameter downstairs is a unit times
the \(h_F\)-th power of a source parameter. In particular
\(\sum h_F n_F=N\), also the pyramid volume formula.

The line inverse is connected by successive Bertini
irreducibility for the base-point-free system with finite
map, restricting until image dimension one. In rank one
the entire compact curve is already the source. On the affine
part choose the line transverse to the branch outside
codimension two. Every ramification point is a single fold,
and the inverse curve is smooth there. The torus log
Jacobian determinant \(J\) has simple zeros precisely at
these folds. Its pole order at each of the indicated points
at infinity is \(rh_F\). Indeed the output coordinates
have a common pole of order \(h_F\) up to a unit in
a local projective frame. Differentiating in one log
normal and \(r-1\) angular directions gives a leading
determinant equal up to a unit to \(h_F\) times the
angular derivative determinant, nonzero by étaleness.
Thus \(J\) has \(rN\) affine zeros on the curve. Each is
over a distinct branch intersection, proving the degree.
Riemann–Hurwitz gives \(2g-2=-2N+rN+N-L\).

## 5. An explicit family and the E8 numbers

Take \(\Delta=\operatorname{conv}W(d\rho)\) for \(\rho\)
half the positive root sum and \(d\ge2\) even. Dominance
gives condition 1 and includes every \(4\omega_j\)
if \(d\ge4\). For condition 2 move an exposing covector
to the closed dominant chamber with zero nodes \(J\).
The face is the convex hull of \(W_J(d\rho)\) with barycenter
\(d(\rho-\rho_J)\), where \(\rho_J\) is the subsystem
half-sum. This point is integral by evenness. Its labels
on \(J\) vanish and the others are positive. All maximizing
members of its Weyl orbit belong to the same \(W_J\)-orbit
by the chamber description, but that orbit is a singleton.
More generally sufficiently large multiples of a full
invariant lattice polytope by multiples of \(|W|\) work,
using the average over \(W_J\) of a maximizing dominant
vertex, integral after this scaling.

For E8 the lattice equals the root lattice. The answer is
\[
  \begin{aligned}
             N&=17\,667\,869\,767\,833\,600\,d^8,\\
             L&=460\,141\,391\,001\,600\,d^7 .
  \end{aligned}
\]
For a subdiagram \(S\) put \(h_i(S)=[\alpha_i]\rho_S\).
Write \(v(S)\) for the normalized volume of
\(\operatorname{conv} W_S\rho_S\) in its own root lattice
divided by \(|W_S|\), allowing rational vertices.
The facet through the top obtained by deleting \(i\) is a
translate of the polytope for \(S-i\). Its primitive normal
measures simple-root coordinate \(i\), with stabilizer
\(W_{S-i}\). Summing pyramids with all translates gives
\[
       v(\varnothing)=1,\qquad
       v(S)=\sum_{i\in S}h_i(S)v(S-i).
\]
Thus for the E8 diagram \(I\) the constants are \(|W|v(I)\)
and \(|W|\sum_i v(I-i)\). The [exact calculation](tools/check_e8_all_polytope.py)
generates the roots by reflections and checks the heights
also by the Cartan equations.

~~~sh
python -B tools/check_e8_all_polytope.py
~~~

These numbers refer to the generic **sum** with the indicated
support allowance. The irreducible \(\chi_{d\rho}\) has a
factorized Weyl numerator. Its [separate degree analysis](RHO_ESCAPE_AND_DEGREE.md)
involves boundary corrections. The generic full-volume
argument does not transfer to that specialization.

## 6. The group and critical divisor even when there is volume loss

**Corollary.** Drop condition 2 of §1, and assume \(r\ge2\)
and \(4\omega_j\in\Delta\) for every \(j\). On a nonempty
parameter open the common sums still have independent full
symmetric groups on their actual inverses. They are also
independent of any fixed finite cover as in
[the perturbation theorem](COMMON_QUADRATIC_PERTURBATION.md),
§7. On the ordered torus each has one irreducible reduced
critical divisor, with irreducible nonconical image closure.
Over its general point there is just one critical inverse,
an ordinary fold. These divisors in the target are distinct
for the different offsets modulo trivial summands.

Indeed the parameter splitting in §2 and the perturbation
proof used no conditions on proper faces. In particular
there is at least one nonconical branch, with an ordinary
fold, for each entry. The reflection-wall calculation in
§3 still excludes every nonfree determinant component.
Apply its two-point incidence proof directly on the free
torus. To dominate the parameter space this incidence
needs only positive dimension of the general critical
locus, which follows from the branch just obtained.
It follows that the critical locus is irreducible. Its
determinant has multiplicity one by the ordinary fold.
Thus it already accounts for the specified nonconical
branch. This argument does not need finiteness to conclude
that its image has codimension one, since one such image
has already been exhibited. At a general point of that
branch no other critical or escaping sheet occurs, by
the perturbation theorem and logarithmic residue.

This holds in particular for every strictly dominant E8
weight polytope, whether or not the [path test](COMMON_POLYTOPE_E8.md)
passes. Here the degrees in the symmetric group factors
are the actual generic degrees. There can be additional
conical exceptional values at infinity. The volume, global
finiteness, branch degree and genus conclusions in §1 have
not been inferred under this weaker hypothesis.
