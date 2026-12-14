# Review of variation on packet subset curves

I checked §§1–9 of [the variation argument](E6_ALL_VARIATION.md),
including the arithmetic reduction, boundedness of translates,
specialization from a family, visibility in the singleton cover,
the Kodaira–Spencer pencil, and transport of the residue forms.
I find no gap for the stated strict range \(d<6m\). Below are
details of the checks and a further consequence. In particular
one can use the argument with a different order of vanishing at
infinity on Lie paths.

## 1. Scope and a Lie consequence

Keep the finite list, pole divisor \(A\) of positive degree \(m\)
on a smooth projective geometrically integral curve \(Y\) over a
number field, base-point-free complete system \(L=\mathcal O_Y(A)\),
and the usual trace-normalized E6 maps. Each result uses a nonempty
Zariski open of paths for this fixed data. On an ordered Cartan
path the claim of [the variation argument](E6_ALL_VARIATION.md)
holds, with the group and constant-field conventions of
[the interpolation theorem](E6_ALL_INTERPOLATION.md).
On a general path in the **full Lie algebra** one has the following
stronger partial conclusion.

**Consequence.** For each geometric subgroup with an intransitive
projection on at least one packet set, its smooth complete coset
curve has only finitely many closed points of degree
\(d<21m\) having unchanged residue field under projection to \(Y\).
Here take the coset cover over any fixed extension of the ground
field containing the forced constants, allowing the common marking.
In particular a specialization outside a finite set in this range
cannot lose transitivity on a packet set. Subgroups transitive on
every packet set require separate bounds. This statement does not
assert full arithmetic specialization through this larger range.

Here is a convenient common formulation. Let \(N\ge6\) be an
integer. Work with singleton and nonempty proper subset curves
\(X_1,X\) for a fixed entry, with \(p\) packets, as in the
variation argument. Write \(f_1,f\) for projection to \(Y\).
The hypotheses needed for its proof with \(d<Nm\) are as follows.

* The ambient singleton cover is rational, with full symmetric
  monodromy, also on general paths. The subset cover comes from
  this permutation representation. The family consists of all
  paths given by sections of \(L\) with values in the chosen target
  vector space.
* There are rational functions \(U_i\) on the ambient singleton
  sheets, conjugate under the packet action. Use
  \(U_I=\sum_{i\in I}U_i\) and a primitive ambient subset function
  \(q_I\), which stays primitive on general paths. On these paths
  the singleton and subset sums give nonzero inclusions and the
  subset function satisfies
  \[
         U f^*: f^*\omega_Y(NA)\hookrightarrow\omega_X,
              \qquad (q)_\infty\le f^*A.                       \tag{1}
  \]
  The functions \(U,q\) must be locally functions of the ambient
  target value and the chosen sheet at ordinary values. Variation
  uses this stronger origin of the functions, in addition to (1).

For \(N=6\) these are exactly the ordered inputs checked in
[the interpolation review](E6_ALL_INTERPOLATION_REVIEW.md), §1.
For \(N=21\) take \(U_i\) from [the Hessian result](E6_ALL_HESSIAN.md),
§1, with fixed trace conventions, and
\(q_I=\sum_{i\in I}\chi(t_i)\). The signs in the numerator and
Weyl denominator cancel. Both functions are therefore ambient
rational functions on the Lie covers on the regular semisimple
open. Their orders, including the reflection double cover, are
those in that result and [the five-form calculation](E6_ALL_SPECTRAL_REVIEW.md),
§2. The character bounds and primitivity are unchanged by the
marking, by the full symmetric packet action and single exchanges.
The ambient singleton field in this case is the function field of
the effective group. Indeed over a regular semisimple target every
inverse commutes with the target by equivariance, hence lies in
its centralizer torus. The packet quotient of that torus divides
by precisely the kernel of the group representation. The resulting
effective group is rational by its open big cell, a product of
two unipotent radicals and a split torus. This checks rationality
without assuming that the ambient *subset* field is rational.

Both cases use the geometric monodromy and generic path inputs of
[the classification](E6_ALL_CLASSIFICATION.md) and
[the path review](E6_ALL_PATH_REVIEW.md), §§1–2. The argument below
audits the variation step conditional on those project results and
(1). It uses the usual classical theorems invoked in the variation
argument, including Mordell–Lang, without re-proving them.

## 2. Arithmetic and the degree bound for translates

A closed point of \(X\) with the same residue field as its image
gives a prime divisor whose geometric support projects injectively.
This uses separability. An infinite sequence can avoid any fixed
finite exceptional locus. For such a divisor \(D\) let \(S=f_*D\).
Surjectivity of evaluations of \(\omega_Y(NA)\) on \(S\) follows
from \(H^0(Y,S-NA)=0\), since \(d<Nm\). At these points (1)
and the unramified projection preserve independence. By
Riemann–Roch \(h^0(D)=1\). Thus the classes are distinct even
geometrically. Apply Mordell–Lang to their Zariski closure in
\(\operatorname{Pic}^d(X)\), using one rational class as origin.
A positive-dimensional component is an abelian translate in
\(W_d\) with a dense sequence of these classes. Enlarge to a
maximal translate \(a+T\) in \(W_d\). Uniqueness and the other
open conditions remain true generically. A fixed point on the
larger family would put it in \(x+W_{d-1}\), a closed condition
impossible for the original distinct prime divisors. A fixed
projection would force a fixed point, by irreducibility and the
finiteness of the fiber. This also proves that two general
members have disjoint projections.

The bound on the family of maximal translates is essential.
Merely taking a union over countably many embeddings of abelian
varieties would give insufficient control over a Zariski open.
Here is a detailed check of the boundedness argument.

1. After shrinking the parameter space and making a generically
   finite base change, the normalized projective curves give
   smooth projective families. One may choose a section and a
   relative projective embedding of their Jacobians by a fixed
   multiple of the principal polarization. Normalization is
   finite here. Smoothness of the generic normalized curve in
   characteristic zero, properness and shrinking suffice, and
   the finite map to the original pullback stays birational on
   general fibers by the common unbranched open. The relative
   Abel map gives a bounded-degree family \(W_d\). Equivalently
   its image degree is bounded by intersecting the relative
   symmetric product with pullbacks of the hyperplanes, since
   the Abel map is generically one-to-one whenever the requisite
   good divisors exist. Translating preserves degree by algebraic
   equivalence.
2. The reduced intersection of any collection of closed sets of
   uniformly bounded total degree has uniformly bounded total
   degree in a fixed projective ambient space. Start with the
   ambient variety. For each current irreducible component not
   already contained in every set, choose one set not containing
   that component, and replace the component by the irreducible
   components of the intersection. Dimension drops along that
   branch, the desired intersection is still covered, and
   Bézout bounds the sum of the new degrees by a uniform factor
   times the old degree. After at most the ambient dimension
   plus one levels the remaining pieces give the desired
   intersection. Different choices of cuts on different branches
   do not change this argument.
3. Apply the bound to
   \(Z'=\bigcap_{b\in T}(W_d-a-b)\), then to
   \(\bigcap_{z\in Z'}(Z'-z)\). The latter is exactly the
   stabilizer, since translation into a reduced closed set
   implies equality here. For example the decreasing chain of
   successive translates stabilizes by Noetherianity, and one
   may translate the resulting equality back. Since \(0\in Z'\)
   and \(Z'\subset W_d-a\), the identity component of this
   stabilizer contains \(T\) and is contained in \(W_d-a\).
   Maximality gives equality with \(T\).
4. Riemann–Roch for an abelian subvariety gives Hilbert polynomial
   \(\deg(T)l^{\dim T}/(\dim T)!\) in the embedding variable
   \(l\). Thus the relative Hilbert schemes needed are of finite
   type. Smooth connected subgroup, containment of a translate,
   and the good-divisor and no-fixed-point conditions are
   constructible. For example a fixed point is detected by the
   existence of \(x\) with the translate contained in
   \(x+W_{d-1}\), using the relative Abel images. A nonempty
   good open on an irreducible translate is equivalent to a
   general good divisor. All these tests can be made by
   incidence and constructibility on finite-type schemes.

If bad arithmetic paths were dense, some stratum of this geometric
family would dominate. A closed point on the generic fiber gives
data over a finite extension of the parameter function field.
Shrinking the corresponding normalization to its étale locus
allows all original coefficient directions to be used. Further
finite choices in the calculation are harmless on shrinking
again. This reduction requires no uniform height bound, rank
bound over number fields, or algebraic family of rational points.

## 3. Visibility and the constant case

Trace of (1), by the dualizing trace for finite maps of smooth
curves, shows \(\sum_i U_i=0\) and also
\(\operatorname{Tr}_f(UW)=0\) for \(W\in H^0(X,f^*L)\).
Indeed the resulting coefficients are sections of \(-NA\)
and \(-(N-1)A\), respectively. The first identity holds on
the ambient target as well, since general evaluations of paths
at an ordinary parameter are dominant. This gives an alternative
to any ambient divisor calculation for the trace in the Lie case.

For \(T\hookrightarrow J(X)\) the dual map \(g:X\to T^\vee\)
is given, up to sign and translation, by the class difference
of the incidence divisors \(H_x\) on \(T\). On the open where
the divisors \(D_t\) are specified, this is the Poincaré bundle
identity, and the complement of the domain of the rational map
to the symmetric product has codimension at least two by
properness. Removing it does not change the Picard group of
smooth \(T\). The moving incidence has no fixed component over
a single \(x\). General \(H_x\) is reduced by generic smoothness.

Write \(C:J(X_1)\to J(X)\) for the correspondence sending a
packet to the sum of subsets containing it. The map
\(G_i=\sum_{I\ni i}g(x_I)\) induces the composite of \(C\) with
the map dual to \(T\hookrightarrow J(X)\). Thus if any nonzero
multiple factors through \(Y\), duality of the correspondence
and the principal polarizations puts the image of \(T\) under
the transpose correspondence in \(f_1^*J(Y)\) up to isogeny.
On cotangent spaces the transpose takes the singleton forms
\(U_i f_1^*\gamma\) back to exactly \(U_I f^*\gamma\).
The singleton forms have zero trace, but the latter forms
separate all tangent vectors to \(T\) by the independent
evaluations on \(S_t\) and the Abel differential. This proves
the required visibility.

If the polarized family of \(T\)'s has zero Kodaira–Spencer
map, the period map with level structure is constant in
characteristic zero. After a finite extension one may identify
the family with a fixed polarized fiber, since the polarized
automorphism group fixing the origin is finite. The evaluation
variation \(V_y=v(y)\delta_u-u(y)\delta_v\) lifts with at most
the twist \(f^*A\). In a regular frame for \(L\), evaluation
at \(y\) splits off the kernel coordinates of the parameter
space, by generation of \(L\). The ambient finite pullback
depends on none of these coordinates, also in the projective
chart where one uses the rescaled path and a local equation
of \(A\) as homogenizing coordinate. Normalization commutes
with this smooth product. Changing back to the rational frame
costs at most \(A\). This verifies the lift on the whole
normalized curve, independent of ambient dimension.

For a constant invariant differential \(\beta\) on \(T^\vee\),
the trace just proved yields
\(\sum_i U_i\beta(V_yG_i)=0\). There are two important points
in the descent from this equation.

* A generically finite change of coefficient parameters need not
  have connected fibers over every evaluation. For general \(y\)
  the generic evaluation fiber is geometrically integral. Indeed
  a vertical prime divisor is the full inverse image of a prime
  divisor under the surjective linear projection. Two independent
  evaluations are jointly surjective, so cannot both make the same
  prime vertical. The projective evaluation map on \(Y\) is
  nonconstant because \(L\) is generated and has positive degree.
  Avoiding all finitely many branch divisors is therefore possible.
  A nontrivial relative algebraic closure of the evaluation field
  would then contradict purity and simple connectedness of affine
  space in characteristic zero. A ramified affine prime would stay
  ramified after adjoining independent variables, and hence in the
  final finite extension by multiplicativity of ramification
  indices. The argument also works over geometric generic \(y\).
* On a smooth projective model of the evaluation fiber the
  \(G_i\) extend to morphisms to the fixed abelian variety,
  after labeling the packets. Spread out after shrinking the
  ambient base. On a simply connected patch their pullback
  cohomology classes are flat, since the target is fixed.
  The variations \(V_y\) span the tangent of the evaluation
  fiber generically. Thus the relation is one of holomorphic
  forms there and then of their cohomology classes. The span
  of the numerical vectors \((U_i)\) on the patch is the
  sum-zero hyperplane. Any constant relation analytically
  continues to every packet labeling, and the nonzero
  sum-zero representation of \(S_p\) is irreducible. Hence the
  flat classes are all equal. Injectivity of holomorphic
  one-forms into first cohomology on a smooth projective variety
  gives constancy of \(G_i-G_j\) along evaluation fibers.

In particular \(pG_i-\sum_jG_j\) descends rationally to the
ambient singleton cover times \(Y\). Geometric integrality above
continues after adjoining the singleton field, so there is no
remaining algebraic extension on the generic fiber. A rational
map from this product to a fixed abelian variety factors through
\(Y\) by rationality of the first factor. The sum \(\sum_jG_j\)
already factors through \(Y\) on each fixed path. This contradicts
visibility. In the Lie case rationality here is exactly that of
the effective group checked in §1.

## 4. The moving case and the numerical inequalities

The polarized complement of \(T\) splits the family of Jacobians
up to isogeny. The projector is rational, flat and respects the
Hodge decomposition. Thus the Kodaira–Spencer bilinear forms on
curve differentials are block diagonal, with the \(T\)-block
measuring the variation of \(T\). This uses the usual identification
of the derivative of the Jacobian period map with the pairing of
the curve deformation against products of one-forms. No injectivity
of the curve period map is needed.

Choose elementary directions \(\delta_u,\delta_v\) with the same
target vector and independent sections, with one \(T\)-block
nonzero. After quotienting by their common radical, a symmetric
pencil has a singular member over the algebraic closure, even
when its determinant is identically zero. A nonzero vector in
that kernel pairs nontrivially with the other member, since
the new common radical is zero. On lifting and changing basis,
one obtains \(Q_{\delta_u}(\omega,-)=0\) and
\(\ell=Q_{\delta_v}(\omega,-)\ne0\) in \(\operatorname{Lie}T\).
The evaluation lift kills
\(v\,\mathrm{KS}(\delta_u)-u\,\mathrm{KS}(\delta_v)\)
in \(H^1(X,\mathcal T_X(f^*A))\). Pairing with
\(\omega\eta\) for \(\eta\in H^0(\omega_X(-f^*A))\) gives
\(\ell(u\eta)=0\). In particular the functionals with
multipliers \(Uq^j\) on \(\omega_Y((N-j)A)\) are supported on
\(Z_*=\operatorname{div}_L(u)\) for \(0\le j\le4\).

All coefficients at \(S_t\) for \(j=0\) are nonzero generically.
If the moving incidence split over \(T\), a component of degree
\(b\le d/2\) would give a moving subdivisor \(E_t\).
The Abel map of this family extends and is a homomorphism
up to translation. Fixing \(t+t'\) and varying its decomposition
forces the sum \(E_t+E_{t'}\) to move in its linear system, since
one effective divisor has finitely many subdivisors and \(E_t\)
is nonconstant. For a general pair their projections are distinct
and \(2b\le d<Nm\), contradicting the canonical independence.
Thus the incidence is irreducible. The velocity in direction
\(\ell\) cannot vanish generically on this incidence, since
\(\ell\ne0\) and evaluations separate tangents.

Here are all the degree changes needed in §§5–8 of the variation
argument. In the principal-parts step, a functional supported on
\(Z_*\) vanishes on sections vanishing on the whole scheme
\(Z_*\). Residue duality gives the specified simple pole
coefficients on \(S_t\), with the remaining allowed poles on
\(Z_*\). Uniqueness follows by negative degree after removing
\(S_t\). One obtains
\[
  P_j\in H^0(Y,S_t+Z_*-(N-j)A),\qquad 0\le j\le4 .
\]
Since \(P_0\ne0\), \(d\ge(N-1)m\). The difference
\(P_0P_j-P_1P_{j-1}\) has its double poles at \(S_t\) canceled,
with remaining degree at most
\[
                d-(2N-2-j)m<0\qquad(2\le j\le4).
\]
This uses \(N\ge6\). Thus \(r_t=P_1/P_0\) interpolates \(q\)
and the pole divisor \(B_t\) of \(r_t\) as a section of \(L\)
satisfies
\[
       b=\deg B_t\le (d-(N-1)m)/4<m/4 .
\]
The interpolant is unique by \(m+2b<d\), hence varies rationally
and is independent of the auxiliary tangent. It varies
nontrivially in \(t\), since \(q\) is primitive and the divisors
cover \(X\).

For two general choices let \(Z\) be the zero divisor of their
difference in \(A+B_{t_0}+B_{t_1}\). Then \(e=\deg Z=m+2b<3m/2\).
Multiplication by each interpolant and subtraction give the
support on \(Z\) for *every* invariant tangent and \(j=0,1,2\).
In particular for \(j=0,1\) the forms \(\eta_j\) have bounds
\(S_t+Z-(N-j)A\), with coefficients
\(U(x_i)q(x_i)^j\,d_t y_i\) at \(S_t\).
The equality \(\eta_1=r_t\eta_0\) follows since
\(e+b<(N-1)m\). All arguments use the rational frame of \(A\)
and scheme multiplicities, so disjointness of \(Z\) and \(A\)
is unnecessary.

## 5. Residues and transport to the varying plane curve

For fixed general \(y\), a differential in
\(\omega_Y((N-j)A+y-Z)\) with residue one at \(y\) exists by
duality. Multiplying by \(\eta_j\) and summing residues writes
its evaluation \(\eta_j(y,t)\) as a negative sum of pullback
one-forms over the points of \(D_t\). These forms on \(X\)
are regular except for simple poles over \(y\) by (1).
At collisions the symmetric sum is regular after subtracting
the logarithmic pole terms, as one sees by summing local
primitives. The logarithmic terms are log differentials of
the incidence equations. Thus the forms are closed with
residues \(-U(x)q(x)^j\) on \(H_x\). For general \(y\)
different \(x\)'s over \(y\) have no common incidence component.
On the good open this follows from distinct projections, and
the finitely many exceptional divisors in \(T\) cannot each
contain variable \(x\)'s in their general degree-\(d\) member.
In particular \(r_t(y)\) restricts to \(q(x)\) on \(H_x\).

Writing \(r=r_t(y)\), closedness gives
\(\eta_0=\phi\,d_t r\) and \(d_t\phi\wedge d_t r=0\).
The plane image of \((r,\phi)\) has dimension one in
characteristic zero. Its normalization \(C\) has genus at most
one by the Abel embedding in positive genus and rigidity of
maps from abelian varieties. Every pole of \(\phi\,dr\) has
a nonempty divisorial fiber. In genus zero use the pencil
without common divisorial part. The poles are simple by the
local pullback formula, and residues scale by the fiber
multiplicities. Distinct \(q(x)\) imply that each pole fiber
belongs to a single \(H_x\), with common multiplicity across
its components. Hence \(H_x\) is a sum of reduced such fibers.

In genus zero the pencil class therefore determines the classes
of all these \(H_x\) up to rational multiples in the Picard group
tensored with \(\mathbb Q\). Algebraic equivalence gives equal
degree against a polarization, so these classes are equal there.
The differences \(g(x)-g(x')\) are torsion over a geometric
generic \(y\). Taking a common multiple for the finitely many
pairs forces descent to \(Y\), already excluded in §3. In
genus one the kernel of the map to \(C\), translated to the
origin, preserves the whole incidence. For a fixed general
path the kernel at geometric generic \(y\) is constant.
Its connected part is given by a rational idempotent of the
constant abelian variety \(T\), and its finite remainder in
the quotient is constant by torsion. Rigidity preserves
endomorphisms on algebraically closed field extension. Thus
a fixed subgroup preserves general \(H_x\), hence the moving
incidence by closure, and so \(D_t\). Since the classes are
\(a+t\) in the embedded translate, the subgroup is trivial.
This proves \(T\simeq C\) with both elliptic.

For clarity I checked the following details of the parameter
variation in §8 of the source argument.

* With \(0\le j\le2\), the scalar (10) there is tested on
  \(\omega_Y((N-1-j)A-Z)\). A change of the two local parameter
  lifts adds invariant tangent evaluations at the current \(t\)
  against \(v\gamma\) and \(u\gamma\). They vanish by support
  on \(Z\). For regularity take a proper cover labeling the
  moving points, resolve the maps to the curve and shrink the
  coefficient space so the resolution is smooth over it. This
  supplies local regular lifts and a complete dominating cover
  of the general \(T\). For each labeled point, subtracting the
  evaluation lift gives a vertical tangent vector with at worst
  the \(f^*A\) pole. The differential \(Uq^j f^*\gamma\)
  has at least the extra \(f^*A\) of zeros, including at
  ramification by (1). Thus the scalar extends on the cover
  and is constant on \(T\). This argument does not require
  the labeling map to be étale near collisions.
* Multiplication by the two fixed interpolants now gives
  vanishing on \(\omega_Y((N-1-j)A-2Z)\) for \(j=0,1\).
  Indeed the common input to index \(j+1\) belongs to
  \(\omega_Y((N-2-j)A-Z-B_{t_0}-B_{t_1})\).
  The principal parts for the chosen lifts therefore give
  \(M_j\) bounded by \(S_t+2Z-(N-1-j)A\). Comparing poles
  yields \(M_1=rM_0\) by \(2e+b<(N-2)m\).
* In the transport identity \(V_y\eta_j=d_t M_j\) the
  double pole at \(y_i\) has coefficient
  \(a_i\,d_t y_i\, V_{y_i}y_i\) on both sides, with
  \(a_i=U(x_i)q(x_i)^j\). The simple pole from expanding the
  coefficients of \(V_y\) at \(y_i\) cancels the derivative
  of those coefficients in \(d_t(V_{y_i}y_i)\). What remains
  is \((V_{y_i}a_i)d_t y_i-(d_t a_i)V_{y_i}y_i\), zero since
  the ambient target value is unchanged at fixed \(y_i\).
  Away from \(S_t\) differentiation of a moving pole divisor
  \(Z\) costs at most an extra \(Z\), while \(V_y\) costs
  \(A\). The remaining bound is \(2Z-(N-1-j)A\), of negative
  degree. The differentiation uses local product coordinates
  with \(t\) fixed, so \(V_y\) and \(d_t\) commute.
* Consequently \(M_0=\phi V_y r\) and
  \((V_y\phi)d_t r=(V_y r)d_t\phi\). The coefficient
  derivative of an irreducible plane equation of \((r,\phi)\)
  is a relation of at most the same degree. Normalizing one
  nonzero coefficient to one forces the derivative relation
  to vanish identically. This works at the generic point,
  where the plane equation can be chosen over a finite
  parameter extension. The elliptic \(j\)-invariant of its
  normalization therefore has zero derivative along \(V_y\).
  It equals \(j(T)\), independent of \(y\). Varying \(y\)
  with \(u,v\) independent spans both elementary variations,
  so all coefficient derivatives vanish. This contradicts
  nonzero variation of the elliptic family.

## 6. Return to arithmetic

The contradiction excludes a dominating geometric family.
Finite type in §2 is what converts this into an open assertion.
Intersect the opens for finitely many packet entries, subset
sizes and positive integers \(d<Nm\). A point above its own
residue field on an intransitive coset quotient projects to such
a point on one of the subset curves. After adjoining any **fixed**
finite extension of constants the degree can only decrease,
and an infinite set of parameters would stay infinite. The
arithmetic-open conclusion can be taken over the ground field
by performing the incidence constructions there or taking
the finite conjugates of an open over a finite extension.

For the full ordered assertion use also the transitive cases of
[the interpolation theorem](E6_ALL_INTERPOLATION.md), §4, and
restore the common cyclotomic reversal over the actual residue
field as in [the arithmetic theorem](E6_ALL_ARITHMETIC.md).
For the Lie assertion in §1 the argument controls intransitive
packet projections only. The use of independent evaluations in
§2 is strict, and this review gives no endpoint \(d=Nm\) or
effective exceptional list.
