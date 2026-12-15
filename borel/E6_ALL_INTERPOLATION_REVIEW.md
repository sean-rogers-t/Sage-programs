# The \(5m\) endpoint for general E6 paths

This note checks the [interpolation argument](E6_ALL_INTERPOLATION.md)
and treats its equality case by varying the path. The arithmetic
inputs are the same as there. The additional geometry concerns a
possible elliptic map of the inverse curve. We first describe this
obstruction for one fixed cover, then exclude it for general paths.

## 1. Scope and conclusion

Use the split simply connected group of type E6 over a number field,
a finite nonempty list of distinct nonzero integral dominant weights
and the trace-normalized irreducible Springer–Cayley maps. Keep the
effective lattice \(Q+\mathbb Z\lambda\) for packet computations and
the full weight lattice \(P\) on the actual torus. Use the ordered
Cartan or Lie algebra, with optional common Weyl marking on the Lie
algebra. Take a smooth projective geometrically integral parameter
curve \(Y\) over the number field and a base-point-free complete
system \(L=\mathcal O_Y(A)\) for an effective divisor \(A\) of degree
\(m>0\). Write \(L^j\) also as \(jA\) in divisor notation.

**Endpoint claim.** For a general path with coordinates in
\(H^0(Y,L)\), the cofinite arithmetic specialization statement of
the interpolation argument holds through **degree \(5m\) inclusive**,
also over any fixed finite extension containing the forced constants.
Use the cyclotomic convention over the actual residue field as in
[the arithmetic theorem](E6_ALL_ARITHMETIC.md). No auxiliary
isogenies are included here. Generality is a nonempty Zariski open
for the fixed list and system. No finite exceptional set is computed.

By §4 of the interpolation argument all subgroups with transitive
packet projections have sufficient ramification even at this degree.
For an intransitive projection it suffices to use the field of a
nonempty proper unordered \(k\)-subset of one packet set. A point
over its image on the original coset curve gives such a point
on this intermediate curve, with the same residue field. There
are finitely many choices. On the general path write
\(f:X\to Y\) for the resulting smooth completed subset curve,
\(n=\binom pk>2\) for its degree. On the ambient target \(V\)
write \(Z\) for the corresponding subset cover. We use function
fields, taking normalizations and smooth models as needed.

For a subset \(I\) and the effective inverses \(t_i\) of the
chosen entry put
\[
        q=\sum_{i\in I}\chi(t_i),\qquad
        U=\sum_{i\in I}J(t_i)^{-1}
\]
with \(J\) the logarithmic Jacobian of the effective gradient
in fixed trace coordinates. We need the following properties on
the paths.
\[
 \tag{1}
       (q)_\infty\le f^*A,\qquad
       \beta\longmapsto U f^*\beta:
                 f^*(\omega_Y(6A))\hookrightarrow\omega_X .
\]
The sums are ambient rational functions and \(q\) generates the
subset field over the base, both on the ambient cover and on a
general path.

Here are checks of (1). At a finite place the identity
\(d\chi=F\cdot d\log t\) rules out a pole of \(\chi\). At a pole
of the target it bounds the pole of \(\chi\) by that of the
target, by looking at a transverse parameter. The invariant log
volume has at most a simple pole at infinity. Over finite target
it is regular even for an escaping inverse. In fact choose five
angular unit characters and one radial character. Boundedness of
the gradient forces the face potential to vanish at the angular
residues since the supporting height is positive. Their five-fold
differential therefore vanishes in the residue field. Relative
to affine target volume, the coefficient \(1/J\) has order
strictly greater than \(-e\) at a finite target divisor of
ramification index \(e\), and at least \(6e\) over infinity.
Strictness of the finite bound survives common extensions,
summation and descent. The infinity bound scales with contact
order. Transversality and the local reflection double cover at
the Lie discriminant give (1), as in §3 of the interpolation
argument. The Lie functions are independent of the marking by
Weyl invariance. We will also use the volume argument on arbitrary
smooth models of the ordered cover.

The individual \(\chi(t_i)\) are not all equal. Otherwise the
character would be a base polynomial of degree at most one by
the pole bounds, hence constant by Weyl invariance. General paths
see this inequality and the full symmetric packet action by
[the path argument](E6_ALL_PATH_REVIEW.md). A constant-coefficient
linear relation among these values with two unequal coefficients
would force equality of two values by subtracting its transform
under a swap. Thus all the subset sums of a fixed size are
distinct. This proves the assertion about \(q\). If \(U\)
vanished identically all subset sums of reciprocals would vanish
by conjugation, forcing the reciprocals themselves to vanish,
which is impossible.

## 2. The remaining fixed-curve obstruction

Work for the moment with any fixed cover of curves of degree
\(n>2\) satisfying (1), with \(q\) a primitive element over the
geometric base function field. Assume infinitely many degree-\(d\) closed
points have the same residue field as their images, \(d=5m\).
The functions and inclusion may be taken over the number field,
enlarging it first if needed. If infinitely many of the degrees
drop below \(5m\) after enlargement the strict interpolation
argument already applies.

We will obtain a smooth genus-one curve \(T\), a morphism
\(g:X\to T\) of degree \(5m\), sections \(Q_0,R\in H^0(Y,L)\)
with \(R\ne0\), and a nonconstant meromorphic function \(\lambda\)
on \(T\), with
\[
 \tag{2} q=Q_0(f)+R(f)\lambda(g).
\]
Here and below sections involving \(A\) can be read as rational
functions using the fixed divisor. The map \((f,g)\) is birational
onto its image in \(Y\times T\), since \(q\) is primitive.

### The moving divisors

The degree-\(d\) orbits are reduced with distinct projections.
Discard those meeting any fixed exceptional set, including
the poles, ramification and zeros of (1). Each is the only
effective representative of its class. Indeed the pullbacks in
(1) already separate the \(d\) points simultaneously by duality
since \(d<6m\), so Riemann–Roch gives this assertion. There are
infinitely many classes. By Mordell–Lang, as in
[the endpoint lemma](E6_ALL_PATH_REVIEW.md), §7, a positive-
dimensional abelian translate \(T\subset W_d(X)\) has a dense
set of these classes. Use an irreducible component of their
closure. On a dense open the unique representative \(D_t\)
varies rationally by the Abel map. These facts follow also by
the descent and semicontinuity argument of
[the double-cover review](E6_ALL_POWER_REVIEW.md), §4.

General pairs \(D,E\) in this family have disjoint projections
and avoid all the exceptions above. Indeed no base point belongs
to infinitely many distinct original prime divisors. Moreover
\(|D+E|\) moves by varying the decomposition of the sum class
in the translate. A fixed divisor has only finitely many
decompositions into effective divisors. Consequently there is
a nonzero dependence on the canonical evaluations at the \(2d\)
points. For original pairs choose it over the number field.
Each coefficient is nonzero, since otherwise a whole prime orbit
is omitted and the other \(d\) evaluations are independent by
(1).

### A quadratic on each pair

Write \(S=f_*(D+E)\). Use (1) and the multipliers \(q^j\),
\(0\le j\le3\). Exactly as in the interpolation argument,
duality and residues give
\[
      P_j\in H^0(Y,S-(6-j)A)
\]
with simple pole coefficients \(c_y q(x_y)^j\) at \(y\in S\).
Here \(x_y\) is the selected point over \(y\), the parameters
are fixed across \(j\), and all \(c_y\ne0\). Indeed these are
the annihilators of the evaluations of
\(H^0(Y,\omega_Y((6-j)A))\). The elementary residue pairing
is perfect on principal parts and the equality follows by
Riemann–Roch since \((6-j)m>0\). We use the original pairs
until passing to a dense open below.

If \(P_0P_2=P_1^2\), then \(r=P_1/P_0\) interpolates \(q\)
on the pair. Its poles are bounded by \(A+B\) with \(2B\)
bounded by the zero divisor of \(P_0\) as a section, of degree
\(4m\). We also have \(P_3=rP_2\), since their difference
has canceled simple poles at \(S\) and belongs to
\(H^0(Y,B-3A)=0\). Hence one can take \(\deg B\le4m/3\)
by using \(r^3P_0=P_3\). Two such interpolants agreeing on
\(f_*D\) coincide, since \(m+8m/3<5m\). Thus for each fixed
original \(D\), only finitely many original \(E\) can give
this case. Otherwise \(q\) would be a pullback.

In the other case define
\[
 a=P_0P_2-P_1^2,\quad b=P_1P_2-P_0P_3,\quad c=P_1P_3-P_2^2.
\]
The double poles cancel, so these are sections of
\(S-10A,S-9A,S-8A\), respectively. The first is a nonzero
section of degree zero, hence nowhere zero as a section.
Expanding these three minors gives
\[
              P_2+(b/a)P_1+(c/a)P_0=0 .
\]
Taking simple pole coefficients in this identity shows
that a monic quadratic with coefficients of degrees \(A,2A\)
vanishes on the chosen values of \(q\).

Fix \(D\). Two such quadratics through \(D\) have resultant
in \(H^0(Y,4A)\) vanishing at \(5m\) points, so share a factor
over the geometric base field. Infinitely many varying \(E\)
must give at least two distinct quadratics, since a fixed one
would otherwise annihilate \(q\) identically. Any two distinct
ones share a single linear factor. Both split, and their roots
are sections of \(L\) by monicity in the local frames of \(L\).
Use quadratics defined over the number field by the original
dependences. The unique common factor is then defined over that
field too. The other roots can agree at most at \(m\) points,
so the common one interpolates at some point of \(D\), hence on
all of it by Galois conjugacy. A section \(r_t\) of \(L\) with
\[
                   q|_{D_t}=(f^*r_t)|_{D_t}
\]
is unique. It exists now for a dense set of original \(t\)
and therefore varies rationally on a dense open, by solving
the evaluation equations of full column rank. It is nonconstant
as a family, since \(q\) is outside the geometric base field.

### A fixed divisor and an elliptic parameter

Take a nonzero invariant tangent vector of the translate. Pair
it with the canonical forms from (1) to get a fixed functional
\(\ell\) on \(H^0(Y,\omega_Y(6A))\). At a general \(D_t\) it is
a combination of evaluations on \(S_t=f_*D_t\), by differentiating
the Abel map. The map from the invariant tangent space into
these functionals is injective by the independence on \(S_t\).
Pairing instead after multiplication by \(q\) gives a second
fixed functional, now on \(H^0(Y,\omega_Y(5A))\). Consequently
\[
       \ell((r_t-r_u)\gamma)=0
            \quad\text{for all }\gamma\in H^0(Y,\omega_Y(5A)).
\]
For a pair with \(r_t\ne r_u\), the functional \(\ell\) is
thus supported on \(Z_0=\operatorname{div}_L(r_t-r_u)\), meaning
it factors through restriction to this length-\(m\) scheme.
Take another \(S_v\) disjoint from \(Z_0\). A nonzero functional
supported on each of these two disjoint schemes yields a
dependence on their union. By duality this requires
\(S_v+Z_0\sim6A\), and the dependence has dimension one.
It cannot use a proper subscheme of \(Z_0\), by the strict degree
inequality. Any other choice of \(Z_0\) agrees with this one,
since evaluations on the union of two such schemes are independent
by degree, so their supporting subspaces intersect just on the
scheme intersection. Thus \(S_v\sim5A\), all differences
\(r_t-r_u\) are constant multiples of a fixed section \(R\)
with divisor \(Z_0\), and the tangent space has dimension one.
This gives an elliptic parameter \(T\) and \(r_t=Q_0+R\lambda(t)\).

For clarity, the moving divisors are actually fibers of a map.
For a general pair \(D_t,D_u\), every canonical dependence on
their union restricts via (1) to a common functional on \(S_t\)
and \(S_u\). Multiplication by \(q\) shows as above that it is
supported on \(Z_0\). Thus the space of dependences has dimension
one and \(|D_t+D_u|\) is a pencil by Riemann–Roch. It is
base-point-free, since the unique dependence has full support
for the original pairs and this is an open condition. The
rational family \(T\to\operatorname{Sym}^d X\) extends over the
smooth complete curve \(T\). For general \(a\in T\), all
\(D_t+D_{a-t}\) belong to this base-point-free pencil of the
fixed sum class. If a general point of \(X\) belonged to two
distinct \(D_t,D_u\), then for every general \(a\) uniqueness
of the pencil member through the point would give
\(D_t+D_{a-t}=D_u+D_{a-u}\). This is impossible, since for fixed
distinct \(t,u\) any point of the nonzero difference would then
occur in infinitely many family members. There is no such fixed
point. The incidence therefore gives a degree-\(d\) map \(g:X\to T\)
with these fibers, proving (2).

## 3. Two identities on the incidence curve

Use invariant differentials \(dt\) on \(T\) and local additive
coordinates when differentiating. The image of \((f,g)\) has
equation
\[
                   F(y,t)=0,\qquad F\in H^0(Y\times T,5A\boxtimes M)
\]
for a line bundle \(M\) of degree \(n\) on \(T\). Indeed the
map \(t\mapsto S_t\in |5A|\) gives this equation, with \(M\)
the pullback of the hyperplane bundle. It has no vertical fibers
and is generically reduced by the distinct projections.
Primitivity of \(q\) identifies \(X\) with the normalization.

There is a nonzero section \(\rho\in H^0(T,M)\) such that
\[
 \tag{3}
           U=-\frac{\rho(t)}{R(y)F_t(y,t)}\quad\text{on }X,
        \qquad F|_{Z_0\times T}=C_0\,\rho(t)
\]
where \(C_0\) is a fixed invertible section of \(5A\) on \(Z_0\).
For the first assertion, at general \(t\) let \(y_i(t)\) be the
points of \(S_t\). The tangent functional on
\(\omega_Y(6A)\) is the trace to \(T\) of \(U f^*\eta\) in
units of \(dt\), with coefficients \(U_i y_i'(t)\) at the
\(y_i\). The unique relation on \(S_t+Z_0\) comes from residues
of \(\eta/(RF(\cdot,t))\). Thus
\(U_i y_i'=\rho(t)/(R(y_i)F_y(y_i,t))\) in local frames, for
a common scalar in the fiber of \(M\). Implicit differentiation
gives the first identity. The residue functional on \(Z_0\)
is fixed and determines the unit \(\rho(t)/F(\cdot,t)|_{Z_0}\)
uniquely, by surjectivity of restriction of \(\omega_Y(6A)\)
to \(Z_0\) and the perfect residue pairing there. This argument
uses jets when a zero of \(R\) is multiple. Evaluating at one
point of \(Z_0\) extends \(\rho\) as a regular section on \(T\).

Here is another consequence of (3). For any general \(t_*\in T\)
and any meromorphic \(W\) on \(X\) with
\[
                (W)_\infty\le f^*A+g^*t_*
\]
we have
\[
 \tag{4}           W=w_0(f)+R(f)b(g),\qquad w_0\in H^0(Y,L)
\]
for a meromorphic \(b\) on \(T\). Indeed the trace to \(T\)
of \(WU f^*\eta\) for \(\eta\in H^0(Y,\omega_Y(5A))\) has at
most one simple pole, hence is holomorphic. The same holds
after multiplying by \(q\) and using \(\omega_Y(4A)\).
In view of (2), the first trace vanishes on
\(R H^0(Y,\omega_Y(4A))\), since a nonconstant \(\lambda\)
times a constant cannot be constant unless that constant is zero.

At general \(t\), (3) therefore gives
\(\sum_i W_i\operatorname{res}_{y_i}(\eta/F)=0\)
for every \(\eta\in H^0(Y,\omega_Y(4A))\), where \(W_i\)
are the values on \(g^{-1}(t)\). The annihilator consists
precisely of sections of \(A\) evaluated on \(S_t\), by the
residue theorem and duality since \(S_t\sim5A\).
Write \(w_t\) for this unique interpolant. The trace for
\(\omega_Y(5A)\) is fixed and its residues on \(Z_0\), by (3),
determine \(w_t|_{Z_0}\) independently of \(t\). All \(w_t\)
thus differ by multiples of \(R\), giving (4) by rational
interpolation.

## 4. Varying the path with its value fixed

Suppose paths with the data of §§2–3 were Zariski dense. Write
\(\mathcal B=H^0(Y,L)\otimes V\) for the affine space of paths.
After a generically finite base change of this parameter space
and restriction to an open we can use a family of these data.
Here are the boundedness details. Normalize the projective
pullback over the coefficient space. Its generic curve is normal
and hence smooth in characteristic zero, so shrinking gives a
smooth projective family of normalized curves. The degree of
\(g\) is \(5m\), and (2) gives
\[
                    g^*(\lambda)_\infty\le f^*Z_0,
                    \qquad 5\deg\lambda\le n .
\]
One may embed \(T\) as a smooth plane cubic with chosen origin
and use graphs of the two maps, of bounded degrees in the
products, with their Hilbert schemes. Their genera and degrees
bound the Hilbert polynomials. The equation \(F\) is given by
the morphism \(T\to|5A|\) of degree \(n\), also a bounded graph.
The sections in (2) belong to fixed spaces and \(\rho\) is
obtained by evaluation of \(F\) at one point of \(Z_0\) and
scaling. Identities (2)–(3), including the unit restriction on
\(Z_0\), are constructible conditions by the usual incidence
description, shrinking to where the stated degrees and maps hold.
Thus a component dominates \(\mathcal B\), and taking a closed
point over its generic point gives the indicated finite extension.
Work locally over the étale locus. We may shrink so the supports
and multiplicities of the zero and pole divisors on the elliptic
curves under discussion vary smoothly after local labeling.
All subsequent variation arguments are geometric in characteristic
zero.

For independent \(u,v\in H^0(Y,L)\) and a vector \(a\in V\),
let \(\delta_u,\delta_v\) denote differentiation in the respective
path directions \(ua,va\). On the universal inverse curve consider
the variation
\[
             \mathcal V=v(y)\delta_u-u(y)\delta_v .
\]
It keeps \(y\) and the ambient target value at \(y\) fixed.
It has a canonical lift keeping the ambient inverse point fixed
as well. This lift has poles bounded by \(f^*A\), including
at ramification. Indeed locally trivialize \(L\) at \(y\).
The regular variation in that frame is tangent to the kernel of
the surjective evaluation map from path coefficients to the
target vector in the frame. Locally split off those kernel
coordinates. The universal pullback of the ambient finite
normalization, also at projective infinity, is independent of
these coordinates, and its normalization retains the smooth
product factor. This gives the asserted lift after returning
to the rational frame of \(L\). In particular
\[
                      \mathcal V q=\mathcal V U=0 .
\]

### The elliptic parameter has no additional poles

At the chosen general parameter choose meromorphic lifts of
\(\delta_u,\delta_v\) to the family of \(T\)'s with at most one
simple pole at a general point \(t_*\) of the fiber. Such lifts
exist by the tangent sequence, since
\(H^1(T,\mathcal T_T(t_*))=0\). Subtract from the derivative of
\(g\) along the lifted \(\mathcal V\) the same combination of
these target lifts. The vertical difference \(W\), measured in
units of the invariant elliptic tangent, has poles bounded by
\(f^*A+g^*t_*\). We may therefore apply (4).

We claim \(b\) in (4) has no pole at \(t_0\ne t_*\).
Suppose its order of pole there is \(k>0\). Since \(W\) has no
poles there as a section with the \(A\) twist,
\[
               k g^*t_0\ \le\ f^*Z_0
             \quad\text{along } g^{-1}(t_0).
\]
More precisely the right side at these points must dominate
their multiplicities in \(k g^*t_0\). By (3), if
\(h=\operatorname{ord}_{t_0}\rho\), this implies
\[
                         5mk\le mh.                         \tag{5}
\]
In fact the intersection of the incidence with \(Z_0\times T\)
over \(t_0\) has length \(mh\), by restricting \(F\) to the
length-\(m\) scheme \(Z_0\). This equals the sum of orders of
\(f^*Z_0\) there on the normalization, by the local intersection
formula with a Cartier divisor.

To get the reverse constraint use the invariance of \(U\).
Choose local additive elliptic coordinates \(t\) in the family
near \(t_0\), so the relative invariant differential is \(dt\).
In these coordinates the actual derivative of \(g\) is the
restriction of
\[
       w(y,t)=w_0(y)+R(y)b(t)+v(y)\xi_u(t)-u(y)\xi_v(t)
\]
where the \(\xi\)'s are holomorphic at \(t_0\), the coordinate
components of the chosen lifts. The derivative \(\mathcal V\)
on the coefficients in the following formulas uses \(t,y\)
held fixed. The incidence identity gives
\[
              \mathcal V F + w F_t = M_1 F ,
\]
where \(M_1\) is a section in \(y\) of \(A\), meromorphic in
\(t\). Indeed the left side has class \(6A\) in \(y\) and
vanishes on the \(5m\) distinct zeros of \(F\) for general \(t\).
Differentiate in \(t\) and restrict to the incidence. We obtain
\((\mathcal V+w\partial_t)F_t=(M_1-w_t)F_t\) there. By (3)
and \(\mathcal V U=0\) this yields
\[
 \tag{6}
  \frac{\mathcal V\rho+w\rho'}{\rho}
             -\frac{\mathcal V R}{R}-M_1+w_t=0 .
\]
This identity holds on the **whole product** locally. Indeed
after multiplication by \(R\) its left side is a section in
\(y\) of \(2A\), vanishing on \(5m\) points for general \(t\).

Fix a general \(y\) with \(R(y)F(y,t_0)\ne0\).
Equation (6) is equivalent to
\[
             \mathcal V\eta+\partial_t(w\eta)=0,
                      \qquad \eta=\frac{\rho}{RF}.
\]
The section \(\rho\) has a zero of order \(h\) varying with
constant multiplicity on the general parameter open. Thus
\(\mathcal V\eta\) has order at least \(h-1\). The function \(w\)
has order \(-k\), and by (5) one has \(h\ge5k>k\). Hence
\(\partial_t(w\eta)\) has exact order \(h-k-1\), a contradiction.
This rules out all poles away from \(t_*\).

At \(t_*\) the general fiber has distinct projections avoiding
\(Z_0\) and the poles. Thus \(b\) has at most a simple pole
there. A meromorphic function on a genus-one curve with only
one allowed simple pole is constant. Consequently \(W\) is
a section pulled back from \(A\). At \(t_*\) the principal
parts of \(v(y)\xi_u-u(y)\xi_v\) must now vanish on all \(5m\)
projections of this fiber, since the actual derivative is
regular there. This forces the linear combination to vanish
as a section of \(A\). Independence of \(u,v\) kills both
principal parts individually.

### Trivializing the elliptic family

The chosen target lifts are thus regular. This holds for all
coordinate directions, because \(h^0(A)\ge2\). The elliptic
family has zero Kodaira–Spencer map, by the tangent sequence.
In particular its \(j\)-invariant has zero differential and is
constant in characteristic zero. After another generically
finite change choose a pole of \(\lambda\) as origin and
identify the pointed elliptic family with one fixed elliptic
curve. Such an identification exists over a finite extension
of the parameter function field since the \(j\)-invariant is
constant.

In this trivialization \(w=\mathcal Vg\) is pulled back from
a section of \(A\). Indeed the preceding argument applies with
the regular product lifts, or one can change the regular
lifts by constant elliptic tangent vectors. Differentiate (2)
using \(\mathcal V q=0\).
\[
              \mathcal V Q_0+\lambda\,\mathcal V R
                    +R(\mathcal V\lambda+\lambda' w)=0 .
\]
As before this is an identity on the product by degree \(2m<5m\).
At the origin the pole of \(\lambda\) is fixed and of constant
order. Thus \(\lambda'\) has strictly higher pole order than
any of the other coefficients, forcing \(w=0\). We have proved
\[
 \tag{7}     (v(y)\delta_u-u(y)\delta_v)g=0
\]
for every choice of \(u,v,a\) as above, keeping the ambient
inverse and \(y\) fixed.

## 5. Descent to the ambient subset field

Equation (7) implies that \(g\) descends to \(Z\times Y\).
We include the connectedness check, since the elliptic data
were obtained after a generically finite parameter change.
Let \(\mathcal B'\) be the normalization of the coefficient
space in that extension. For a general \(y\), the generic
fiber of the evaluation
\(\mathcal B'\to V,\ h\mapsto h(y)\)
is geometrically integral. To see this, consider the finitely
many branch divisors of \(\mathcal B'\to\mathcal B\).
No such divisor can be vertical for two independent evaluations:
a vertical prime is the full inverse image of a hypersurface
under the linear projection, and two independent evaluations
are jointly surjective. The projective evaluations on \(Y\)
vary nontrivially, so for general \(y\) there is no vertical
branch divisor. This reasoning applies over the algebraic
closure of the function field of \(Y\) as well, with \(y\)
the generic point.

Indeed any nontrivial relative algebraic closure of the evaluation
field in the parameter extension would ramify at an affine
divisor, by purity and simple connectedness of affine space in
characteristic zero. Adjoining the remaining independent linear
coordinates preserves that ramification and forces a vertical
branch divisor. This proves the geometric integrality assertion.
In particular base change from the target to its ambient subset
cover preserves integrality of the generic fiber. The variations
in (7) span the evaluation kernel, since any one section nonzero
at \(y\) allows the others to be adjusted to vanish there.
Thus \(g\) is constant on the geometric generic fiber by
characteristic zero. This proves descent as a rational map.

On a smooth projective model \(\widetilde Z\) of \(Z\) this
gives a morphism \(\widetilde Z\times Y\to T\). We use the
extension theorem for rational maps from smooth varieties to
abelian varieties. Equivalently one can resolve indeterminacies
and descend through the blowups since projective spaces admit
no nonconstant map to \(T\). By rigidity on the product it
has the form
\[
                        g_Z(z)+g_Y(y).
\]
The ambient map \(g_Z\) is nonconstant, since on each general
path (2) would otherwise make \(q\) a base function.

Let \(d_Z\) be the degree of \(g_Z\) on the completed inverse
of a general line in \(V\). Then
\[
                 5m=m d_Z+n\deg g_Y,\qquad d_Z\le5.            \tag{8}
\]
For the first contribution, a general fiber divisor of \(g_Z\)
pushes forward to a divisor of degree \(d_Z\) in the target.
A general path meets it in \(m d_Z\) points counted with
multiplicity by the path argument. One can avoid codimension-two
exceptions and take general directions at infinity, since a
general fiber contains no component of the fixed boundary.
For the cross term, the trace of \(g_Z\) down to the rational
target, summing in \(T\), is constant. Hence the trace of its
invariant differential to \(Y\) along \(f\) is zero on the
general path. The two pulled-back invariant differentials are
therefore orthogonal by the projection formula for integration
against the conjugate differential. Computing degrees by the
invariant area form gives (8), with degree zero for a constant
map.

## 6. The ambient logarithmic form excludes degree at most five

First use the ordered Cartan, of dimension six. On a smooth
projective model resolving the projection to \(\mathbb P^6\)
consider the rational six-form
\[
                         \Omega= U\,dh_1\wedge\cdots\wedge dh_6 .
\]
It is nonzero. It is regular over the affine target and has at
worst logarithmic poles along the inverse of infinity, even
on exceptional divisors. Indeed on the common splitting field
it is a sum of the invariant log volumes of the indicated
inverse points, up to a fixed nonzero scalar. The angular
residue argument of §1 works at every divisorial valuation
with bounded target. At all other divisors the wedge of
logarithmic differentials has at worst a simple pole.
These estimates descend by the valuation formula for top
differentials in characteristic zero.

On a general smooth fiber of \(g_Z\), adjunction thus gives
a nonzero section of the canonical bundle twisted by the
pullback of the infinity hyperplane. Take a component of that
fiber on which the section is nonzero and the ambient projection
is generically finite. Its image is a hypersurface and the
projection to that image is birational. In fact on a fixed
general path (2) need not itself express \(q\) as a function of
\(g_Z\) and the ambient target alone. For the required separation,
fix a general \(y\) and a general target value \(h(y)\).
The descended identity \(g=g_Z+g_Y\) holds simultaneously on
all subset points there, for a choice of path through that
value and any chosen general lift of its coefficients. The
distinct \(q\)-values in (2) force the \(g_Z\)-values to be
distinct on the entire ambient fiber. This holds over a dense
open, which a general component of the varying elliptic fibers
meets. Hence the asserted birationality. The degree \(s\) of
the hypersurface lies between one and \(d_Z\), by (8).

Cut the component by four general target hyperplanes. By
Bertini the resulting smooth curve maps birationally to a
plane curve of degree \(s\). The genus is at most
\((s-1)(s-2)/2\). The ambient section restricts nontrivially
as a section of the curve canonical bundle twisted by
\(-3\) hyperplanes. Its degree is at most
\[
                    (s-1)(s-2)-2-3s=s(s-6)<0 ,
\]
a contradiction.

For a Lie path the same contradiction follows by restriction
to the ordered Cartan. The ambient subset cover is obtained by
pullback from the Weyl quotient on the regular semisimple open.
Its conjugation action preserves \(g_Z\), since the connected
group is rational and an elliptic curve admits no nonconstant
rational map from it. The sum in (2) is also invariant.
Concretely, pull back by the dominant conjugation map from the
group times the ordered subset cover. The result is constant
along the group factor. Thus passing to a marked Cartan gives
a nonconstant morphism on
a model of the ordered subset cover, separating generic fibers
as above. Its degree on an ordered line is at most \(d_Z\).
Indeed the target image of a general elliptic fiber is invariant
and generically reduced by the separation just proved. Its
reduced equation is invariant because the connected group
has no characters. Restriction preserves degree by Chevalley
restriction, including the highest homogeneous part.
Over the regular semisimple open the ordered inverse is the
corresponding marked pullback. General components meet this
open and project birationally, so their image degrees are
bounded by the restricted degree. One can also remove the
finitely many boundary divisors on a model before taking
a general fiber. This proves the same impossibility on the
Lie algebra.

We have excluded a dominant family of the data forced at
\(d=5m\), hence excluded them on a nonempty open by §4.
Intersect the finitely many opens and apply the specialization
argument of [the interpolation theorem](E6_ALL_INTERPOLATION.md)
over a fixed finite constant extension as there. At an exceptional
parameter represented by a point on a proper coset cover, the
residue field over that extension is unchanged by the projection.
The strict range applies if the degree drops. Otherwise the
endpoint proved here applies to the intermediate subset cover,
or the strict ramification inequality applies for transitive
packet projections. This proves §1.

The argument uses standard curve duality, Mordell–Lang, the
Kodaira–Spencer tangent sequence, purity, resolution in
characteristic zero and the project inputs cited above. It is
a project deduction without a claim of priority. The remaining
question is whether one can control the moving poles in
quadratic interpolation when \(d>5m\). The fixed degree-zero
minor and fixed residue scheme used here both require equality.
