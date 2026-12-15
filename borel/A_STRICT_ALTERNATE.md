# A projective differential at the primary reciprocal slice

These are project deductions for the [strict type A problem](A_STRICT_SESSION.md).
The base is the ordered Cartan of \(\mathrm{SL}_n(\mathbb C)\),
\(r=n-1\ge4\). We use the trace-normalized character gradient
on the effective torus, with character lattice \(Q+\mathbb Z\lambda\)
for highest weight \(\lambda\). The gradient formula, the real
vertex and the generic conormal argument enter via the
[real comparison](REGULAR_REAL_ODDNESS.md) and the
[primary chart](A_STRICT_PARITY.md). The comparison can be to a
different strictly dominant weight. Signs and trace constants may
be absorbed in the real nonzero multipliers.

## Main conclusion for a nonzero radial pairing

Take the primary chart, writing \(V\) for the real sum-zero space,
\(K=\lambda^\perp\), \(\pi:V\to K\) for orthogonal projection,
\(\lambda=\sum a_i\alpha_i\), \(A=\sum a_i\), \(a_i>0\).
The marked target and normal satisfy
\[
  \epsilon^A y=\lambda+\epsilon Y+O(\epsilon^2),\qquad
  v_\epsilon=v+O(\epsilon),\qquad v\in\mathbb P(K).
\]
The \(r-2\) independent angular parameters \(z\) give general \(v\)
in a fixed real sign chamber. Choose a local vector representative.
Consider a real Puiseux family of critical competitors \(s\) satisfying
\[
    D\Phi(s)=y,\quad D^2\Phi(s)v_\epsilon=0,\qquad
    w=-\operatorname{res}\dot{\log s},\quad
    \dot{\ }=\epsilon\partial_\epsilon .
\]
All leading data and subsequent coefficients are algebraic over
the angular function field. Assume that the monomial height of
the competitor exceeds \(A\) and that
\[
                          (\lambda,w)\ne0.                     \tag{1}
\]
These results use no parity condition on the Puiseux denominators.

Put \(g(X)=\epsilon^A\Phi(s\exp X)\), \(G=D_Xg\). Use the
[transverse scale](A_STRICT_TRANSVERSE_SCALE.md) with just the
primary order, and let \(p\) be the maximal positive order at a root
wall, or zero. In this note the transverse scale is
\[
        b=\max_{m\ge1}\frac{1-\nu D^m(\pi G)(0)}{m}.
\]
Adjust the \(r-2\) angular velocities into \(K\) by adding multiples
of the radial velocity. Let \(c\) be their largest elementary-divisor
order and \(k\) its multiplicity.

**Theorem.** Under (1), \(c=b>p\). At this radius the polynomial
\[
        P(X)=\operatorname{res}\epsilon^{-1}
                        \pi G(\epsilon^c X)
\]
depends on at most \(k+1\) variables and takes values in a translate
of a \((k+1)\)-plane. As a map in these variables its Jacobian is
nonzero and has an irreducible factor through the origin of degree
at least \(k+2\) over the algebraic closure of the coefficient field.
In particular \(\deg P\ge3\).

If \(c>1+2p\), the [cycle formula](A_STRICT_CYCLES.md) and
[dimension bound](A_STRICT_PARITY_CYCLES.md) therefore give
\[
                         k\ge3,\qquad 3\le\deg P\le k .
\]
Indeed the full limiting potential from the cycle formula has
gradient killed along the same slow directions as the projected
gradient. To see this, its gradient is independent of \(w\) by
radial differentiation since \(c>1\). The gradient has zero
component along \(w\), since its constant term is zero and its
derivative is symmetric. Thus \(\pi\) is injective on its values
by (1). The effective dimension of the potential is at most \(k+1\).

## A degree obstruction from the slice

Write \(b_i=\alpha_i(v)\), \(\sum a_i b_i=0\), and
\[
                     R(v)=C\prod_i |b_i|^{a_i/A}
\]
with a fixed nonzero constant. The marked first transverse targets
\(\bar Y=\pi Y\) are \(dR(v)\) in \(K\), after the choice of \(C\).
Euler's identity gives \(v\cdot\bar Y=R(v)\).
The differential of \(v\mapsto dR(v)\) on projective directions
is injective, and \(dv\cdot d\bar Y\) is definite on the real
parameters, by the weighted-variance computation in the primary
chart. In particular the Zariski closure \(M\) of this sheet is
an irreducible hypersurface in \(K_\mathbb C\), and at a general
point the projective normal recovers \([v]\). These statements
are for the chosen component if the equation defining \(R\) by
clearing powers is reducible.

There is an explicit nonzero rational top differential \(\Omega\)
on \(M\) which is regular at every divisorial valuation, even on
pulling back to any dominating function field. In homogeneous
coordinates \(z_1',\ldots,z_{r-1}'\) on \(K\), take
\[
   \Omega=\frac{R(v)}{\prod_i b_i}
       \sum_j(-1)^{j-1}z'_j\,dz'_1\wedge\cdots
                        \wedge\widehat{dz'_j}\wedge\cdots
                        \wedge dz'_{r-1}.
                                                        \tag{2}
\]
Homogeneity and contraction with the Euler vector show this is
well defined. At any such valuation scale the coordinates to be
integral with one a unit. The \(r\) hyperplanes \(b_i=0\) on
\(\mathbb P(K)\) have simple normal crossings since any \(r-1\)
of the forms are independent. Thus the factor after removing
\(R\) has at worst a logarithmic pole, by choosing the vanishing
linear forms as part of local coordinates. Indeed a wedge of log
differentials has at most a simple pole in a uniformizer. If any
\(b_i\) vanishes in residue, \(R\) has strictly positive integral
order by its power identity. Otherwise everything is regular.
This proves the assertion without assuming the projective closure
of the slice smooth.

Here is the precise moving-family consequence. Let \(L\) be the
algebraic closure of \(\mathbb C(z)\) for the angular parameters,
of transcendence degree \(r-2\). Suppose an irreducible affine
hypersurface \(S/L\), of dimension \(k\ge1\) and degree \(\delta\),
maps rationally to \(M\), dominantly over \(\mathbb C\), with
differential rank \(k\) over \(L\). Then
\[
                            \delta\ge k+2.                     \tag{3}
\]
Indeed wedging the pullback of (2) with a suitable \(k\)-fold
wedge of \(dz_i\) gives a nonzero absolute top form on \(L(S)\).
This follows from the two rank conditions by linear algebra.
Dividing out the volume of the base \(dz_1\wedge\cdots\wedge dz_{r-2}\)
gives a relative top form regular at every geometric divisorial
valuation trivial on \(L\). The base differentials remain independent
in the residue field in characteristic zero.

For clarity, this last form cannot exist when \(\delta\le k+1\),
even for singular \(S\). Take a general linear projection of the
projective closure from a point outside it to \(\mathbb P^k\),
using affine coordinates \(u_1,\ldots,u_k,t\) with center the
\(t\)-direction at infinity. The minimal polynomial of \(t\) is
monic of degree \(\delta\), the coefficient of \(t^{\delta-j}\)
having degree at most \(j\) in \(u\). Hence \(t\) has poles of
order at most the pullback of the hyperplane at infinity. Multiply
the form by \(t^j\), \(0\le j<\delta\), and take traces to
\(L(u)\). Each trace is regular on affine space with pole order
at most \(j\) at infinity. Indeed regular top forms trace to
regular top forms in codimension one. In a local parameter of
ramification index \(e\), the pulled-back base volume has order
\(e-1\). The coefficient of a regular form in that volume thus has
order strictly greater than \(-e\), so its trace has integral order
at least zero. Multiply by the local equation of infinity to
power \(j\) to apply this there as well. A nonzero regular top form
on affine \(k\)-space has pole order at least \(k+1\) at infinity,
as seen by changing coordinates. Thus all these traces vanish
if \(\delta\le k+1\). The powers of \(t\) form a field basis, so
nondegeneracy of the trace pairing gives the contradiction.
The same proof excludes a moving family parametrized by affine
\(k\)-space itself.

## Getting a positive-dimensional family at scale \(c\)

All velocity calculations use the logarithmic source frame and a
common ramified series field. Formal derivative and residue operations
are coefficientwise. The leading scalar obeys
\[
  (A-\dot{\ })g(0)=-G(0)\cdot\dot{\log s},\qquad
             \operatorname{res}g(0)=(\lambda,w)/A .
\]
The first equality excludes a pole. For any angular derivative
\(\partial\), we have \(\partial g(0)=\lambda\cdot\partial\log s+
O(\epsilon)\). Differentiating the radial equality in the angular
parameter gives \(A\partial g(0)=O(\epsilon)\) by cancellation.
Consequently
\[
     D_i=\partial_{z_i}+l_i\dot{\ },\qquad
     l_i=-\frac{\lambda\cdot\partial_{z_i}\log s}
                    {\lambda\cdot\dot{\log s}}=O(\epsilon)
\]
give angular velocities in \(K\). Their columns have full rank by
differentiating \(\epsilon^{-1}\pi G(0)\), whose retained angular
differentials are independent. The maximal elementary-divisor order
\(c\) is strictly positive. At order zero the leading torus units
lie on the singular locus of the proper exposed face character
together with a fixed value of their \(\lambda\)-monomial. The
first assertion follows from the larger height and the exposing
Euler derivative. That locus has codimension at least two by the
[reduced-face argument](UNIVERSAL_TORUS_DECK_THEOREM.md).
The monomial is constant by the angular equality just proved,
and its level cuts dimension once more by (1), since scaling by
\(w\) preserves the singular locus. Thus the order-zero rank is
at most \(r-3\).

Use integral invertible column operations to obtain derivations
\(E_i\) with
\[
            E_i\log s=\epsilon^{\beta_i} u_i,\quad
       \bar u_i=\operatorname{res}u_i\text{ independent},
                   \qquad 0\le\beta_i\le c.
\]
Such operations can be made by valuation-ring elimination. Put
\[
    T=\langle w,\bar u_i:\beta_i<c\rangle,\quad
    E=T^\perp,\quad L_0=\pi E,\quad m=k+1 .
\]
Both \(E,L_0\) have dimension \(m\) by (1).

Follow the successive formal flows of the \(k\) derivations with
\(\beta_i=c\), with the following adjustment. Freeze the plane
\(L_0\) at the initial point. At the moving point subtract from
each fast derivative an integral combination of the slower ones
so that the corresponding log velocity belongs exactly to \(L_0\).
Indeed project the normalized slow columns onto \(K\cap T\)
at the initial point. The matrix is invertible at the initial
residue, so it stays invertible in the formal parameters. Solving
against a fast column uses coefficients of order at least
\(c-\beta_j>0\) on the unnormalized slow derivatives. Equivalently
one may use independent formal coordinates about the generic
starting point, with the initial projections held constant during
Taylor expansion. The resulting displacement of \(\log s\) has
order at least \(c\) in each coefficient of the flow parameters.
Indeed the derivations preserve orders and have velocities of
order \(c\). Write \(X\) for the reduction after division by
\(\epsilon^c\). Its derivative at zero projected to \(E\) has
rank \(k\), by the independence of the residues. The ratio of the
new \(\epsilon\) to the old one is \(1+O(\epsilon)\). The marked
transverse targets along the flows give a \(k\)-parameter family
\(\bar Y'\in M\) with independent first derivatives, because the
reductions of the changes in \(z\) are independent.

The space \(T\) stays fixed along these flows. Here is a check
which does not require commuting the \(E_i\). A transformed slow
velocity, pulled back by the inverse flow on coefficients, differs
from the corresponding original velocity by \(O(\epsilon^c)\)
if the derivation itself is transported by conjugation. Equivalently,
apply the original slow derivation to the displaced log point.
Its difference from the original slow velocity is \(O(\epsilon^c)\).
The chain rule expresses it as an integral combination of all the
new angular columns and the radial column. At orders less than \(c\)
the fast columns do not contribute, and the slow columns together
with the radial one have independent normalized residues. Dividing
by the original slow order thus includes each original slow residue
in the new span. Equal dimensions give equality.

Moreover \(\bar Y'\) lies in \(\bar Y+L_0\). At a fast column the
full scaled Hessian \(J=D_XG(0)\) satisfies
\(J u_i=O(\epsilon^{1-c})\), with leading transverse coefficient
the corresponding derivative of \(\bar Y\) at order \(1-c\).
For a slow column \(J u_j=O(\epsilon^{1-\beta_j})\). By symmetry,
at order \(1-c\) the leading transverse coefficient of a fast
column pairs to zero with \(\bar u_j\), since \(u_j\in K\).
These slow vectors span \(K\cap T\), whose annihilator in \(K\)
is \(L_0\). Applying this along the flows proves the assertion.

Two useful consequences of strict curvature now hold.
The normal \(v'\) is generically nonzero on \(L_0\), since
otherwise \(dv'\cdot d\bar Y'=0\) along the family. Also **no
nonzero constant vector in \(L_0\) is killed by every \(v'\)**.
Indeed the tangent span is \(L_0\cap(v')^\perp\) of dimension \(k\).
Such a constant vector would belong to it and be killed by all
the differentials \(dv'\), contrary to the definiteness of
\(dv'\cdot d\bar Y'\). The formal versions follow by evaluating
near a general real point, or by the nonzero determinant of that
form in the formal field.

## Divergence at scale \(c\) is impossible

Let \(a\) be the least order of the nonconstant coefficients of
\(\pi G(\epsilon^c X)\) and put
\[
        B(X)=\operatorname{res}\epsilon^{-a}\pi
                  \big(G(\epsilon^c X)-G(0)\big).
\]
The finite exponential sum and \(c>0\) give a polynomial residue.
The fast column calculation gives \(a\le1\). The polynomial \(B\)
is independent of directions in \(T\). Indeed differentiating
the positive-degree terms by any slow derivation preserves their
order bound. The chain rule contributes a spatial derivative
multiplied by \(\epsilon^{\beta_i-c}\), and elsewhere only bounded
Euler and scalar terms. For the constant coefficient the projected
angular derivative is \(O(\epsilon)\) and hence still \(O(\epsilon^a)\).
Use \(\dot{\ }\) identically for \(w\).

Write \(\operatorname{pr}_E\) for orthogonal projection. There is
a potential \(H\) on \(E\) without constant or linear term such that
\[
                     B(X)=\pi\nabla H(\operatorname{pr}_E X).
                                                            \tag{4}
\]
Indeed on \(K\) the derivative of \(B\) is symmetric by the
gradient property. It kills \(T\cap K\), hence takes values in
\(L_0\). The projection \(K\to E\) is surjective, with transpose
\(\pi|_E\). Consequently \((\pi|_E)^{-1}B\) on \(E\) has symmetric
derivative. This proves (4).

Suppose \(a<1\). Evaluating at the displaced points gives \(B(X)=0\)
on the \(k\)-parameter family, since the actual transverse outputs
have order at least one. Thus \(\nabla H\) vanishes on an irreducible
hypersurface \(S\) in the \(m=k+1\) variables of \(E\), the Zariski
closure of the projected formal family. The dimensions follow from
the differential rank and \(B\ne0\). The family starts at zero, so
\(H\) vanishes on \(S\). Its defining prime occurs at least twice
in \(H\). It can be taken real, since the family is real and
irreducible over the algebraic closure by taking the kernel in
the formal series field there.

We show that any such prime must be linear. The differential
equation used throughout this step is
\[
     \Delta g=\kappa g-d\cdot G,\qquad
     d(X)=\sum_{\alpha>0}
        \frac{s^\alpha e^{\alpha(X)}+1}
             {s^\alpha e^{\alpha(X)}-1}\alpha .
                                                         \tag{5}
\]
This is the radial Weyl equation from the two alternants.

### At and beyond a moving root wall

If \(a\le0\), the nonconstant full gradient has least order \(a\)
as well. To check this, any still lower coefficient would be radial,
parallel to \(\lambda\), and invariant in direction \(w\) by radial
differentiation, now on the full series. By symmetry a gradient
parallel to \(\lambda\) depends only on \(\lambda(X)\), which
contradicts (1) for a nonconstant coefficient. At order \(a\)
the full variation is also independent of \(w\), hence perpendicular
to \(w\) by symmetry and vanishing at zero. Its projection is (4),
so the full variation equals \(\nabla H\).

Scale (5) by \(\epsilon^{c-a}\) after substitution. At the limit
the potential \(H\), with the linear term \(\lambda\cdot X\)
added when \(a=0\), satisfies the weighted harmonic equation
\[
      \Delta U+2\sum_{\alpha\in I}
                 \frac{\partial_\alpha U}{\alpha(X)+d_\alpha}=0,
      \qquad I=\{\alpha>0:\nu(s^\alpha-1)\ge c\}.
\]
Here \(d_\alpha=\operatorname{res}\epsilon^{-c}(s^\alpha-1)\).
The scalar term tends to zero since \(g(0)\) is bounded and
the variation of the scaled potential has order at least \(c+a\).
In particular the top homogeneous part of \(H\) is weighted
harmonic with central walls \(\alpha(X)=0\).

Such a real top form cannot have a repeated real factor. Indeed
the walls are exactly the positive roots inside clusters of letters
whose ratios are one to order at least \(c\). The form is invariant
under the corresponding reflection groups, by the original
permutation invariance and taking the highest terms after the
bounded affine shifts at this scale. Alternatively the centered
weighted harmonic equation forces reflection invariance. For the
odd part at a wall the lowest odd power \(l\) of a normal
coordinate would contribute a nonzero term with coefficient
\(l(l+1)\) at power \(l-2\), at a general wall point. The
operator with central walls maps invariant polynomials to
invariant polynomials and lowers degree by two. In polar
coordinates its spherical part is self-adjoint for density
\(\prod_{\alpha\in I}\alpha^2\), by the divergence form, and its
degree-\(j\) radial eigenvalue is
\(j(j+r+2|I|-2)\). Integration by parts and induction therefore
give orthogonality on the sphere to every lower-degree invariant
polynomial. Group averaging gives the same for arbitrary
lower-degree polynomials. A real square factor contradicts this
on testing against the complementary factor. This excludes \(a\le0\).

The same radial argument excludes poles and nonconstant order-zero
terms of the full gradient if \(a>0\). Hence
\(G(\epsilon^c X)=\lambda+o(1)\). In particular \(c>p\), since
otherwise a bounded displacement to a root wall would make an
output root pairing zero, impossible by regularity of \(\lambda\).

### The drift and the possible quartic

Differentiate (5), project to \(K\) and scale. As in the
[transverse estimate](A_STRICT_TRANSVERSE_SCALE.md), now with
order \(a\) in place of one, this gives
\[
 \Delta B=-\operatorname{res}\epsilon^{2c-a}
                \pi(Dd)(\epsilon^c X)\lambda .
                                                        \tag{6}
\]
The expression after the residue symbol is integral. In detail,
the projected derivative of \(G\) has order at least \(a-c\),
so the part multiplied by \(d\) disappears since \(c>p\).
The transverse part of \(G\) has order at least \(a\), and
\(Dd\) has order at least \(-2p\). Its contribution therefore
disappears too. The radial coefficient is a unit of residue one,
giving both integrality and (6).

For \(p>0\), \((Dd)(0)\lambda\) has leading order \(-2p\).
Indeed the leading coefficient paired with \(\lambda\) is
\(-2\sum \alpha(\lambda)^2/d_\alpha'^2\) over maximal pins,
where \(d_\alpha'=\operatorname{res}\epsilon^{-p}(s^\alpha-1)\).
This is nonzero by reality. That coefficient is perpendicular to
\(w\) since the roots involved kill \(w\), so projection preserves
its order by (1). Hence \(a\le2(c-p)\) and \(\Delta B\) is constant.

If \(p=0\), one has \(a\le3c\). Otherwise both \((Dd)\lambda\)
and \(D^2(d\cdot\lambda)\) vanish at the limit. Indeed (6) first
forces vanishing after projection and (1) removes that projection
since every surviving root kills \(w\). The off-diagonal entries
of the second expression at a tied pair are nonzero constants
times \((\lambda_i-\lambda_j)z(z+1)/(z-1)^3\), where \(z\) is
the limiting ratio. Thus the only ties are isolated opposite
pairs. The first expression cannot vanish on such a pair. At
least one tie exists because a unique leading monomial cannot
cancel.

Consequently \(\Delta B\) has degree at most one. When its linear
part may be nonzero, \(a=3c\) and \((Dd)(0)\lambda\) has zero
residue. There is an additional trace cancellation. The denominator
alternant \(\mathcal D\) is a Laplace eigenfunction and
\(d=2D\log\mathcal D\), so
\[
             \Delta d=-(Dd)d .
\]
In particular
\(\operatorname{res}\lambda\cdot\Delta d=0\) here. The linear
part in (6) before projection is the matrix
\(-\operatorname{res}D^2(d\cdot\lambda)\). It kills \(w\). By
(1), symmetry and (4), it therefore equals the unprojected
linear part of \(\nabla\Delta H\) on \(V\). Its trace is zero
by the additional cancellation. Thus \(\Delta^2H=0\) in this
case as well.

If \(\deg H>4\), the highest part is harmonic by (4) and (6),
excluding any repeated real factor as above. In degrees at most
four, a repeated prime of degree at least two requires a quartic
which is a constant times the square of a quadratic. Its leading
form has nonzero spherical mean, contrary to \(\Delta^2H=0\).
For instance the mean of a homogeneous quartic is a positive
constant times its iterated Laplacian by integration in a ball.
The prime defining \(S\) must therefore be linear.

The multiplicity in \(H\) is either two or three. Indeed a fourth
power is excluded by the same mean calculation.

### Using the conormal before reduction

Work on the frozen plane \(L_0\). The projection \(L_0\to E\) is
invertible, since its transpose is \(\pi|_E\). Thus the reduced
fast family in \(L_0\) fills a hyperplane. Choose orthonormal
coordinates \((Z,t)\) on \(L_0\), \(Z\in\mathbb R^k\), with
this hyperplane \(t=0\). After reparametrization the actual
displacement divided by the original \(\epsilon^c\) is precisely
\((Z,t_\epsilon(Z))\), with \(t_\epsilon=o(1)\). This follows
from formal inversion in the flow variables, since the reduced
derivative in \(Z\) is invertible. The coefficients of the
formal parameter series are integral Puiseux series. They may
equivalently be viewed as series in a common root of \(\epsilon\)
with coefficients in the formal parameter ring.

Consider
\[
   P_\epsilon(X)=\epsilon^{-1}\operatorname{pr}_{L_0}
                            G(\epsilon^c X),\qquad X\in L_0 .
\]
Its coefficient at order \(a-1<0\) is the gradient on \(L_0\)
of \(H(\operatorname{pr}_E X)\), and each coefficient is polynomial
in \(X\). On the formal family \(P_\epsilon\) is bounded with
reduction \(\operatorname{pr}_{L_0}\bar Y'\). Therefore its Jacobian
on all tangent vectors \((h,\partial_h t_\epsilon)\) is bounded
as well, by differentiating this integrality.

It is bounded also on a vector with nonzero limiting \(t\)-component.
For this use the actual normal \(v'_\epsilon\) at the displaced
point. Subtract a multiple of the corresponding radial velocity
\(\dot{\log s}\) to put it in \(K\). The multiple is
\(O(\epsilon)\) by (1). Then subtract integral multiples of the
normalized slow angular columns to put the result in \(L_0\).
This gives a vector reducing to \(\operatorname{pr}_{L_0}v'\).
Its last component is generically nonzero by the strict curvature
consequence above. Here we may pass to the field of fractions
of the formal parameter ring. The actual conormal is killed by
the full spatial Jacobian. After scaling by \(\epsilon^{c-1}\)
the discarded radial contribution has order at least \(c\),
and every discarded slow contribution has order at least
\(c-\beta_j>0\). Thus \(DP_\epsilon\) on this extra vector
is \(o(1)\). Together the vectors form a basis even in residue,
so the entire restricted Jacobian is bounded along the family.

For multiplicity two this is impossible. The leading \(tt\)
entry of the potential's Hessian does not vanish generically on
the hyperplane. For multiplicity three write the leading potential
as \(t^3 L(Z,t)\) with \(L(Z,0)\ne0\) as a polynomial. The scalar
equation
\[
           \epsilon^{1-a}\partial_t(P_\epsilon)_t(Z,t)=0
\]
has simple root \(t=0\) in residue over the rational function
field in \(Z\). Its lift \(t_0\) has rational coefficients in that
field by successive solution. The boundedness just proved gives
\(t_\epsilon-t_0=O(\epsilon^{1-a})\) by the unit divided difference.
Substituting \(t_0\) for \(t_\epsilon\) leaves all reductions of
\(P_\epsilon\) unchanged. Indeed its Jacobian is bounded at
\(t_\epsilon\), and higher derivatives have order at least \(a-1\).
It follows that \(\bar Y'\) is rational in \(Z\), since its
component perpendicular to \(L_0\) is fixed. This is an impossible
moving affine-space parametrization in (3). To check dominance,
its identities hold in the formal parameter field and the family
passes through the original generic \(\bar Y\), even if a rational
expression obtained in the computation has a denominator there.
Its differential has rank \(k\). This excludes \(a<1\).

## Applying the degree obstruction

We have \(a=1\). Since a nonconstant coefficient attains the
order, \(b=c\), and the wall exclusion above proves \(c>p\)
also for \(a=1\). On \(L_0\) the polynomial \(P\) maps the
formal family to \(\bar Y'\). If its derivative generically
has rank only \(k\), its irreducible image closure is exactly
the closure of that family. Restricting \(P\) to a general
\(k\)-plane would give a moving affine-space parametrization,
again impossible. Thus its determinant in these \(m\) coordinates
is nonzero. On the formal family it vanishes, since the limiting
normal \(v'\) annihilates the full derivative and is generically
nonzero on \(L_0\). This follows either from the scaled
conormal calculation above or by replacing the exact normal
with \(v'+O(\epsilon)\) when the full scaled gradient reduces
to the constant \(\lambda\). The latter replacement has zero
effect after differentiating in \(X\) and dividing by \(\epsilon\).

The Zariski closure of the formal family is therefore a hypersurface
component of this determinant. Its image is dominant over
\(\mathbb C\) and has rank \(k\) over the angular coefficient
field as before. Apply (3) to obtain the theorem, since
\((k+1)(\deg P-1)\) bounds the degree of the determinant.

This does not treat \(\lambda\cdot w=0\) or rule out the
higher-degree hypersurface in the conclusion. In particular it
is an obstruction to additional real competitors, without an
all-rank oddness assertion.
