# Audit of the E8 wall scaling and the transport of the divisor

This audit checks the [vertical argument](E8_ALL_VERTICAL.md)
against the [original scale estimates](E8_SCALE_SESSION.md),
including its singular angular chart. The [jet check](E8_ALL_COMPETITOR_JETS_REVIEW.md)
gives a second, stronger test for a nonzero quadratic. This
note concerns the geometric and differential steps for which
the finite rank computations alone give no conclusion.

## Which wall hypotheses are used

The selected vertex has nonzero retained D6 highest weight,
so both first layers at zero are positive, by lowering along
the diagram if an end is inactive. Positive covariance makes
the top log gradient locally invertible. In \(x,y\) lowering
letters write \(X=xU_1/a,\ T=yU_8/b\) at first order.
The first-order projective output is \(X-T\), and the small
Jacobian minor has initial equation \(bX+aT=0\) up to a
unit. Eliminating the six transverse outputs does not change
this term. Indeed projective differentiation in a transverse
direction is of order \(O(x,y)\), while transverse-ratio
differentiation in a plane log direction also has positive
order. The transverse block at the corner is invertible.
Solving at fixed projective and transverse ratios therefore
gives the same first-order forms as for strictly dominant
weights. Only the positive first-layer ratios change.
Consequently the centered graph still has a common factor
\(x^r\) in its nonlinear output in the competing radial
variable, with integral Taylor coefficients after this factor
is removed. This uses the implicit solution for the rescaled
projective departure in the original graph argument. No lower
bound on a Hessian of the recovered function \(g\) enters.

At a competing edge both limiting target components are
nonzero by the open B2 direction of the selected vertex.
Here one needs \(0<r\) and the strict height inequality,
which force \(d=Ar<L_*\). The pole comparison by differentiating
along the arc gives \(G_c\to-S_*/d\). Testing the normalized
plane Hessian on the arc velocity \((1,\dot u_c)\) and the
normal \((-k,1)\) bounds it. Their determinant tends to one.
The leading edge character has a finite-order zero, so some
higher Taylor order of the normalized potential is negative.
A positive angular letter is excluded by positivity of the
edge weights with the same radial exponent.

Here and below the retained module of the selected vertex
must be nontrivial. The competing edge estimates only require
a dominant integral highest weight and the conormal and
sheet conditions of the comparison.

* At a negative D7 point the roots outside D6 of radial
  exponent zero have angular exponents of absolute value one.
  The derivative of the regular angular drift is a nonzero
  multiple of \(\operatorname{sech}^2(t/2)\).
* At a negative E7 point off the pin the only possible failure
  would give \(y+y^{-1}=-17/8\). The last section of
  [the pin calculation](E8_E7_PIN.md) applies without a shift
  inequality on any omitted label. In its expansion the
  initial quotient \(70715340\) is a unit at 11. The later
  valuations are at least \(4k/5-3/10>0\) for \(k\ge1\).
  Thus no irreducible E7 edge character vanishes there.
* The older E7 pin-order comparison uses \(d_8+1\ge2\)
  and cannot just be transferred when \(d_8=0\).
  Use the extra \(2G_u/u\) in the radial equation instead.
  Reflection fixes the negative torus point and preserves
  the radial and all six transverse coordinates. The pin
  center \(u_c\) has finite positive order \(\xi\), since
  the angular gradient has nonzero limit. The transverse
  scalar satisfies \(66T_G\sim-2 f_*/u_c\). A repeated
  sheet factor implies rank at most one for the Hessian
  of its pullback, so the invariant transverse scalar of
  that Hessian is zero. In particular
  \(D_vT_G=O(x^r/u_c^2)\). Multiplying the differentiated
  character equation by \(u_c^2\) gives the angular second
  derivative limit \(2 f_*\), since differentiating the
  singular drift contributes \(-2G_u/u_c^2\) on the left.
  The plane trace reduces to the angular entry. Pairing
  either row of the Hessian of \(K\) with \((1,\dot u_c)\)
  gives \(O(x^r)\) by differentiating the conormal equation.
  The angular coefficient in that trace tends to one.

The pin equality \(q=\xi\) is excluded even before using the
corner's lowest Taylor term. With \(V=U+a_0\) the limiting
polynomial \(W\) is even in \(V\), satisfies the three-dimensional
radial equation in \(V\) with the D6 radial part, and has a
nonzero angular derivative at the center. Differentiation gives
\((W_V/V)\) harmonic for the five-dimensional radial equation.
For its top homogeneous part \(T\), the test polynomial
\(V^2\pi T\) with the ordinary scalar \(V\)-Laplacian would
introduce a potential term. One must use the five-dimensional
radial operator. Lift the even polynomial in \(V\) by replacing
\(V^2\) by the squared norm on \(\mathbb R^5\), and use
invariant restriction on D6. Orthogonality to all lower
degrees on the lifted sphere gives the weighted version on
the Cartan with weight \(V^4\pi^2\). For a general lower-degree
test, first average over \(V\mapsto-V\) and D6. Thus \(T\)
is squarefree, by testing against a quotient by a real square.
Complex factors follow by conjugation. Evenness excludes even
one \(V\) factor, so \(VT\) too is squarefree. This is the
top term in the reduced pullback, contradicting its repeated
factor. Hence \(q>\xi\). The remaining estimates set \(\xi=0\)
off the pin and use \(q>\xi\) in both charts.

## Tracking the derivative orders

Let \(\delta=x^\beta\), \(\beta\ge q\), and write
\[
  M=x\partial_x-d-\beta\mathcal E-\dot u_c\delta^{-1}\partial_U,
  \qquad S=MG,\quad K=G_u-kS,\quad j=\nu(K-K_c).
\]
Here \(\mathcal E\) counts total displacement degree and \(M\)
represents a spatial radial derivative on the normalized
character. Spatial derivatives hold the prefactor \(x^d\)
fixed. The chain rule gives
\[
 (1+k\dot u_c)(S-S_c)=
 (x\partial_x-d-\beta\mathcal E)(G-G_c)-\dot u_c(K-K_c).
\]
The prefactor is a unit. In particular
\[
 S-S_c=O(x^\beta)+o(x^j),\qquad
 G_{ss}=O(1)+o(x^{j-\beta}).
\]
This improved estimate is useful when \(2\gamma\ge\beta\).
Starting instead with \(G-G_c=\delta f_cU+O(x^{\beta+\gamma})\)
gives \(S-S_c=O(x^\beta)+o(x^\gamma)\), hence \(j\ge\gamma\)
and \(Y=O(x^\gamma)\). There is no circular dependence.

The angular second derivative gives \(j\le h_\beta=2(\beta-\xi)\).
When applying the radial equation to \(K\), the spatial second
radial derivative at frozen normal is
\[
          M^2 K+\ddot k\,S+2\dot k\,G_{ss}.
\]
In \(\delta^2 M^2(K-K_c)\), every term has at least one
positive-order multiplier besides \(x^j\). In particular the
two angular differentiations cost \(\delta^{-2}\) but bring
\(\dot u_c^2\). The center term after scaling is
\(O(x^{2\beta+r})\). The two correction terms after scaling
are \(o(x^j)\) since \(j\le2\beta\) and \(\dot k,\ddot k=O(x^r)\).
The ordinary drift gives \(o(x^j)\) as well. The pin drift
on \(K\) contributes \(O(x^{j+\beta-\xi})\). The inhomogeneous
term from the differentiated drift has order at least
\(h_\beta\). This proves the harmonic assertion for \(j<h_\beta\).
At \(j=h_\beta\) after the nonlinear potential has been shown
transverse, that term reduces to the same constant as at the
center. Indeed the angular and radial gradients then have
constant limits, and the limiting differentiated regular drift
has no transverse component by D6 symmetry.

For the nonlinear potential, \(\gamma<\beta-\xi\) gives
\(2\beta-\xi>\beta+\gamma\). Thus both the regular and the
possible singular drift have order above the leading nonlinear
potential after scaling by \(\delta^2\). Its harmonicity follows
from the same \(M\) estimate using \(G-G_c-\delta f_c U\).
Here and throughout, \(x\partial_x\) preserves order bounds,
and only finitely many Taylor degrees enter below any fixed
order prior to composition with the target graph.

## The quartic threshold

In the case of a radial quartic and zero limiting quadratic,
let \(a\) be the positive order of the residual quadratic
coefficient, possibly infinite. A quadratic in \(Y\) is a
scalar times the norm by irreducibility. Use
\[
          m=\min(h_\beta,r+4\gamma,r+a+2\gamma).
\]
The uniform lower bound on \(\nu G_i\), together with
\(\nu G_2\ge-\xi\), makes \(\gamma\ge\beta-\xi\) eventually.
Before the first equality with \(\beta-\xi\), every active
slope \(i-1\) is at least two. Thus both finite graph
thresholds increase strictly faster than \(h_\beta\) in that
range. At \(q\) the lower threshold equals \(r<h_q\), and
at \(\gamma=\beta-\xi\) both exceed \(h_\beta\). This proves
existence and uniqueness of the joining scale \(p_*\) within
the required range.

A centered monomial in the graph involving \(S-S_c\) costs,
besides any \(o(x^j)\) part, at least \(r+2\beta\) or
\(r+\beta+2\gamma\). The latter exceeds the average of
\(2\beta\) and \(r+4\gamma\) by \(r/2\). Hence both costs
strictly exceed \(m\). This uses evenness in \(Y\), valid for
D6. At \(\beta=q\) one compares coefficients of the composed
formal series since the centered arguments vanish at the
spatial origin. Thus \(j<m\) would leave the harmonic initial
polynomial of \(K-K_c\) with a repeated factor, an impossibility.
As \(j\ge m>\gamma\), the nonlinear term in \(G\) at order
\(\beta+\gamma\) has zero \(U\)-derivative. This yields
\(Y=x^\gamma\nabla H(Z)+o(x^\gamma)\). The pure \(Y\) terms
at positive \(\gamma\) now give exactly the quadratic, quartic
or their tie in the [transport note](E8_ALL_VERTICAL.md).
The same computation covers a nonzero quadratic with \(a=0\).

## Keeping all eight operators

Use the notation \(N=AG\), \(EN=0\) of
[the operator calculation](E8_ALL_COMPETITOR_JETS.md).
The stripped denominator has form \(A=A_0\) or \(uA_0\),
where \(A_0/\pi(z)\) is an analytic unit. Write \(w_c=1\)
or \(u_c\) respectively. For order \(m_0\ge2\) multiply
\(E\) by \(\delta^{m_0}\), and divide the result by
\(\delta^{30}w_c\). On the moving chart, radial derivatives
with one \(\delta\) each have positive order, even when
their coefficients are differentiated repeatedly. The
logarithmic derivative of \(w_c\) is bounded. For a transverse
leading polynomial, the surviving top operator on its product
with \(\pi\) is \(P_{m_0}^0(\partial_Z)\).

For the smooth part \(G_c+f_c(u-u_c)\), applying the unscaled
operator first still gives an alternating expression with
bounded coefficients, hence divisible by \(\pi(z)\). The
scaled contribution has order at least \(m_0\beta-\xi\),
strictly above \(\beta+\gamma\). This proves the restriction
on \(H\).

For \(K\) independent of \(U\) to leading comparison order,
\(m<h_\beta\) by the angular derivative. Freeze \(k\) and use
\[
         E(AK)=-[E,D_v\log A]N.
\]
This identity follows by commuting the spatial derivative
through the numerator equation. A constant radial shift in
the derivative commutes with \(E\). The regular drift
\(D_v\log A_0\) is smooth because \(v\) has no transverse
part. On the smooth jet of \(G\) use alternation again. On
the remainder, a derivative hitting the drift saves a factor
\(\delta\), giving order at least \(2\beta+\gamma\).
At the pin the \(1/u\) term contributes, up to sign,
\[
          E(N/u)=-u^{-1}[E,u]\,(A_0G).
\]
Here \([E,u]\) has order at most \(m_0-1\). The smooth jet
has order at least \(m_0\beta-2\xi\) by alternation. The
remainder has order at least \(2\beta+\gamma-2\xi\) owing
to the lost derivative. Both are strictly above \(m\).

On the left subtracting \(K_c\) costs at least
\(m_0\beta-\xi\) in order by alternation. For radial derivatives
hitting the moving \(k\) instead of the frozen expression,
split \(AS=AS_c+A(S-S_c)\). The center part has bounded
unscaled coefficients after extracting \(\pi(z)\) by
alternation. The remainder has order at least
\(\beta+\min(\beta,j)>m\), since at least one derivative
hits \(k\) and \(m<h_\beta\). This gives the restriction on
\(Q\) whenever needed, including at \(\beta=q\). If \(j>m\)
then \(Q=0\), which of course satisfies the same equations.

## Descent and transport of a repeated factor

One needs the matched sheet, as in the
[étale incidence argument](E8_HARMONIC_BOUNDARY.md). A point
with the right target and normal alone supplies no repeated
formal factor. Once the repeated factor at the origin over
the coefficient field is known, the following checks justify
the integral and real assertions.

Clear Puiseux denominators and write \(t\) for a uniformizer.
After dividing out scalar order, reduction at \(q\) is
nonzero. Choose a real line with nonzero restriction of this
reduction, prepare along it over \(\mathbb R[[t,Z']]\),
and write \(P\) for the monic polynomial in the chosen line
coordinate. After extension to \(\mathbb R((t))[[Z']]\),
the distinguished factor through the origin can have smaller
degree. Its repeated distinguished factor divides \(P\)
with multiplicity as a polynomial, by uniqueness of the
Weierstrass remainder. This holds also over an algebraic
extension of the coefficient field. Coprime and separable
polynomial factors over \(\operatorname{Frac}(\mathbb R[[t,Z']])\)
stay coprime and separable over this larger fraction field,
so a repeated factor must come from the square part before
extension. Its monic factors have integral coefficients by
normality. In particular the integral maximal square divisor
has a square root \(D\) with zero spatial constant identically.
Its reduction cannot vanish, since the pullback reduction
is nonzero.

The generic spatial order two and nonzero angular quadratic
coefficient force a nonzero linear \(U\) coefficient of \(D\).
A D6 translate differs by a unit with spatial constant one
by comparing this coefficient. Averaging therefore replaces
\(D\) by an invariant associate. When the pullback reduction
is independent of \(U\), degree in \(U\) in the lowest
homogeneous product shows its divisor's lowest form is too.
Specialization to \(U=0\) preserves this form.

At a smaller radius each initial form of \(D\) is polynomial
and nonconstant. If \(k\) is the lowest degree of \(D\bmod t\),
no term of degree above \(k\) minimizes its scaled order.
Finitely many transitions suffice. Moving toward \(q\),
the highest form at a transition becomes the lowest at the
next one, by minimizing order plus degree times \(\beta-q\).

At \(p_*\), or anywhere \(Q_U\ne0\), the divisor divides a
nonzero harmonic polynomial \(Q_U\). Its highest form takes
both signs by testing on the sphere against the lower-degree
quotient with weight \(\pi^2\). If \(Q_U=0\) and the quadratic
coefficient survives, the [independent quadratic exclusion](E8_ALL_COMPETITOR_JETS_REVIEW.md)
already applies. It allows either sign, and any simultaneous
quartic has strictly higher lowest degree.

For a pure fourth power, the compact lift is legitimate by
invariant restriction and the radial Laplacian, as in the
[harmonic lemmas](E8_HARMONIC_BOUNDARY.md). On the regular
Cartan the lifted gradient is tangent to the Cartan by
invariance, so the fourth power and the polynomial quotient
lift exactly by density. The sign-transfer argument can
be checked without any regularity assumption on the zero
set. If the highest part is weakly one sign and the lowest
part takes both signs, the strict opposite-sign set \(E\)
of the lifted divisor is nonempty with density zero at infinity.
For every affine support of \(\|\cdot\|^4\), the positive
part of the corresponding harmonic difference on \(E\),
extended by zero, satisfies the local mean inequality even
at boundary points, where its value is zero. For its ball
supremum \(M\), the inequality
\[
  M(R/2)\le 2^{66}
       \frac{\operatorname{vol}(E\cap B_R)}{\operatorname{vol}(B_R)}M(R)
\]
contradicts any polynomial growth bound unless \(M=0\).
Taking all supports gives \(Q'-\|Y'\|^4\ge0\) on \(E\).
The difference is superharmonic and strictly positive in
\(E\), since its Laplacian is strictly negative on a dense
open subset. In an interior ball tangent to the complement,
the Hopf lemma applies to the **ball**, whose boundary is
smooth. Its derivative conclusion contradicts vanishing of
the full gradient on the divisor. Thus the highest form
takes both signs. This argument passes a sign change all the
way to the lowest form at \(q\).

For the terminal pure quartic the
[finite low-degree implication](E8_ALL_QUARTIC.md) and the
degree bound make \(Q_{4l-4}=0\) in the presence of the
candidate square. The nonzero real squared norm of \(\nabla H_l\)
can then have no sign-changing real factor, since its zero
set has codimension at least two by
[the gradient argument](E8_ALL_COMPETITOR.md). This completes
the sign check. The nonradial quartic and the
[axis contact test](E8_ALL_AXIS_CONTACT.md) use only the
principal repeated factor and are separate inputs here.

## Scope

The calculations above check the order and divisibility
arguments, including the interaction of the singular angular
factor with the higher operators. The geometric hypothesis
of a dominating matched critical incidence, the moment and
quartic certificates, and the individual permutation-group
bounds come from the linked arguments. No inference from
a finite sample of highest weights enters this scale audit.
