# Transport of a real divisor for E8 walls

We give the change required in [the scaling argument](E8_SCALE_SESSION.md)
for weights on arbitrary walls with nonzero D6 restriction.
The [corner argument](E8_ALL_COMPETITOR.md) replaces divergence
at all boundary points by divergence away from finitely many
vertices. No minimum or Hessian sign is assumed. This note
handles a nonzero quadratic of either sign, and a zero quadratic
followed by a nonzero **radial** quartic. The nonradial quartic
requires only the first reduction, with no sign transport.

## Common reduction

Use the coordinates, centers and \(x\)-orders of that scaling
argument, including its pin addendum. The graph calculation is
unchanged with \(U_0,V_0\) replaced by the two positive first-layer
ratios \(U_1,U_8\) of the corner argument. The inverse of the
retained log gradient is nonsingular by positive covariance.
In the fixed radial slice the specified graph pulls back to
\[
  \mathcal L=K-K_c-x^r B_x(S-S_c,Y),\qquad
  B_0(0,Y)=g(Y)-g(0).
\]
A fixed real scalar on the argument and common nonzero real
multiplier of the difference are understood. \(B_x\) is centered
to order at least two, integral in the Puiseux valuation and
D6 invariant. In particular it is even in \(Y\).

Write \(\xi=0\) off the pin and \(\xi=\nu u_c\) at the pin.
The angular estimates use only the centered graph and hold with
\(x^{2\xi}\mathcal L_{uu}(0)\to C\ne0\). Keep
\(q>\xi,\ \gamma(\beta),\ h_\beta=2(\beta-\xi)\) as there.
At \(\beta=q\), \(\gamma=0\), the comparison with
\(\min(h_q,r)\) uses no Taylor information beyond centering.
In particular the leading nonlinear part of \(G\) is transverse,
\(x^q H(Z)\), radial harmonic and nonzero. If \(h_q<r\)
the angular implicit elimination would make \(g(\nabla H)\)
polynomial. For \(h_q\ge r\) the first reduction is
\[
             Q(U,Z)-g(\nabla H(Z))+g(0).                     \tag{1}
\]
It is nonzero. If \(Q\) depends on \(U\), the repeated divisor
would force the critical-value identity. Both exclusions follow
from [the corner argument](E8_ALL_COMPETITOR.md), §3. Equality
\(h_q=r\) gives such dependence by \(Q_{UU}(0)=C\).
Thus we need only consider \(h_q>r\) and \(Q=Q(Z)\). Here
\(H,Q\) lie in the [restricted spaces](E8_ALL_COMPETITOR_JETS.md).

We spell out what happens to the divisor. Use the integral
series at \(q\), cleared of scalar order. Work over a complete
real power series valuation ring after clearing Puiseux
denominators. The [preparation argument](E8_HARMONIC_BOUNDARY.md)
gives a repeated factor over that ring through the generic
spatial origin. Indeed for the first monic preparation take
a repeated monic factor through that origin over the fraction
field with the complementary variables formal. Monic division
makes it divide the first polynomial there with multiplicity.
Equivalently take the gcd of this first polynomial with its
derivative over the fraction field of the *integral* coefficient
ring. The gcd commutes with extension of coefficient fields
by Bézout, and its monic factors before extension are integral
by normality. In particular the square part over the integral
ring still has a factor through the generic origin, by the
squarefree decomposition in characteristic zero. Its real
square root \(D\), up to a unit, has zero spatial constant
term identically. Its reduction is nonzero by (1).

Over the fraction field the spatial order is exactly two for
\(\mathcal L\), since its angular second derivative is nonzero.
Thus \(D\) has a nonzero linear \(U\) coefficient there. Under
each D6 element it changes by a unit, whose spatial constant
is one by comparing that coefficient. Averaging consequently
gives an invariant associate. In (1) one can specialize this
divisor to \(U=0\). Its lowest part is independent of \(U\)
since its square divides the nonzero initial form in \(Z\)
alone, so it remains a nonunit through zero after specialization.
This is all the [quartic test](E8_ALL_QUARTIC.md) and
[axis calculation](E8_ALL_AXIS_CONTACT.md) need.

## Adapting the radii when the quadratic vanishes

For a nonzero quadratic use the original threshold
\(\min(h_\beta,r+2\gamma)\). Otherwise suppose
\(g_4(Y)=c_2\|Y\|^4,\ c_2\ne0\). Write \(a>0\) for the
order of the coefficient of \(\|Y\|^2\) in \(B_x(0,Y)\), or
\(+\infty\) if identically zero. Put
\[
     m_\beta=\min(h_\beta,r+4\gamma,r+a+2\gamma).
\]
Use \(\beta\) from \(q\) up to the first equality \(p_*\)
of \(h_\beta\) with the lesser of the other two entries.
The equality exists and is unique. Initially \(h_q>r\).
The slopes of \(\gamma\) are at least one and at least two
while \(\gamma<\beta-\xi\), since \(\nu G_2\ge-\xi\).
For large \(\beta\) the slope minimum gives
\(\gamma\ge\beta-\xi\) by the uniform lower bound on the
orders of Taylor coefficients. Equality with the threshold
therefore occurs strictly before this and throughout the
interval \(\gamma<\beta-\xi\).

The same differentiated character estimates apply up to \(p_*\).
Let \(j\) be the order of \(K-K_c\). In the notation of
equation (7) of the scaling argument,
\[
  \gamma\le j\le h_\beta,\qquad
  S-S_c=O(x^\beta)+o(x^j),\qquad Y=O(x^\gamma).
\]
If \(j<m_\beta\), the leading polynomial of \(K-K_c\) is
harmonic. The extra terms of the graph involving \(S-S_c\)
cannot interfere at order \(j\). Besides terms containing
\(o(x^j)\) they have orders at least \(r+2\beta\) or
\(r+\beta+2\gamma\) by evenness. The latter strictly exceeds
\(\min(2\beta,r+4\gamma)\) by taking the average of those
two entries. Thus \(j<m_\beta\) would give a harmonic polynomial
with a repeated divisor, impossible. This proves
\(j\ge m_\beta>\gamma\), so the leading nonlinear term of
\(G\) is \(x^{\beta+\gamma} H(Z)\), \(Y\) starts with
\(x^\gamma \nabla H\), and terms involving \(S-S_c\) are
strictly above threshold also when \(j\ge m_\beta\).

For \(q<\beta\le p_*\) we now obtain
\[
           Q(U,Z)-b_1\|\nabla H\|^2-b_2\|\nabla H\|^4,       \tag{2}
\]
at order \(m_\beta\). Here \(H,Q\) can depend on the scale.
Keep precisely the terms attaining threshold, including both
at a tie. At least one \(b_i\) is nonzero. The old nonvanishing
quadratic case has only \(b_1\). The operator
\(\partial_U^2+\mathcal D_Z\) kills \(H\) and kills \(Q\)
except at \(p_*\), where it gives \(C=Q_{UU}(0)\ne0\).
The degree of \(H\) is greater than two since \(\gamma<\beta-\xi\).
Hence (2) cannot vanish. Its highest gradient-power term has
constant weak sign and is nonzero, so cannot be a homogeneous
harmonic of its positive degree by orthogonality.

We need one refinement when (2) is independent of \(U\)
and \(b_1\ne0\). The restricted-space proof still gives
\(H,Q\in\bigoplus_m V_m\). In detail \(m_\beta<h_\beta\)
here. In §1 of [the operator calculation](E8_ALL_COMPETITOR_JETS.md)
replace \(q\) by \(\beta\), the nonlinear remainder order
by \(\beta+\gamma\) and the comparison order for \(K-K_c\)
by \(m_\beta\). The smooth jet of \(G\) contributes order
at least \(2\beta-\xi>\beta+\gamma\). The regular commutator
on the remainder contributes at least \(2\beta+\gamma\),
the singular commutator at least \(2\beta+\gamma-2\xi\),
and both smooth commutators at least \(2\beta-2\xi\).
Subtract \(K_c\) first, with its bounded radial derivatives,
using alternation just as for the smooth jet. For the moving
normal, split \(S=S_c+(S-S_c)\). Derivatives hitting \(k\)
are bounded. On \(A S_c\) the full scaled order including
those derivatives is at least \(2\beta-\xi\) by alternation.
On the remainder there is a saved scaled derivative of order
\(\beta\), added to at least \(\min(\beta,j)\). This is
strictly above \(m_\beta\). Thus the same leading restrictions
follow, including at the negative pin.

## Sign transfer

Use the invariant \(D\) chosen above for all radii. For every
\(\beta>q\) its initial form \(D_\beta\) is a nonconstant real
polynomial whose square divides (2). Indeed substitute the
additional power \(x^{\beta-q}\) in the fixed series and
take initial forms of the product. There are only finitely
many transitions since terms above the lowest degree of the
nonzero reduction at \(q\) cannot minimize for \(\beta>q\).
In decreasing \(\beta\) the highest form at one transition
becomes, up to a scalar, the lowest at the next. This includes
the lowest form at \(q\).

Whenever \(Q\) depends on \(U\), \(D_\beta\) divides the
nonzero harmonic \(\partial_U Q\). Its highest homogeneous
part must take both signs. Otherwise test that harmonic's
highest part against the lower-degree quotient on the sphere
with the squared D6 alternant weight. Orthogonality contradicts
the strict sign of the integral. This starts at \(p_*\).

When \(Q\) is independent of \(U\), the lowest part of
\(D_\beta\) already changes sign. If \(b_1\ne0\) this is
impossible by [the quadratic test](E8_ALL_COMPETITOR_JETS.md),
§3. That proof only uses the lowest term of the gradient
expression, which is unchanged by adding \(b_2\|\nabla H\|^4\).

It remains to pass the sign through a pure fourth power.
Lift the invariant polynomials to the compact real Lie algebra
of type D6 by invariant restriction. The lifts of \(H,Q\)
are harmonic by the radial Laplacian. Write \(Y'=\nabla H'\)
for the lifted gradient, \(Q'\) for the lift after division
by \(b_2\), and \(D'\) for the lifted divisor. Then
\(Q'-\|Y'\|^4\) vanishes with its gradient on \(D'=0\):
the square divisibility lifts by invariance of the quotient.
If the highest part of \(D'\) has weak constant sign, the
open set of opposite strict sign of \(D'\) is nonempty
and has vanishing volume fraction in expanding balls by
rescaling.

For each affine support \(\ell\) of the convex function
\(\|Y\|^4\), take the positive part of \(\ell(Y')-Q'\)
on that open set, extended by zero. It is subharmonic since
the expression is harmonic and nonpositive on the boundary.
It has polynomial growth. The ball mean inequality bounds
its supremum on the half-radius ball by the supremum on
the ball times \(2^{66}\) times the volume fraction, forcing
zero by iteration. Thus \(Q'\ge\|Y'\|^4\) on the open set.
The difference is superharmonic and nonconstant on every
ball since the Laplacian of the fourth power is
\(4\|Y'\|^2\|\nabla Y'\|^2+2\|\nabla\|Y'\|^2\|^2\),
nonzero on an open dense set. The strong minimum principle
gives strict positivity. At a nearest boundary point of
an interior ball the Hopf lemma contradicts vanishing of
the gradient. Consequently the highest form takes both
signs, also on the Cartan by conjugacy.

We obtain a sign-changing lowest part at \(q\). The
nonzero quadratic case is now excluded by the quadratic
test. In the radial quartic case the low-degree calculation
gives \(Q_{4l-4}=0\) for \(l\le10\), and for larger \(l\)
this follows by the degree bound. Hence that sign-changing
form divides \(\|\nabla H_l\|^4\). This is impossible since
[the gradient zero set](E8_ALL_COMPETITOR.md) has real
codimension at least two and cannot separate opposite signs.
This finishes both cases of sign transport.
