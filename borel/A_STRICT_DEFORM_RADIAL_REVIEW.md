# Independent audit of the adjusted radial line and its endpoints

This is a check of the local project deductions, in the setting of the
[adjusted velocity](A_STRICT_CONTACT_ADJUSTED.md) and its actual real
comparison. I checked the passage from \(c=1+\rho>1,\ j=0,\ p<\rho\)
with \(C\le\rho+q\) to the [sign count](A_STRICT_SECOND_SIGN.md)
for \(n\ge7\). This note assumes the projective generality and strict
curvature of the marked family, independent joint velocities and the
actual conormal as in the primary comparison. It makes no assertion
from formal critical-point equations alone.

## 1. Distinct scaling regimes

In the adjusted chart \(q=\max(C_i-\nu a_i)\) is a loss of
differentiation order, \(0\le q<1\). Since \(\rho>0\),
\(w\ne0\) belongs to the normalized angular span \(U\).
By differentiating the actual gradient first in the orthogonal
adjusted radial direction, then pairing with an angular velocity
and using symmetry, all of \(U\) lies in \(K=\lambda^\perp\).
The order comparison needed for this is
\(1-C_i>-\rho\). In particular \(w\perp\lambda\).
At \(B=\rho+q\), the gradient variation has order at most \(q\)
and the harmonic test uses \(B-p>q\), including at \(q=0\).
The central scalar is bounded here. The factor accounting for the
change of \(\epsilon\) in the actual gradient must be retained.

* When \(C=B\), project the slow angular velocities away. For
  multiplicity \(l\) of \(C\) the reduced joint family has rank
  \(l+1\) in dimension \(l+2\). Earlier variation would have
  both gradient and value zero on this family, impossible by
  harmonic squarefreeness. At order \(q\) only the gradient in
  direction \(\lambda\) can change. If \(\lambda(\bar e)=0\)
  this is the full hyperplane in the
  [quadric argument](A_STRICT_CONTACT_QUADRIC.md).
  The fast flows still fix the slower span at \(q=0\).
  In the chain rule the derivative of the moved radial ratio
  need only be integral then. The angular-only flows give a
  smooth level after generic recentering, with \(l\) independent
  target changes. The two lifted equations have constant invertible
  mixed Jacobian. Their leading mixed derivatives with tangent
  directions vanish on this level. Thus replacing the actual
  transverse arguments by their stationary lifts changes tangent
  partials by strictly higher order. The bordered determinant
  gives degree at most \(l\) in the remaining multiplier, or the
  constant-slope argument applies. The units bound uses one
  boundary divisor for the base of this degree-\(\le l\) cover,
  except at full rank \(l=1\) where the explicit conic is rational.
* If \(C=B,\ \lambda(\bar e)\ne0\), the \(2\times2\) symmetric
  transverse Hessian is trace free with nonzero diagonal since
  its inverse sends \(\lambda\) to a vector with nonzero pairing
  with \(\lambda\). This justifies the nonzero transverse derivative
  in the [stationary-divisor proof](A_STRICT_CONTACT_STATIONARY.md).
  The degree-two and degree-three specialization test there must use
  geometric factors over the function field in the distinguished
  coordinate. Reducing integral linear factors would produce a
  linear factorization at zero, contradicting the nonlinear component
  given by curvature. I checked the binary support and quartic
  comparisons of §§3–4. The case \(q=0,\gamma=C\) uses the **second**
  nilpotent dilation and its multiset of row grades in §5.
  Here the two-monomial bound is for two variables after the
  exterior exponents have been fixed. In the final mixed case
  the negative part of the multiset difference fixes the same
  pair of starting grades for every active pair, so the common
  starting grade and chain-length bounds apply even with one
  omitted vertex.
* For \(C<B\) the [binary bound](A_STRICT_CONTACT_BINARY.md)
  gives a harmonic quadratic or cubic on \(U^\perp\). Its
  Hessian at the origin is invertible because it is symmetric,
  real, nonzero and trace free on this plane. In particular
  \(v\in U\) and the same holds at moved points. A cubic would
  give angular variation order
  \(a\le q-2(B-C)< C-\rho\).
  Apply the [crossing-pair argument](A_STRICT_ALTERNATE_BINARY.md)
  if \(\gamma\le\rho\) when \(q>0\), or \(\gamma<\rho\)
  when \(q=0\). The missing-letter estimate there uses an
  extremal frequency missing from the minimum coefficient order,
  by evaluating the numerator at a repeated letter of different
  growth. In the complementary regimes \(2p<\rho+\gamma\),
  exactly the strict earlier Hessian comparison of the
  [triple-vanishing proof](A_STRICT_CONTACT_SINGULAR.md).
  The possible tie \(C-\gamma=a>0\) uses its longest cycle
  through a prescribed active pair. The reversed triangle
  would give either a longer such cycle or a walk with at least
  two nonloop cycles. Common logarithmic differential for the
  projected angles then makes the normal constant by orthogonality.
  In this step \(C>0\) comes from the
  [leading-face rank bound](A_STRICT_CONTACT_SCHUR.md).

For the remaining quadratic, the corrected adjusted flow still
has nonzero angular residue because all extra angular coefficients
have **strictly positive** order \(B-C_i\), while at least one
original angular coefficient has order zero by the definition of
\(q\). The polynomial projection in the
[line proof](A_STRICT_CONTACT_RADIAL_LINE.md) uses the fixed
initial \(U\). Its leading variation in the transverse plane
projects to zero, so the lifted and actual projections first
agree through order \(1-q\). At \(q>0\) the radial ratio has
residue 1, allowing the chamber argument. At \(q=0\) the correct
remaining parameter is \(t=\tau^{-A}\), with
\(Y_t=t^{1/A-1}(P(t)+h(t)b)\).

## 2. Algebraicity, endpoints and genus

For the [metric](A_STRICT_CONTACT_RADIAL_METRIC.md) and
[overlap](A_STRICT_CONTACT_RADIAL_OVERLAP.md) checks I used
\(Z_i=P_i(t)+u+b_i h\),
\(\sum a_i/Z_i=\sum a_i b_i/Z_i=0\), and the fixed product
with exponent \(A-1\). The rational power of \(t\) in \(Y_t\)
has canceled. Work on the smooth projective curve of
\(L(t,u,h)\) over the algebraic closure of the angular coefficient
field. Real arguments on it use a general real realization of the
finite data. The marked smooth real branch at \(t=1\) selects
a conjugation-stable component.

The definite stationary Jacobian at the initial point gives
algebraicity. A finite pole of either shift would give a positive
sum of the weights on pairing the stationary equations with the
leading vector of the shifts. For letters canceling that leading
vector the pairing coefficient is exactly zero. The product
forbids interior zeros. The imaginary-part sum of squares forces
real shifts at **every** real nonendpoint parameter on every
sheet. This also gives real unramified endpoint fibers. In
a local parameter \(z\) with \(t^{\pm1}=z^m\), reality on both
rays forces only multiples of \(m\) in both Laurent expansions,
and the two shifts and \(t\) generate the field. The exponent
bounds follow by comparing each stationary signed letter with
its value at the average of the bounded chamber's vertices,
using positivity and the stationary weighted sum of the ratios.

The [shape argument](A_STRICT_RADIAL_SHAPE.md) uses angular
derivatives at **fixed** \(t\). Reparametrization by the full
radial ratio is legitimate since it has nonzero derivative
at the initial point. Transport preserves the slow and total
angular spans by \(\rho>C\). On the fastest \(l\) directions
the projected derivative of the marked output is the symmetric
pencil \(R(t)+hS\), apart from a nonzero scalar.
Its kernel \(\xi\) at \(t=1\) has \(\xi^t S\xi\ne0\) by
the nonzero derivative of the conormal in the pairing with
the corresponding marked target direction. This gives a
simple characteristic root, without assuming \(S\) invertible.
The derivatives in **all** angular directions recover the
projective normal from \(h\), then \(u\) by pairing with the
output. Distinct conjugates of \(h\) therefore give \(N\)
independent normal vectors by their pairwise \(S\)-orthogonality
and nonzero diagonal pairing.

I checked the degree and collinearity branches separately
from the two-line argument. For \(D\ge3\) the pairwise incidence
comparison, the extremal derivative bound, the conic
[slot count](A_STRICT_PARITY_RADIAL.md) and the
[degree](A_STRICT_RADIAL_DEGREE.md) and
[cubic](A_STRICT_RADIAL_CUBIC.md) exclusions apply.
For collinear \(D=2\) use the
[three or more rows](A_STRICT_CONTACT_RADIAL_COLLINEAR.md),
[two-row common intercept](A_STRICT_CONTACT_RADIAL_TWO.md)
and conic §5 of the slot count as applicable.
In particular, for the two-row conic with fixed first
derivative over \(\beta_-\), the differential
\(\operatorname{Tr}(h\omega)\) on the conic has zeros of
order at least two and one over zero, poles of total degree
at most four, forcing zero by canonical degree \(-2\).
Thus the relative degree is at least three by trace
nondegeneracy. Each row's rational equation for the
second derivative has this many distinct values by its
strictly nonzero implicit derivative in the combined
stationary equation. At most one slot per row can vanish
at the opposite intercept. The other slots force equal
row sizes in places over infinity and two identical letters
by the extremal derivative inequality. The weights at
least three for \(n\ge7\) matter in the same-intercept
count when no common slot survives there.

## 3. No maximal-genus assumption in the final exclusion

After the [zero middle-weight exclusion](A_STRICT_ALTERNATE_RADIAL_NULL.md)
and [unsplit pencil](A_STRICT_RADIAL_PENCIL.md) the remaining
case has noncollinear leading points, \(D=2,A_1>0\), and at
least one split common line. Here is the order of the deductions
I verified, to avoid applying a maximal-genus statement outside
its hypotheses.

1. Let \(E=t^*(\infty)\). The independent evaluations of
   \(t^2/Z_i\) at a general finite fiber give
   \(\ell(2E)-\ell(E)=N\). Riemann–Roch gives
   \(H^0(K_C-E)=0\) in **every** genus by the
   [spanning argument](A_STRICT_RADIAL_GENUS.md).
   The [projective differential](A_STRICT_ALTERNATE_RADIAL_TRACE.md)
   is nonzero by full angular rank together with the nonzero
   moving angular velocity. At endpoints one may choose the
   omitted letter separately to cancel the single possible
   pole of the logarithmic frame.
2. Apply the [two-function sign lemma](A_STRICT_SECOND_SIGN.md)
   directly to every split common line. Equal constants
   follow since noncollinearity supplies a double pole
   off the line. The \(l+1\) equal-fiber partition in
   [the incidence proof](A_STRICT_CONTACT_RADIAL_MAXIMAL.md)
   now works without its earlier assumption \(\ell(E)=2\).
   At both endpoints, excluding simultaneous order one
   uses the weight \(B>A_1\) of this line. All designated
   fibers are reduced and nonempty, so \(B-a_i\le A_1\)
   for each of its slots and \(B\le2A_1\).
3. If a leading point lies on no split common line, every
   common line through it uses no exponent-one weight by
   \(B>A_1\). Its exponent-one weight \(A_1\) is therefore
   exclusive. Choose two leading points on a split common
   line. The weight outside both incidence sets is at least
   \(A_1\), so inclusion-exclusion gives
   \(B\ge A-2A_2+A_1=2A_1+1\), impossible.
   This is the all-genus replacement for the earlier
   bounded-letter argument. Coverage and noncollinearity
   demand at least two split common lines. Averaging across
   the equal fibers gives at most two, one with two slots.
4. Apply the two-line argument from
   [the endpoint zeros](A_STRICT_RADIAL_ZEROS.md), beginning
   at the row and column labels. The weight inequality on
   finite pairs and equal sizes force two slots on each
   line. The four functions \(1,f,h',fh'\) are independent
   because projective generality on their four slots excludes
   a fractional linear identification of the two designated
   triples. Multiplication by the nonzero differential gives
   four regular differentials, since the disjoint slot
   contrasts at the poles vanish in the logarithmic frame.
   Evaluation on \(E\) is injective by step 1, forcing at
   least four labels over infinity. This gives the missing
   weight contradiction there without assuming \(g=N-1\)
   or any separate small-degree classification.

I found no gap in these transitions under the stated incoming
hypotheses. The independent elementary endpoint count is also
recorded in [the grid audit](A_STRICT_DEFORM_GRID.md). The
above argument does not apply without the real marked family
or outside the specified velocity inequalities.
