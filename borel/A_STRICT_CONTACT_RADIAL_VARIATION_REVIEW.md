# Independent audit of the normal-level variation

This checks the [variation argument](A_STRICT_RADIAL_VARIATION.md)
under its stated geometric hypotheses. The final section records
an additional deduction. All arguments are in characteristic zero.

## Controlling the derivative

Let \(z=(y,z')\) be local parameters with \(y\) a transcendence
basis among the coordinates of \(b\) and \(z'\) completing it to a
transcendence basis of the angular field. After shrinking about a
general real point these are local analytic coordinates. Each
derivation in a \(z'\) coordinate kills every entry of \(b\) by
separability. Extend these derivations to the algebraic closure of
the angular field, then to the curve function field, holding \(t\)
fixed. They commute with \(D=t\partial_t\), since their commutators
are zero before algebraic extension. For a multi-index \(I\),
\[
 \sum_i a_i \frac{\partial_{z'}^I D^d Z_i}{Z_i}
   =\sum_{j=0}^2 j^d t^j
       \left\langle\partial_{z'}^I P_j,1/Z\right\rangle .
\]
Here \(0^0=1\). No derivative is applied to the denominator.
In particular the possibly singular derivatives of the shifts
cancel even at arbitrary mixed order, since \(b\) is constant
for these derivations. The right hand side has no pole away
from zero and infinity. At each endpoint embed in a Laurent
series field in \(t\) or \(1/t\) as in the
[endpoint calculation](A_STRICT_CONTACT_RADIAL_OVERLAP.md).
Coefficientwise derivation there restricts to the unique
extension on the curve field. It cannot lower order, nor can
\(D\). The left hand side is therefore bounded. Properness
makes the common value a constant. For \(d=0,1,2\), the
Vandermonde determinant is two. Thus all Taylor coefficients
of each \(P_j\), separately, are contained in \(L P_j+H\),
where the spaces are taken at the starting point.

One can apply this argument on a real analytic patch without
specializing infinitely many open conditions. Near the marked
point over \(t=1\) the germ of the shifts depends analytically
on the angles by the invertible real stationary Jacobian.
The identical vanishing of a constant pairing in \(F\) can be
tested on this germ. Finitely many coefficients suffice to
detect the generic rank. Fix one corresponding nonvanishing
minor. All identities in the remaining coefficients and in
the derivatives specialize as analytic identities by continuation
from the generic germ. The real kernel \(H\) thereby obtained
has complexification the kernel used over the algebraic field.

## Testing the cone and the direct sum

On a level of \(b\) the shifts are eliminated in two fixed
directions. For any real quotient displacement \(X\), let
\(\widehat X=X+\dot u+b_\bullet\dot h\) denote its lift
differentiating both stationary equations. Then
\[
 \sum_i a_i\widehat X_i/Z_i^2
    =\sum_i a_i b_i\widehat X_i/Z_i^2=0.
\]
Hence for the stationary logarithm the second variation in
that quotient direction equals
\(-\sum_i a_i\widehat X_i^2/Z_i^2\). This is negative
for \(X\ne0\). The analytic stationary solution is locally
unique, and scales by the same scalar when the projected
output is scaled. The marked output is immersive on the
level after quotienting. Indeed a displacement killed by
the quotient would have zero lifted displacement by uniqueness,
contradicting the marked rank. The projected radial vector is
independent of the level image since the stationary logarithmic
differential evaluates on it to \(A\), and on that level to
zero. Thus if \(k=f+2\), the scaled level map has invertible
differential onto the real \(f+3\) dimensional space \(W\).

For a fixed relation \(\sum X_j=0\) among the real patch
spans of the three coefficient vectors, apply the separate
Taylor conclusions at every general starting point. The
pairings of \(X_j\) against that point's reciprocal germ
are scalar multiples of three distinct powers of \(t\).
They must vanish separately. At \(t=1\), scaling and
openness show that the directional derivative in each
\(X_j\) vanishes on a real open subset of \(W\).
Each \(X_j\) belongs to \(W\), so its strictly negative
second variation unless zero proves directness. This proof
uses the sign on a real open set before extending scalars.

Consequently the middle-coefficient line really does stay
on the cone locally. Homogeneity gives the logarithmic
derivative \(A_1/x\). On this line the weight of the
exponent-one set at infinity is \(A_1\). Two different
leading shift pairs would have difference nonzero on at
least two of the three groups of sides of an original
noncollinear triangle, of total weight at least
\(2(A_1+1)\). This exceeds the combined available weight.
The common leading pair forces precisely the degree-one
slots to be monomials by matching zero and pole degrees,
and the remaining slots to be constants. The proper
reciprocal subsum contradiction follows.

The universal dimension count from the unit sphere in
\((\lambda,w)^\perp\) gives \(k\ge1\). Counting fixed
slope equalities gives \(k\ge r-j_0\). These bounds
cannot be added when the equation imposed by \(w\) is
dependent on those equalities. The corrected statement
of the variation note respects this distinction.

## A further obstruction when no common line splits

Assume the noncollinear, \(D=2,\ A_1>0\) hypotheses.
In the terminology of the [maximal-genus note](A_STRICT_CONTACT_RADIAL_MAXIMAL.md),
suppose **no common line is split**. This assumption here
places no restriction on genus. Then
\[
                         M\le r-3.
\]

Indeed suppose \(M=r-2\), so the only constant linear
relations among \(V_i=t^2/Z_i\) are the two stationary
relations. The vectors of coefficients giving a constant
function under the letter pairing with \(V\) form exactly
\(\langle\mathbf1,b_\bullet,P_2\rangle\), since
\(\langle P_2,V\rangle=A_2\ne0\).

Write \((u,h)=t^2T+tU+O(1)\) at an infinity place.
At every leading point \(T\), choose two incident common
lines of distinct slopes, possible by noncollinearity and
positive pairwise overlap. Each has total weight exceeding
\(A_1\), and its slots have the same \(p_{i1}\), so all
of them have exponent zero there. They fix \(U\) uniquely
in terms of \(T\). Thus all slots with exponent one there
meet only that \(T\), and their set \(E_T\) is the same
at every place with that leading point. Its weight is \(A_1\).

For \(i\in E_T\) put
\(\Delta_i=p_{i1}+(1,b_i)U\ne0\). The function
\(\Delta_i V_i\) is regular away from the places with
leading point \(T\), including at zero because
\(k_i\le2\). At each place with that leading point it is
\(t+O(1)\). For distinct \(i,j\in E_T\) the difference
\(\Delta_i V_i-\Delta_j V_j\) would therefore be constant.
Its coefficient vector for the pairing is supported exactly
on \(i,j\). Yet a vector in
\(\langle\mathbf1,b_\bullet,P_2\rangle\) vanishing on
the two chosen common lines must be proportional to
\(P_2+T_1\mathbf1+T_2 b_\bullet\), since those slopes
are distinct. This vanishes at every slot incident to
\(T\), including \(i,j\). We have a contradiction.

Hence each \(E_T\) consists of a singleton of weight \(A_1\).
These singletons are disjoint for distinct \(T\).
There are at least three, impossible for the strictly
concave sequence \(a_i\) of a strictly dominant type A
weight. This proves the additional obstruction.

Combined with the variation result, \(n\ge N+6\)
except possibly if there is exactly one repeated pair
of slopes, its two indices give a split common line, and
the equation from \(w\) is dependent on that equality.
In that case the present argument gives \(n\ge N+5\).
It does not exclude the remaining curves.

## Completing the one repeated pair argument

In fact \(n\ge N+6\) in the noncollinear situation of this
note. Assume the last exception, with \(M=r-2\), and let
\(i,j\) be the two indices of the split common line \(H_*\).
At any outside leading point \(T_*\), all incident common lines
are unsplit. The argument just given yields an exclusive
exponent-one slot \(s\) of weight \(A_1\). For two points on
\(H_*\), the union of their incidence sets misses this slot.
Thus the weight of their intersection is at least
\(A-2A_2+A_1=2A_1+1\). Label so \(a_j>A_1\). Then
\(d_j=0\) at all places on \(H_*\), and \(d_i=1\) there
since \(\Delta=p_{i1}-p_{j1}\ne0\). In particular \(U\) is
again fixed at each \(T\), using \(j\) together with an
independent nonsplit incident line.

If \(a_i<A_1\), at each \(T\) on \(H_*\) pick an
exclusive exponent-one index \(e(T)\). There must be one
because every other common line is unsplit. Then
\[
 \Delta V_i-\sum_{T\in H_*\cap\mathcal T}
                 \Delta_{e(T)} V_{e(T)}
\]
is constant by cancellation of all principal parts, impossible
since every constant representation has identical letter-pairing
coefficients on \(i,j\). Thus \(a_i=A_1\). Strict concavity
leaves only one outside point, whose slot \(s\) already has
that weight. Consequently
\[
 W=t-\Delta V_i=\Delta_s V_s+c
\]
for a constant \(c\), again by comparing principal parts.

Let \(p\) be the number of places above infinity with leading
point \(T_*\). Then \(W\) has precisely these \(p\) poles,
all simple, and \(Z_j\) has precisely these poles, all double.
Over zero \(k_j\ne1\) by weight, so \(Z_j\) has exactly
\(p\) double zeros. Moreover
\[
                Z_i=Z_j+\Delta t+d,\qquad d\ne0 .
\]
Indeed \(d_i\ge1\) everywhere above infinity and equals two
somewhere, forcing \(k_i=2\) somewhere by degree, hence
\(d=0\) would give \(k_j=1\) there. At each double zero of
\(Z_j\), therefore, \(V_i\) vanishes to order two and \(W\)
to order one. These exhaust the zeros of \(W\). Comparing
divisors gives \(Z_j=CW^2\) for a nonzero constant \(C\).
Substitution into \(W=t-\Delta t^2/Z_i\) yields
\[
                 t=\frac{W(CW^2+d)}{CW^2+d-\Delta W}.
\]
This has degree three since the numerator and denominator
are coprime. The two independent slots \(j,s\) recover both
shifts rationally from \(W\). Thus \(F=L(W)\) has genus zero
and \(N=3\). The [degree-three parameter count](A_STRICT_CONTACT_RADIAL_OVERLAP.md)
for genus zero gives \(r\le7\), while (1) of the variation
note gives \(r\ge7\). More sharply the displayed rational
function depends on at most **two** parameters \(C/d,\Delta/d\).
The same normalized endpoint divisor count now gives
\(r-2\le2+1\), a contradiction. This excludes the last
exception without assuming any restriction on genus.
