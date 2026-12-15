# A sign count excludes changing incidence and closes the unscaled radial line

This is a project deduction in the [type A comparison](A_STRICT_GUIDE.md)
for \(n\ge7\), under its real marked-family hypotheses.
It excludes the residual line with \(c=1+\rho>1\), \(j=0\),
\(p<\rho\), \(q=0\) and \(C<\rho\) in the notation of
[the adjusted velocity proof](A_STRICT_CONTACT_RADIAL_LINE.md).
The \(q\) here is a loss of order, unrelated to central character
order. No assertion about the other velocity regimes is needed
for the proof.

## A two-function lemma

Let \(t:C\to\mathbb P^1\) be a finite morphism of degree \(N\)
of smooth projective real curves with \(C\) geometrically connected.
Assume every fiber above a real value consists of \(N\) distinct
real points, including the fibers over zero and infinity.
Let \(Z_i,Z_j\) be nonzero real rational functions, with zeros
only above zero, poles only above infinity, of orders at most two.
Write \(k_i,k_j\) for the zero orders and \(d_i,d_j\) for the pole
orders at the respective endpoints, allowing zero. Suppose
\[
                     Z_j-Z_i=\Delta t+d,\qquad d\Delta\ne0.
\]
**Then neither function has a double pole.**
The conclusion does not require stationarity, fixed incidence
or a restriction on genus.

Set \(s=-d/\Delta\). On the ray of \(\mathbb R^\times\)
containing \(s\), the ratio \(Z_i/Z_j\) is positive on all
sheets. Indeed the functions agree at every place over \(s\),
are nonvanishing and finite away from the endpoints, and the
real map is a covering on the ray. On the opposite ray the
number of negative ratios is constant. Across either endpoint,
a negative sign occurs on the opposite side precisely when the
order of the ratio there is odd. This compares **counts** and
does not require a preferred matching between the endpoint fibers.

Let \(p_2\) be the number of infinity places with a double
pole. At those places both poles are double by the difference
formula. At every other infinity place the possibilities are
\((0,1),(1,0),(1,1)\), since the difference has a simple pole.
Let \(b\) count the places of the first two kinds together.
The number of negative ratios on the opposite ray is \(b\).
Adding the pole orders gives
\[
              \deg Z_i+\deg Z_j=2N+2p_2-b .
\]
Above zero the functions have disjoint vanishing sets since
the difference has value \(d\ne0\). Hence exactly \(b\)
places have a simple zero of either function. If \(m\) places
have a zero of either order, adding the zero orders gives
\[
               2m-b=2N+2p_2-b,\qquad m=N+p_2 .
\]
Disjointness gives \(m\le N\), so \(p_2=0\).
In fact the vanishing sets partition the fiber over zero.

The reality condition is essential. On the map \(t=x^2\)
the functions \(x^2\) and \(1\) differ by an affine function
with both coefficients nonzero. Negative fibers have no real
points, and zero and infinity are ramified.

## Application to a split incidence line

Work over the algebraic closure of the angular parameter
field and take a general real realization as in
[the endpoint metric proof](A_STRICT_CONTACT_RADIAL_METRIC.md).
The [quadratic reduction](A_STRICT_RADIAL_CUBIC.md) gives
\[
         Z_i=p_{i0}+p_{i1}t+p_{i2}t^2+u+b_i h,\qquad
            F=L(t,u,h).
\]
Here \(C\) is the smooth projective model of \(F\) and all
polynomial and slope data are real on the original real patch.
The \(Z_i\) satisfy the two stationarity equations and
the monomial product identity of that proof.

For clarity, all real fibers really are unramified here.
At a real \(t\ne0,\infty\), taking imaginary parts in the
two stationary sums and pairing with the imaginary parts
of the shifts gives a sum of positive weights times
\((\operatorname{Im}Z_i)^2/|Z_i|^2\) equal to zero.
Thus the shifts are real, since at least two slopes differ.
The stationary Jacobian in them is invertible there by
strict definiteness. This gives a smooth graph, including
at values where a choice of a primitive coordinate alone
might fail to distinguish two points. At an endpoint,
a nonreal point would give nearby nonreal points over
real values. A real point with ramification index \(e>1\)
has a real local expression \(\pm x^e\) for \(t\) or
\(1/t\) and likewise gives a nonreal sheet on at least one
side. Both are impossible. The metric proof gives
\(0\le k_i,d_i\le2\), with no interior poles or zeros.
The general real realization preserves divisor data by
choosing algebraically independent parameters on the
open patch. It suffices to realize the finitely many
coefficients, places and identities used here.

By [the endpoint exclusions](A_STRICT_RADIAL_ZEROS.md)
there must be a common incidence line \(H\) on which
the linear coefficients vary and the constant coefficients
also vary. The slots on \(H\) have the same \(b_i,p_{i2}\).
Choose two slots on \(H\) with different linear terms.
If their constant terms agree, compare both with any
third slot of different constant term. At least one
comparison has both differences nonzero. This furnishes
\(i,j\) satisfying the lemma. Noncollinearity guarantees
an infinity place off \(H\), where both letters have
double poles. This contradicts the lemma.

This step also avoids using the fixed-class cubic in the
previous endpoint proof. Indeed the lemma first gives a
shared constant term on each split common line, whether
or not the bounded class changes. For a line of \(l\ge2\)
slots of total weight \(B>A_1\), the quotient pencils of
[the incidence proof](A_STRICT_CONTACT_RADIAL_MAXIMAL.md)
then partition the \(2N\) endpoints into \(l+1\) equal
fibers. At each of the \(l\) finite designated fibers
all but the corresponding slot have exponent one,
so \(B-a_i\le A_1\) for every slot. Summing gives
\(B\le l A_1/(l-1)\le2A_1\).
By the [unsplit contradiction](A_STRICT_RADIAL_PENCIL.md)
some common line splits. A leading point on none of them
would have exclusive exponent-one weight \(A_1\),
forcing the weight of any split common line to be at
least \(2A_1+1\) by inclusion-exclusion. Therefore the
split lines cover the leading points and there are at
least two. Their averaged exponent-one contributions
\(B(l-1)/(l+1)>A_1/3\) allow at most two. The general
two-line argument in the endpoint exclusions applies
in every genus, using the spanning theorem to give
\(H^0(K_C-t^*(\infty))=0\).

## What follows

The last noncollinear alternative is impossible. With
the collinear and zero-middle-weight exclusions in the
[proof guide](A_STRICT_GUIDE.md) this closes the unscaled
quadratic radial line. It is one step in the comparison
of real lifts. It does not settle all angular or pin cases.
