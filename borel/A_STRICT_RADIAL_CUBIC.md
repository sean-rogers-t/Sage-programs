# No cubic polynomial on the unscaled radial line

**Theorem (project deduction).** In the remaining situation
of the [endpoint incidence theorem](A_STRICT_RADIAL_DEGREE.md),
\(n\ge7\), the polynomial \(P(t)\) has degree **two**.
This refers to the angular output after eliminating a variable
on the quadratic normal plane. It is a different degree from
that of the full character or of the binary potential.

Assume for contradiction \(D=3\). We use the notation of
the endpoint proof. The two leading pairs give \(m=2\)
outside groups of weight \(W=A_3\) each. The common slope
set \(B\) has weight \(A-2W\). There are precisely two
values \(\alpha_1,\alpha_2\) of \(s/t\) at infinity and
two values \(\beta_1,\beta_2\) of \(s\) at zero.
All letters in \(B\) are \(s\) plus polynomials.

## A conic and a parameter count

The function
\[
 \frac{(s-\alpha_1t)(s-\alpha_2t)
             -(\beta_1+\beta_2)s+\beta_1\beta_2}{t}
\]
is regular everywhere, by the endpoint expansions. It
is constant. Subtracting an affine function of \(t\)
from \(s\) therefore gives
\[
                    s^2=P_2 t^2+P_1 t+P_0,                 \tag{1}
\]
using the same letter for the centered shift.
Here \(P_2 P_0\ne0\), and the quadratic on the right
has distinct roots by nonrationality. Thus \(L(t,s)\)
is a quadratic extension of \(L(t)\), with \(L\) the
algebraic closure of the angular coefficient field.

For \(i\in B\) write \(Z_i=s+R_i(t)\). This function
on the conic vanishes at just one of its two points over
zero, since the values of \(s\) there are distinct.
It cannot have \(\deg R_i\ge2\). Otherwise its pole degree
is at least four, so its zero order would exceed \(D\).
For an affine \(R_i\) the pole degree is one or two.
If one, the slope of \(R_i\) cancels a leading value
at infinity. If two, \(R_i\) has to give second-order
contact at its zero. The intercept in both cases is
determined by the choice of point over zero.
This gives finitely many possibilities for every such
letter on the fixed centered conic. In particular
\[
   i\in B\ \Longrightarrow\ k_i\le2,\qquad |B|\le3.          \tag{2}
\]
For the size bound, the tuple of initial values on \(B\)
up to scale has at most two free parameters, namely
\([P_2:P_1:P_0]\), since scaling the centered conic
coordinate scales all these letters in common. But the
projective initial values on any proper subset of slots
are general by the marked normal. This also proves (2)
by a parameter count independent of the graph bound.
Compare [the endpoint conic analysis](A_STRICT_PARITY_RADIAL.md).

## How many sheets are required

Let \(N=[L(t,u,h):L(t)]\). By (1) this is even.
We give a separate exclusion of \(N=2\), independent of
the [trace proof](A_STRICT_ALTERNATE_RADIAL_TRACE.md).
In that degree the entire curve is the conic. Each
normalized letter \(f_i=Z_i/Z_i(1)\) is then determined
up to finitely many choices by the two conic parameters.
Indeed its divisor is supported at the four endpoint
points and all orders are bounded, and a function on the
conic with a prescribed divisor is unique up to scale.

Let a star denote the involution of the conic. The
differences of the unnormalized letters form the vector
\[
            Z-Z^*=(u-u^*)\mathbf 1+(h-h^*)b_\bullet ,
\]
with \(b_\bullet=(b_i)_i\) in letter coordinates.
Its values span the **entire** two-plane, since otherwise
a nonzero constant combination of the shifts would be
rational in \(t\), excluded by
[the overlap theorem](A_STRICT_CONTACT_RADIAL_OVERLAP.md).
Thus \((1/Z_i(1))_i\) belongs to the plane spanned by
the values of \((f_i-f_i^*)_i\). Its projective point
has at most three free parameters, including the choice
of a line in that plane. This contradicts generality
in projective dimension \(r-2=n-3\ge4\). Hence \(N\ge4\).

The [curvature bound](A_STRICT_RADIAL_SHAPE.md) now forces
at least **six distinct** \(b_i\). In fact, if there
are \(j\) distinct values, the angularly varying unit
vector \(b\) lives in a fixed subspace of dimension
\(j-1\) in \(K\). The dimension drops by one there
because the all-equal tuple represents \(\lambda\),
perpendicular to \(K\). The pattern of equalities persists
at general angular parameters. The unit condition then
bounds the rank of its derivative by \(j-2\).
All slots in \(B\) have the same value, so there are
at least five outside slots.

## The count at zero

If there were just five outside slots, their slopes
would all be distinct. At every place over zero, the
slots with exponent three lie outside \(B\) by (2).
They have positive weight \(W\) and number at least three.
Indeed the leading \(t^{-3}\) terms in the two stationary
sums must cancel, impossible with one slot or two distinct
slopes. Two such subsets of five must meet.

Take any two places over the **same** point of (1)
above zero. A shared exponent-three slot forces \(h\)
to have identical coefficients through degree two there.
In fact its letter has form
\[
              s+\text{polynomial}+(b_i-b_*)h ,
\]
with nonzero last coefficient, and \(s\) has identical
expansions there. It follows that the entire exponent-three
sets agree. Thus there are at most two different such sets,
one per point of (1) over zero. Since they intersect, a
slot would have exponent three at **all** places over zero.
It would be monomial by equality of zero and pole degrees,
contrary to the overlap theorem. Thus \(|O|\ge6\).

Finally \(A_0=1+A_2+2W>2W\). Each of the two slope
groups in the incidence graph carries weight at least
\(A_0-W>W\). In particular \(a(B)>2W\), so
\(a(B)>A/2\). Since \(n=1+|B|+|O|\ge9\), two
slots would carry at most \(4A/n<A/2\). By (2) there
are exactly three slots in \(B\) and \(n\ge10\).
Hence \(a(B)\le6A/n\), giving
\[
             W=(A-a(B))/2\ge (1-6/n)A/2\ge2A/n .
\]
But one of the two slope groups has a single slot and
carries weight strictly greater than \(W\), contradicting
\(a_i\le2A/n\). This excludes the cubic.
