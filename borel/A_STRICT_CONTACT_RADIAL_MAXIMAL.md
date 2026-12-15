# Incidence lines when the radial curve has maximal possible genus

Use the [genus bound](A_STRICT_RADIAL_GENUS.md), with
\(N=[L(t,u,h):L(t)]\), \(E=t^*(\infty)\). This is a
project deduction for the noncollinear case in
[the endpoint incidence proof](A_STRICT_CONTACT_RADIAL_OVERLAP.md).
Assume
\[
                  D=2,\qquad A_1>0,\qquad g=N-1 .
\]
In particular \(\ell(E)=2\), so every function regular away
from \(E\) with at most simple poles on \(E\) is affine in
\(t\). All endpoint places are unramified. We use \(k_i\)
for exponents over zero and \(d_i\) for pole orders over
infinity. Write \(p_{ij}=[t^j]P_i\).

Call a line \(H\) **split** in this note if its indices
\(i\), namely those with the given line
\[
                 H_i:\quad U+b_i H'+p_{i2}=0 ,
\]
have at least two different coefficients \(p_{i1}\).
The symbol \(H'\) here is a coordinate. Distinct lines
can be parallel. A line through at least two different
leading pairs is called a common line.

**Theorem.** There are exactly two split common lines.
They meet, and their union contains every leading pair.
Their two slot counts, up to order, have the form
\[
                2,\ l,\qquad l\in\{2,3,4\},
              \qquad 3\mid N,\qquad l+1\mid 2N .
\]
In particular a noncollinear case of genus \(N-1\)
requires the degree \(N\) to be divisible by three.

## One split common line

Every letter has both exponents zero and two somewhere
at each endpoint. Otherwise at least one of
\[
                   Z_i,\quad t^2/Z_i,\quad Z_i/t,\quad t/Z_i
\]
lies in the linear system of \(E\), forcing the letter
to be rational, contrary to the overlap theorem. For
instance, if there is no \(d_i=0\) use \(t^2/Z_i\), and
if there is no \(k_i=2\) use \(t/Z_i\).

Let \(i,j\) be on the same split common line and have
different linear coefficients. They cannot both be bounded
at the same infinity place, because their difference is
a nonconstant affine function. If \(p_{i0}\ne p_{j0}\),
the letters cannot both vanish at any point at zero either.
Consequently \(t^2/(Z_i Z_j)\) has no finite pole and has
at most a simple pole at infinity. It must be affine in
\(t\). But the common line misses some leading point by
noncollinearity, so both letters have pole order two at
a place there. The affine function has a zero over infinity,
impossible. Hence \(p_{i0}=p_{j0}\).

Comparing with any slot of a different linear coefficient
shows that *all* slots of the line have the same constant
coefficient. Their linear coefficients must all be distinct
since identical letters contradict the general initial
normal. Let \(l\ge2\) be their number and \(y\) their total
weight. By pairwise incidence \(y\ge A_1+1\).

Fix one member \(i\) and write \(f=Z_i/t\).
For each line slot \(j\), the function \(Z_j/t\)
is \(f\) minus a distinct constant. These \(l\)
fibers of \(f\) and its pole fiber partition the \(2N\)
endpoint places. Indeed at a nonincident infinity point
all the quotients have simple poles. At an incident one
there must be an exponent zero, since all exponents one
would exceed the total available \(A_1\). Thus exactly one
quotient vanishes simply. At zero either all \(k_j=0\)
because their constants agree, or all \(k_j\ge1\).
In the latter case some \(k_j=2\) by the same weight
bound and exactly one quotient vanishes simply. There are
no poles or zeros elsewhere for any of these quotients.
Therefore
\[
                    (l+1)\deg f=2N .                         \tag{1}
\]
On each finite designated fiber exactly \(l-1\) slots of
the line have exponent one. At the pole fiber no slot
of the line has exponent one. Averaged over all \(2N\)
places, the line contributes
\[
                      \frac{l-1}{l+1} y
\]
to the weight of exponent one. This calculation uses
the full curve, even if \(f\) generates a proper subfield.

## Counting the lines

There are at most two split common lines, since the sum of
the corresponding fractions \((l-1)/(l+1)\) must be
strictly below one by \(y>A_1\). In fact every leading
point lies on a split common line. To see this write
\[
                  (u,h)=t^2 T+t U+O(1)
\]
at any place giving that leading point \(T\). There are
at least two common lines of different slopes through
\(T\), by noncollinearity and positive pairwise incidence.
For any nonsplit common line through it, all slots on that
line must be bounded at that place. The coefficient of
\(t\) is the same for all, and cannot be nonzero since
the common weight exceeds \(A_1\). Hence the line gives
a fixed equation \((1,b_i)U=-p_{i1}\).

If no split common line contains \(T\), these equations
fix \(U\) uniquely for all places over \(T\).
Every slot on a common line through \(T\) is bounded.
Every slot incident only with \(T\) is bounded somewhere
over \(T\) since it must have exponent zero somewhere.
By uniqueness of \(U\) it is then bounded at every
such place. Nonincident slots have exponent two. This
leaves no exponent-one weight, contradicting \(A_1>0\).

Thus two split common lines are necessary by noncollinearity.
They cannot be parallel, since two points on each would
give four leading points with no three collinear, contrary
to [the incidence bound](A_STRICT_CONTACT_RADIAL_OVERLAP.md).
The only two counts giving the required strict inequality
on fractions are \(2,l\) with \(2\le l\le4\).
Formula (1) proves both divisibilities.

This condition uses \(\ell(E)=2\) essentially, and does
not exclude the surviving split-line configurations by itself.
