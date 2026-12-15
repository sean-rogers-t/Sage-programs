# At most two collinear leading shifts on a quadratic radial line

This is a project deduction for the residual
[one-parameter line](A_STRICT_CONTACT_RADIAL_LINE.md).
It uses the [endpoint overlap theorem](A_STRICT_CONTACT_RADIAL_OVERLAP.md)
and the real two-end argument of
[the polynomial degree bound](A_STRICT_RADIAL_DEGREE.md).
The proof reuses the conic of
[the cubic exclusion](A_STRICT_RADIAL_CUBIC.md) but needs
neither the curvature bound nor the degree-two trace argument.

**Theorem.** Suppose \(D=\deg P=2\), and suppose the set
\(\mathcal T\) of leading pairs of shifts over infinity is
collinear. Then \(|\mathcal T|=2\).

## Two signs and three common letters

Suppose \(m=|\mathcal T|\ge3\). Let \(B\) denote the slots
of the common slope \(b_*\) and let \(O\) consist of all others.
Write \(a(S)=\sum_{i\in S}a_i\). The outside slots are
partitioned into \(m\) sets \(C_j\), each of weight \(W\),
where a slot in \(C_j\) has exponent less than two above
infinity precisely at the places realizing leading pair \(j\).
The endpoint exponents satisfy
\[
     a(O)=mW,\qquad A_2=(m-1)W,\qquad
                         A_0=1+(m-1)W.
\]
In particular \(x=A_0/W>2\). The proof of the two-end
assertion in the degree bound uses only \(x>2\), so it
applies here although \(D=2\).

Specifically, subtract a polynomial from the shift
\(u+b_*h\) so that the remaining function \(s\) has
at most simple poles above infinity, with two distinct
values of \(s/t\) there and two distinct values of
\(s\) at zero. All places over the endpoints are unramified.
After a further affine centering one has
\[
       s^2=\alpha^2 t^2+P_1 t+\beta^2,\qquad
       \alpha\beta\ne0,\qquad P_1^2\ne4\alpha^2\beta^2 .      \tag{1}
\]
Indeed, if the two original pairs of values are
\(\alpha_1,\alpha_2\) and \(\beta_1,\beta_2\), then
\[
    \big((s-\alpha_1 t)(s-\alpha_2 t)
                    -(\beta_1+\beta_2)s+\beta_1\beta_2\big)/t
\]
is regular everywhere. Complete the square and use
nonrationality of the shift. In particular
\(N=[L(t,u,h):L(t)]\) is even, for \(L\) the algebraically
closed coefficient field.

Every slot of \(B\) is \(s\) plus an affine polynomial,
since its infinity exponents are at most one at every place.
Its only zeros occur at \(t=0\), and exactly one of the
two values \(s=\tau\beta\), \(\tau=\pm1\), gives such a zero.
On the conic (1) there are just two possibilities.
* A slot with only one pole has form
  \(s-\sigma\alpha t-\tau\beta\), \(\sigma=\pm1\), and has
  simple zero. Its exponent at infinity is zero at the sign
  \(s/t\to\sigma\alpha\) and one at the other.
* A slot with two poles has the form
  \(s-\tau\beta-\tau P_1 t/(2\beta)\) and has a double zero
  at that sign of \(s=\tau\beta\). We call it a tangent slot.
  Its exponents at infinity are both one by (1).

These assertions follow by the degree of the divisor on the
conic and the derivative of (1). The endpoint orders persist
on the full curve since the endpoint places are unramified.
There are at most three slots in \(B\) because their projective
initial values are determined up to finite choices by
\([\alpha^2:P_1:\beta^2]\), whereas initial values on a
proper subset are projectively general. The latter follows
by taking reciprocals of the general normal coordinates
after projection onto the subset.

At any place over infinity, the weight of slots of \(B\)
of exponent zero is at least
\[
                     A_0-W=1+(m-2)W .                         \tag{2}
\]
Thus each sign at infinity requires at least one slot of
the first kind.

Suppose there is no tangent slot. At every place above zero
the exponent-two subset then lies entirely in \(O\)
and has weight \((m-1)W>mW/2\). Any two of these subsets
must intersect. For places above the same point of (1)
at zero, the coefficients of \(s\) agree. A shared
exponent-two slot has form
\[
                   Z_i=s+R_i(t)+r_i h,\qquad
        r_i=b_i-b_*\ne0,\qquad \deg R_i\le2 .                  \tag{3}
\]
Consequently the constant and linear coefficients of \(h\)
agree as well, and the two exponent-two subsets are
identical. This leaves at most two subsets, and their
intersection gives a slot of exponent two at every place
above zero. Since every pole order at infinity is at most
two, it would be a monomial by the divisor degree. This
contradicts the overlap theorem.

It follows that \(B\) consists of one slot of the first
kind for each sign at infinity and precisely one tangent
slot. Write \(X_1,X_2\) for the weights of the first two
and \(z\) for that of the third. By (2),
\[
                   X_1,X_2\ge1+(m-2)W,\qquad z\le W .           \tag{4}
\]
For the last inequality, the first two slots must vanish
over *different* signs at zero. Otherwise their combined
weight, exceeding \(A_0\), is nonvanishing over the other
sign. The tangent slot therefore vanishes at the same sign
as one of the first two, so \(z+X_i\le A_0\) by evaluating
at the opposite sign.

## Concavity and the number of outside letters

At any place over infinity let \(R\subset C_j\) be the
outside slots of exponent zero. Exactly one \(B\)-slot
has exponent zero there, so \(R\ne\varnothing\) by
\(\sum_i a_i/Z_i=0\). But
\[
                 \sum_{i\in O} a_i r_i/Z_i=0                 \tag{5}
\]
by subtracting \(b_*\) times that equation from the second
stationary sum. Thus \(|R|\ge2\). It follows that each
\(C_j\) has at least two slots, so \(n=1+|B|+|O|\ge2m+4\).

Strict dominance gives strict concavity of
\(a_0,a_1,\ldots,a_n\), where \(a_0=a_n=0\).
Indeed the negative second differences are the positive
Dynkin labels. By (4), \(X_1,X_2\) are the two largest
entries, since every outside slot weighs at most \(W\).
They must be adjacent, say at \(j,j+1\). Comparing with
the two chords to the endpoints gives
\[
       (m+1)W\ \ge\ mW+z
         > \frac{(j-1)+(n-j-2)}{2}(m-2)W
         = \frac{n-3}{2}(m-2)W.
\]
Consequently \(2m+4\le n<5+6/(m-2)\). This forces
\(m=3,\ n=10\), with exactly two slots in each \(C_j\).

## The last possibility has odd degree

Fix \(j\). If \(C_j=\{i,k\}\), both its letters must be
of exponent zero at every infinity place with leading
pair \(j\). We have \(r_i\ne r_k\). Otherwise (5) would
give cancellation also in the first sum among these two
slots, leaving just the one nonvanishing reciprocal from
\(B\), impossible.

Write \(h=h_2t^2+h_1t+h_0+\cdots\) at such a place.
The coefficient \(h_2\) is fixed by \(j\). From (3)
the two coefficients of \(t\) give
\[
       \sigma\alpha+[t]R_i+r_i h_1=0,\qquad
       \sigma\alpha+[t]R_k+r_k h_1=0 .
\]
The distinct \(r_i,r_k\) determine the sign \(\sigma\)
and \(h_1\) uniquely. Hence the full conic expansion
of \(s\) is fixed. In the leading equation of (5) only
\(i,k\) occur. Their limiting denominators are affine
in \(h_0\) with slopes \(r_i,r_k\). Clearing them gives
a linear equation with nonzero coefficient
\((a_i+a_k)r_i r_k\), so \(h_0\) too is unique.
It is a simple solution since both denominators are
nonzero. Indeed all coefficients of \(h\) are now fixed
by implicit substitution in (5). After removing
\(h_2t^2+h_1t\), the unknown is a regular series in
\(1/t\), and the reciprocals from other outside groups
have order two in that parameter. No other choice of
sheet at this point is possible, since \(t,s,h\)
generate the field.

Thus each of the three outside sets supplies exactly
one place over infinity. There is no ramification there,
so \(N=3\), contradicting the conic subfield (1).
This proves the theorem. The collinear alternative with
\(m=2\) is not covered by this argument since then
\(x=1+1/W<2\).
