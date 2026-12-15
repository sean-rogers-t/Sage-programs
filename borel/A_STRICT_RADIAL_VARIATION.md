# The three polynomial coefficients cannot vary independently

Continue the [real radial comparison](A_STRICT_RADIAL_GENUS.md)
with \(D=2\), noncollinear leading shifts and \(A_1>0\).
Write \(L\) for the algebraic closure of the angular function
field, \(F=L(t,u,h)\), \(N=[F:L(t)]\). Use the
[endpoint notation](A_STRICT_CONTACT_RADIAL_OVERLAP.md)
\[
 Z_i=P_{i0}+t P_{i1}+t^2 P_{i2}+u+b_i h,\quad
 \sum a_i/Z_i=\sum a_i b_i/Z_i=0,\quad
 \sum a_i P_{ij}/Z_i=A_j t^{-j}.
\]
All \(A_j\) are positive. We use the letter pairing
\(\langle X,Y\rangle=\sum a_i X_iY_i\). Denote the
three coefficient vectors by \(P_j\), reserving \(P(t)\)
for their polynomial. Work modulo the two-plane of
\(\mathbf 1,b_\bullet\), choosing a fixed complement when
this plane is fixed. The normal coordinates \(b_\bullet=(b_i)\)
encode the unit vector \(b\) of
[the curvature calculation](A_STRICT_RADIAL_SHAPE.md).

**Theorem (project deduction).** Put
\[
   M=\dim_L\langle 1/Z_i\rangle_L,\qquad
   k=\dim\{\text{angular directions fixing }b\}
\]
at general parameters, over characteristic zero. Then
\[
           N+2\le M,\qquad 1\le k,\qquad M+k\le r-1,
                     \qquad r=n-1.                         \tag{1}
\]
Let \(j_0\) be the number of distinct slopes \(b_i\).
Then \(k\ge r-j_0\). In particular if two independent
equalities of slopes hold, then \(n\ge N+6\), and there
is at least one further linear relation among the reciprocal
letters over \(L\) beyond the two stationary sums. This
applies at [maximal genus](A_STRICT_CONTACT_RADIAL_MAXIMAL.md),
where two distinct common lines must split.

The first bound follows from the
[spanning theorem](A_STRICT_RADIAL_GENUS.md) and the three
independent functions \(1,t^{-1},t^{-2}\) among the
constant combinations. For the second, the angular dimension
is \(r-2\), and \(b\) is a unit vector perpendicular both
to \(\lambda\) and to the fixed nonzero exposing direction
\(w\in K\), as in the [binary proof](A_STRICT_CONTACT_BINARY.md).
Thus its range has dimension at most \(r-3\). Moreover the fixed
equalities among the \(b_i\) put \(b\) in a subspace of
dimension \(j_0-1\) inside \(K\), so its unit condition
bounds the rank by \(j_0-2\). This gives the refinement.
One should not add the loss from the condition involving
\(w\) when it may already follow from the fixed equalities.

## Coefficients along a level of the normal

Fix an initial general angular parameter. In the quotient
of dimension \(r-2\) write
\[
 H=\{X:\langle X,1/Z(t)\rangle=0\text{ identically in }F\}.
\]
This space has dimension \(f=r-2-M\). Write \(z'\) for the
moving angular point on a local smooth level of \(b\)
through the initial one. Such a level has dimension \(k\)
by constant rank. Then
\[
             P_j(z')\in L P_j+H\qquad (j=0,1,2),            \tag{2}
\]
understood locally, with analytic or formal coefficients.

Here is the argument, including the higher derivatives in
the parameters. Use local algebraic coordinates on the level,
and let \(\partial\) be any iterated partial derivative in
them, with \(t\) fixed. These derivations act on the algebraic
function field by separability and kill \(b\).
For \(d=0,1,2\), consider
\[
  \sum_i a_i\,\frac{\partial(t\partial_t)^d Z_i}{Z_i}
          =\sum_{j=0}^2 j^d t^j
                         \langle\partial P_j,1/Z(t)\rangle . \tag{3}
\]
Use \(0^0=1\). The right side is regular away from the
endpoints, since the possibly ramified derivatives of both
shifts disappear. At the endpoints use the left side.
The Laurent series in \(t\) or \(1/t\) have algebraic
coefficients and differentiation on those coefficients
cannot lower any order, even after iteration. Thus (3) is
constant on the curve. Vandermonde inversion gives (2) for
all Taylor coefficients by the three original moments.
One may work on a real open patch throughout, choosing
a general point preserving the ranks of the fixed linear
spaces. The algebraic germ identities then hold analytically.
In particular no variation of a fixed endpoint is being
assumed to preserve a moving pole away from the endpoints.

The vectors \(P_j\) are independent modulo \(H\), by
the three nonzero moments. Let
\[
             W=H+\sum_j L P_j.
\]
For \(Y=P(1)\), the projected output \(Y\) on this
level of \(b\) has injective differential. In fact the
two stationary equations determine both shifts analytically
from \(Y\) on the real sheet, since their Jacobian is
negative definite, and the marked output has full angular
rank. Also the differential of the logarithm of the product
with weights \(a_i\) is \(\langle dY,1/Z(1)\rangle=0\).
Here the original constant in the product is independent
of the angles on the chosen patch by normalization of
the marked geometric mean. This linear functional is
nonzero on \(Y\), with value \(A\). Thus \(k\le f+2\).

Suppose equality. The cone of values \(cY(z')\) for positive
\(c\) near one then contains a neighborhood of \(Y\) in \(W\),
by (2) and the inverse function theorem. Let \(W_j\) be
the span of \(P_j(z')\) on the patch. It is contained
in \(L P_j+H\). We claim
\[
                         W=\bigoplus_j W_j .                \tag{4}
\]
The sum contains an open set. To see directness, take a
relation \(\sum X_j=0,\ X_j\in W_j\).
Apply (2) at every general starting point on the same
level, using analytic continuation on the patch. Pairing
with its \(1/Z(t)\) gives a sum of three multiples of
\(t^{-j}\), so each term is zero identically. At \(t=1\)
this says that \(X_j\) is annihilated by the gradient
at every point of the open cone, by homogeneity.

On this cone the gradient is that of the stationary value of
\(\sum_i a_i\log|Z_i|\), using the analytic critical shifts
from the initial chamber. Its derivative in a direction
\(X\) paired with \(X\) is
\[
                 -\sum_i a_i
                    (X_i+\dot u+b_i\dot h)^2/Z_i^2 .
\]
This follows by differentiating stationarity and inserting
the two shift terms. It is strictly negative for any
nonzero real quotient direction. Thus \(X_j=0\), proving
(4) over the real patch and hence after scalar extension.

## Varying just the middle coefficient

By (4), at a point \(cY(z')\) in that open set the three
summands \(cP_j(z')\) are the **fixed linear projections**
onto \(W_j\). Their pairings with the gradient are exactly
\(A_j\), by the moments at one and homogeneity.
Consequently on the line
\[
                       P_0+xP_1+P_2,\qquad x\sim1,
\]
the logarithm of the stationary product has derivative
\(A_1/x\). In particular the varying letters \(U_i(x)\)
on this line satisfy the same stationary sums and
\[
              \prod_i U_i(x)^{d a_i}
                   =\text{const}\ x^{d A_1}
\]
after clearing denominators. They are algebraic by the
stationarity Jacobian.

The [logarithmic endpoint proof](A_STRICT_CONTACT_RADIAL_METRIC.md)
applies to this new line of polynomial degree one. Only
the last numerical consequences using exponent \(A-1\)
are changed. In detail the two shifts have no finite
poles, the product makes every letter a unit away from
zero and infinity, and the bounded chamber argument
gives only exponents zero and one at both endpoints.
The total weight of ones at every place is \(A_1\).
Thus at infinity the support of each leading vector
\[
                       P_1+d_0\mathbf 1+d_1 b_\bullet
\]
has weight \(A_1\).

There is at most one such pair \((d_0,d_1)\).
Indeed choose three noncollinear leading shift pairs
from the **original** quadratic. The lines through each
pair of vertices have three distinct slopes, since
each line is given by some slot from the intersection
of the incidence sets. Each such group of slots has
weight at least \(A-2A_2=A_1+1\).
For two different shift pairs on the new line, the
difference vector can vanish on at most one of the
three slopes. Their combined support must therefore
have weight at least \(2(A_1+1)>2A_1\), impossible.

Consequently some slot has exponent one at every infinity
place of the new line, since \(A_1>0\).
Each such slot is a constant times \(x\), by equality
of zero and pole degrees. The same set of slots exhausts
the weight \(A_1\) at every zero place. The other slots
are constant. The first stationary sum thus splits into
two identically vanishing proper subsums, including at
\(x=1\). This contradicts the general marked normal.
So equality \(k=f+2\) is impossible, proving (1).

This argument uses the angular family. A fixed algebraic
curve satisfying just the two stationary sums and the
product identity would not justify the independent variation.
