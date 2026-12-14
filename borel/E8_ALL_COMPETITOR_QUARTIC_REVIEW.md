# Independent high even quartic audit

This is a second certificate for the [high nonradial quartic
test](E8_ALL_COMPETITOR_QUARTIC.md), treating every \(12\le
l\le38\) with nonzero even part in \(H_l\). The shared geometric
hypothesis is a repeated homogeneous invariant divisor of
\(M(\nabla H_l)+\tau N(\nabla H_l)^2\), with \(\tau\) completely
free. The test also excludes vanishing identically.

## Reduction in characteristic 1009

Let \(H_l^+\) be the part even in every \(Z_i\). The projected
ambient operators preserve this parity because each restricted
root moment is even in each coordinate. Directly normalize the
coefficients of \(H_l^+\) in the elementary symmetric functions
of the six squares at a place above 1009. They can be taken
algebraic as in the first proof. One coefficient is now a unit.
The differential equations survive reduction since the only
denominators in the root moments are powers of two. Thus the
reduced nonzero coefficient vector lies in the kernel computed
using [alternating divided powers](E8_ALL_COMPETITOR_JETS_REVIEW.md),
independently of the rational Schur bases.

On \(Z_5=Z_6=0\) each derivative of the omitted odd part
vanishes. In the four remaining squares \(y_i\), the restricted
basis again has ranks
\[
                   2,1,3,1,2,2,1,1,1,0,1,0,0,0 .
\]
In particular a positive-degree homogeneous divisor cannot
disappear by this substitution unless the whole expression
vanishes after substitution. In that event all polar equations
below hold as well. We only reduce homogeneous necessary
equations on the coefficients of the even potential, so no
choice of integral \(\tau\) is needed.

## Polar tests

As before write \(A=\sum y_i^2 P_i^4,\ B=\sum y_i P_i^2\)
for the restricted potential \(P(y)\). Take
\(T_j=B\partial_j A-2A\partial_j B\) with \(j=3,4\) on three
new projective lines in \(y\). A common divisor requires the
degree-\(m=3l-4\) binary forms \(F,G\) on any such line to
share a root. The \(m\)-row Bézout matrix has entries obtained
by expanding
\[
                \frac{F(t)G(z)-F(z)G(t)}{t-z}.
\]
It must be singular. A finite common zero annihilates the
matrix by evaluation and a zero at infinity kills the highest
row. This test therefore needs no degree-drop exception.

For a binary parameter line the matrix entries have degree at
most twelve in the affine parameter. The checker interpolates
them at thirteen points and then evaluates the determinant at
\(12m+1\) points. Its degree is at most \(12m<1009\) in all
two-parameter tests. The gcd and the leading coefficient,
also evaluated at infinity, exclude a common projective zero.
With only one basis vector one invertible matrix suffices.

## The three-parameter check

For \(l=16\) recompute \(A,B\) by Newton sums through index
fourteen, without remainder division in the four-letter
algebra. Write \((a,b,c,d)\) for the elementary generators
and \((p,q,r)\) for parameters in this new harmonic basis.
As in the first proof the coefficient of \(d^7\) in \(A\)
is \(u a^2+v b\). If \(v\ne0\), any square divisor has
positive degree in \(d\) with constant leading coefficient.
The degree-\((7,6)\) resultant at \((a,b,c)=(0,1,0)\)
must vanish whether \(v=0\) or \(v\ne0\).

Its distinct factors have degrees \(1,1,1,1,2,10\). Let
\(Z\) be the product of the four lines. The preceding
Bézout tests exclude every point of \(Z=0\). Since
\(v\mid Z^4\) modulo 1009, we can use the constant leading
coefficient argument back in characteristic zero. Normalize
by the line \(354p+q-277r=1\) over the residue field. This
misses no point under consideration.

Take the two elementary-coordinate polars \(T_a,T_c\)
at \((a,b,c)=(17,21,27)\) and \((3,19,38)\). Each polynomial
has \(d\)-degree at most ten. A common finite root is required
at both samples. Compute the order-ten Bézout determinant in
each case. In \((p,r)\) each has total degree at most 120.
The checker first interpolates all entries on a \(13\)-by-\(13\)
grid, then takes determinants on the full grid of 126th roots
of unity and applies inverse Vandermonde matrices. Both grids
have distinct coordinates in the prime field. Together with
the remaining degree-twelve product, the two determinants
generate an ideal with quotient dimension ten. The significant
additional test is that \(Z^2\) belongs to this ideal. Thus all
of its geometric points lie on previously excluded lines,
even over the algebraic closure.

This verifies the high even exclusion using a different prime,
basis construction, lines, polar directions and elimination.
It is a project deduction. It does not decide the pure odd
case, the axis exception or the transport of the repeated
divisor.

~~~sh
sage -python tools/check_e8_all_competitor_quartic_review.py
~~~
