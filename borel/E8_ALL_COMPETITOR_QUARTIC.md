# High quartic terms with a nonzero even part in E8

Use the [restricted D6 invariant spaces](E8_ALL_COMPETITOR_JETS.md)
and the [quartic test](E8_ALL_QUARTIC.md) for the geometric
inverse comparison of the E8 Springer–Cayley maps.
Let \(12\le l\le38\) and \(H_l\in V_l\) have nonzero even
part under a change of sign of one coordinate. Since
\(-1\in W(D_6)\), \(l\) is even. Put
\(M(Y)=\sum Y_i^4,\ N(Y)=\sum Y_i^2\).

**Claim.** For any complex number \(\tau\), the polynomial
\[
                     M(\nabla H_l)+\tau N(\nabla H_l)^2        \tag{1}
\]
is nonzero and has no square of a positive-degree homogeneous
D6 invariant as a divisor. This is a project deduction with
a finite algebraic certificate. It treats the high-degree
case of the nonradial quartic where the even part survives.
Indeed \(4l-4>38\) leaves no possible harmonic term of that
degree, while a lower term would have to be squarefree by
harmonicity. No sign assumption on the repeated factor is
needed.

## 1. Restricting to two zero coordinates

Set \(Z_5=Z_6=0\). The odd terms are divisible by
\(h=\prod Z_i\), so their first derivatives vanish. The
even terms have vanishing last two derivatives there as
well. Put \(y_i=Z_i^2\) on the remaining four positions.
The restricted potential is a symmetric homogeneous
polynomial \(P(y)\) of degree \(l/2\). The checked dimensions
of its possible spaces for \(l=12,14,\ldots,38\) are
\[
                   2,1,3,1,2,2,1,1,1,0,1,0,0,0.
\]
The restriction is injective on the even part, proved by
column ranks modulo 32003 on the integral bases in the
restricted-space proof. Thus \(P\ne0\).

Write \(g_i=\partial_{y_i}P\) and
\[
         V_i=y_i g_i^2,\quad B=\sum V_i,\quad A=\sum V_i^2,
                \qquad f=A+\tau B^2 .
\]
Then the restriction of (1) equals \(16 f\).
If nonzero and divisible by the square of an invariant,
\(f\) has a nonconstant homogeneous symmetric square divisor.
Indeed any such invariant restricts to a symmetric polynomial
in the squares, of positive degree unless identically zero.
If \(f=0\) the same divisibility holds trivially.
We rule out both by eliminating \(\tau\).

If \(D^2\mid f\), then \(D\) divides each polar expression
\[
                T_i=B\,\partial_i A-2A\,\partial_i B
                    =B\,\partial_i f-2f\,\partial_i B .        \tag{2}
\]
This identity works in the \(y_i\) and also in their elementary
symmetric generators \(a,b,c,d\). The symmetric quotient
after dividing by \(D^2\) is again symmetric. All necessary
conditions below are homogeneous equations on the projective
coefficient vector of \(P\), with no remaining \(\tau\).

## 2. The projective line test

In \(y\) the four expressions in (2) have degree \(3l-4\)
and their coefficients have degree six in the parameters
of \(P\). For any pair of fixed integer vectors \(p,q\) set
\(y=v p+w q\). The forms \(T_1,T_2\) become binary forms
of degree \(3l-4\). A nonconstant homogeneous \(D\) either
vanishes identically on this line or has a projective zero
there. In either case the homogeneous resultant is zero.
Its parameter degree is \(12(3l-4)\).

This suffices when the basis dimension is one or two. With
one parameter a single nonzero resultant excludes all
possibilities. With two the [checker](tools/check_e8_all_competitor_quartic.py)
uses two lines and verifies that the two binary parameter
resultants have no common projective zero modulo 32003.
One computes them in one affine chart by interpolation at
\(12(3l-4)+1\) distinct points. Their gcd is constant and
at least one has full degree, retaining the test at infinity.
The same argument applies to any parameter line over the
finite field on which all the homogeneous resultant identities
are required. Since the field test uses necessary polynomial
equations, the lines do not require any genericity assertion.

The numerical polar calculation in \(y\) can also be read
directly from the chain rule. For \(W_i=g_i(V_iB-A)\) one has
\[
             T_j/2=W_jg_j+
                        2\sum_i W_i y_i\,\partial_i\partial_j P.
\]
Only values of the first two derivatives on the chosen lines
are required.

## 3. The three-parameter space at degree 16

Now \(P\) has degree eight. In \(a,b,c,d\), with weights
\(1,2,3,4\), \(B\) has weight 15 and \(A\) weight 30.
Write \(A_7=u a^2+v b\) for the coefficient of \(d^7\)
in \(A\). Since \(B\) has degree at most three in \(d\),
the same \(A_7\) is the coefficient in \(f\).

Suppose \(v\ne0\). The leading coefficient is squarefree
as a polynomial in \(a,b,c\). Therefore \(D\) must have
positive degree in \(d\) with a constant leading coefficient,
by considering \(D^2\) in that variable. Set \(a=c=0,b=1\).
Then \(B=0\) by weight parity and \(D\) stays nonconstant.
Consequently
\[
       A_0=A(0,1,0,d),\qquad
       W=\operatorname{Res}_{7,6}(A_0,\partial_d A_0)=0 .
\]
This resultant vanishes also when \(v=0\), by the common
root at infinity. It is homogeneous of degree 52 in the
three basis coefficients \((r,s,t)\).

In addition when \(v\ne0\), at every fixed \(a,b,c\)
the polars \(T_b,T_d\) in the elementary generators share
a root in \(d\). Their degrees are at most 10 and 9 by
weight, so their degree-\((10,9)\) resultant vanishes.
These conditions have degree at most \(114\) in the three
parameters.

### Finite exclusion

Normalize a hypothetical coefficient vector over a number
field at a place above 32003, so some entry is a unit.
One may take algebraic coefficients by the Nullstellensatz
on the identity with the proposed factor degrees fixed.
The homogeneous equations survive in the residue field.
The fixed integral vectors for the line tests can be chosen
by lifting the entries in the checker. The tests include
roots at infinity even under a drop of degree.

Modulo the prime, \(W\) is nonzero. Its distinct irreducible
factors have degrees \(1,1,1,1,2,10\). Every linear component
is excluded by the two-parameter line test in §2, now applied
to its parameter subspace over the finite field. Thus the
reduction does not lie on any of those four lines. The
coefficient \(v\) divides the fourth power of their product,
and \(t-5405r-15822s\) divides that product, as checked
directly. In particular \(v\ne0\) already in characteristic
zero, so the two extra polar resultants above are required.

Normalize to the affine chart \(t=1+5405r+15822s\) in the
residue field. Use the residual degree-twelve product from
\(W\) and the two polar resultants at
\[
                      (a,b,c)=(2,3,7),\quad(7,2,11).
\]
They generate the unit ideal over the finite field, excluding
a common point even over its algebraic closure. For the
bivariate resultants the checker interpolates on the
\(115\)-by-\(115\) grid of consecutive residues from zero.
This exceeds the degree bound in each variable. To compute
\(B,A\) directly, reduce powers of \(j\) modulo
\(j^4-aj^3+bj^2-cj+d\). The derivative \(g_i\) is the value
at \(j=y_i\) of
\[
       \varphi(j)=
         \sum_{k=1}^4 \frac{\partial P}{\partial e_k}
                  \sum_{m=0}^{k-1}(-j)^m e_{k-1-m}.
\]
The traces of \(j\varphi(j)^2\) and its square are \(B,A\).
The first four Newton sums therefore suffice after reduction.

This proves the claim in all the stated degrees.
The [second certificate](E8_ALL_COMPETITOR_QUARTIC_REVIEW.md)
recomputes the exclusion at a different prime from an
independent construction of the restricted harmonic spaces.

~~~sh
sage -python tools/check_e8_all_competitor_quartic.py
~~~

The proof treats only the case of a nonzero even part.
The odd part alone requires a separate argument, since its
entire first gradient vanishes on the restriction used here.
