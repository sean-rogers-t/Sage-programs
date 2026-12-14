# A second proof for the high odd E8 terms

This is independent of the [four-coordinate argument](E8_ALL_ODD_QUARTIC.md)
after construction of the [restricted spaces](E8_ALL_COMPETITOR_JETS.md).
It complements the [nonzero even part](E8_ALL_COMPETITOR_QUARTIC.md).

**Claim.** Let \(12\le l\le38\), \(0\ne H_l=hJ\in V_l\)
odd under a change of sign of one coordinate. For every
\(\tau\in\mathbb C\),
\[
      F=M(\nabla H_l)+\tau N(\nabla H_l)^2
\]
is nonzero. Any irreducible invariant factor whose square
divides \(F\) is associated to \(h\), and this requires
\(\tau=-1\). Here irreducibility is in the invariant ring,
with [notation as in the low degrees](E8_ALL_QUARTIC.md).
The [axis proof](E8_ALL_AXIS_CONTACT.md) rules out persistence
of this square for the full equation.

## Cancelling the coordinate factors

Set \(y_i=Z_i^2\) and \((a,b,c,d,e,v)=(e_1,\ldots,e_6)(y)\),
so \(v=h^2\) and \(J\) is a symmetric polynomial in \(y\).
Write \(N,M\) for their values on the gradient. Put
\[
  V_i=\prod_{k\ne i}y_k,\qquad
  Y_i=V_i(J+2y_i J_i)^2,\qquad N=\sum Y_i,\quad M=\sum Y_i^2
\]
where \(J_i=\partial_{y_i}J\). These are the squares of the
gradient components and their first two power sums. At \(h=0\)
one has \(F=(1+\tau)e^2J^4\). The two-zero restriction in
the axis proof gives \(J|_{v=0}\ne0\), so a factor \(h\)
requires \(\tau=-1\).

For a different irreducible invariant square divisor take
its conjugate under \(h\mapsto-h\). Either it is fixed
(the anti-invariant case would force \(h\)), or the two are
coprime and we can take their product. Thus there is a
positive-degree homogeneous symmetric polynomial \(D(y)\)
prime to each \(y_i\), with \(D^2\mid F\) in the symmetric
polynomial ring. The quotient is symmetric by cancellation.
If \(F=0\) there is such a \(D\) as well. Form the polars
\[
  R_i=\frac{N\,\partial_{y_i} M-2M\,\partial_{y_i}N}{2V_i}
     =\frac{N\,\partial_{y_i} F-2F\,\partial_{y_i} N}{2V_i}.
\]
They are polynomials. When \(y_k=0,\ k\ne i\), \(M=N^2\)
identically on that hyperplane so the numerator vanishes.
It follows that \(D\) divides every \(R_i\). Their degree
in \(y\) is \(n=3l-9\) and their parameter degree is six.
This removes \(\tau\) and the forced coordinate factors
in the same calculation.

## Projective checks

On **every** projective line \(y=uA+wB\), the degree-\((n,n)\)
homogeneous resultant of \(R_1,R_2\) must vanish. Either \(D\)
vanishes identically there or it has a projective root.
The resultant is homogeneous of degree \(12n\) in
the parameter vector. Reduce these necessary identities modulo
32003 after projectively normalizing the parameters. This is
valid for a hypothetical complex solution by taking one over
a number field with the same degree data, then using a place
over this prime. The argument uses homogeneous polynomial
conditions, so no scalar \(\tau\) has to stay finite and no
specialized factor has to keep its degree. Take integer
lifts of the lines used over the finite field.

For \(l=12,14,\ldots,38\) the odd-space dimensions are
\[
                1,1,2,2,1,3,1,2,2,1,1,1,0,1.
\]
[The checker](tools/check_e8_all_odd_polar.py) substitutes
two fixed lines, only one in the one-dimensional cases.
For dimension one a single resultant is nonzero. For
dimension two the two binary forms have constant gcd in
the affine chart and full degrees \(468,540,828,900\) for
\(l=16,18,26,28\) respectively. These are interpolation
calculations using the proved degree bound, including a
separate check at infinity. There is no common projective
zero even over the algebraic closure.

## Three parameters in degree 22

Now \(J\) has weight eight in the elementary generators of
weights one through six. Write \(L=[bv]J\), a linear form
in its three parameters. On the parameter line \(L=0\)
modulo 32003 the same polar calculation gives relatively
prime binary resultants, both of degree 684. Consequently
\(L\) is nonzero after reduction and in characteristic zero.

In the symmetric generators \(N,M\) have weights 21 and 42.
Set \(a=c=e=0\), keeping \(b,d,v\). Then \(N=0\) by weight
parity and \(M\) has the form
\[
 M=v\,P(v),\quad \deg_v P=6,\qquad
 [v^6]P=-96L^4,\quad P(0)=-2d\,J(b,d,0)^4.
\]
Here \(J(b,d,0)\) denotes the same restriction at \(v=0\).
For the leading coefficient set \(b=d=0\) too. Then the
six \(y_i\) satisfy \(y_i^6=-v\) and \(Y_i=4v^3L^2 y_i^3\).
At \(v=0\) the two small roots of
\(y^6+b y^4+d y^2+v=0\) have \(y^2\sim-v/d\) over the
function field in \(b,d\). Each contributes
\(-dvJ(b,d,0)^4\) to first order in \(M\). The other four
contribute only at higher orders. Equivalently the checker
evaluates the derivatives of \(J\) before restriction,
reduces \(Y_i\) modulo that sextic and applies Newton sums.
It checks rank three for the coefficient forms of
\(b^4,b^2d,d^2\) in \(J(b,d,0)\) by reduction at 32003.
Thus \(P(0)\ne0\) over the function field in \(b,d\).
One must keep the full sextic. The tempting simplification
to a cubic in \(v^2\) at \(b=0\) fails for general \(b\).

The coefficient of \(v^7\) in the unrestricted \(F\) is
this same nonzero constant by weight. Therefore \(D\)
has positive degree in \(v\) and constant leading coefficient
there. Its square persists under the restriction. The root
at \(v=0\) is simple over the function field, so \(P\)
must have a repeated root. Hence the \((6,5)\) resultant
of \(P,P'\) vanishes identically as a polynomial in \(b,d\).
This necessary identity reduces because \(N\) vanishes
identically on the slice and no coefficient of \(\tau\)
is needed.

At \((b,d)=(0,1),(1,1),(1,2)\) the three resultants have
degree 44 in the parameters. Divide out \(L\) with respective
multiplicities \(12,11,11\) over the prime field, permitted
by the line test. The three remaining forms of degrees
\(32,33,33\) generate a zero-dimensional homogeneous ideal.
This excludes every projective parameter and proves the claim.

~~~sh
sage -python tools/check_e8_all_odd_polar.py
~~~
