# E8 quartic and stationary-value audit

This is a separate check of the [low-degree quartic exclusion](E8_ALL_QUARTIC.md)
and [stationary-value comparison](E8_ALL_AXIS_CONTACT.md). It
uses the same integral bases from the [restricted-space calculation](E8_ALL_COMPETITOR_JETS.md).
It does not import the quartic, polar or stationary-value routines
of the main calculation. The low-degree elimination uses only
four coordinates and the first missing odd term. The axial check
uses ordinary vector coordinates over a finite field.

## 1. Low-degree elimination with two coordinates zero

Use \(N_L=\sum(\partial_i L)^2\), \(M_L=\sum(\partial_i L)^4\)
with ordinary Cartan derivatives. Put \(p=4l-4\) and write the
polynomial to test as \(F=Q_p+rN_{H_l}^2+sM_{H_l}\), absorbing
signs in \(r,s\) with \((r,s)\ne(0,0)\).

Suppose the even part of \(H_l\) under a single sign change
is nonzero. On setting \(Z_5=Z_6=0\) use \(a,b,c,d\) for the
remaining elementary symmetric functions of the squares.
In the six-generator invariant ring the substitution is
\(e=h=0\). It kills all first derivatives of the odd part
of \(H_l\) and both normal derivatives of the even part.
Write \(E\) for this restriction of \(H_l\) and \(V\) for
that of \(Q_p\). The restricted test becomes
\[
                       V+r N_E^2+s M_E.                  \tag{1}
\]

For \(l=4,6,8\), the space of \(E\) has dimension one. Normalize
its coefficient to one by scaling both quartic parameters.
For \(l=10\) there are two independent even basis vectors.
Use the charts \(E_0+xE_1,E_1\). Then \(Q_p=0\), so for the
nonradial case normalize \(s=1\). These are the dimensions used
in the four-coordinate tests.

| \(l\) | even \(H_l\) | even \(Q_p\) | odd \(Q_p\) |
|---|---:|---:|---:|
| 4 | 1 | 2 | 1 |
| 6 | 1 | 2 | 1 |
| 8 | 1 | 1 | 2 |
| 10 | 2 | 0 | 0 |

The [checker](tools/check_e8_all_quartic_review.py)
verifies exactly over \(\mathbb Q\) that (1) is nonzero for all
these parameters. Even for general \(V,r,s\) in the first
three rows, vanishing implies all coefficients are zero.
For \(l=10\) it also checks \(N_E\ne0\) on both charts,
covering the radial case.

A nonconstant homogeneous invariant \(D\) whose square divides
\(F\) consequently stays nonzero of positive weight after
restriction. The checker proves that such a square in (1)
requires \(V=0,\ s=0\). Here are details of the separate
elimination.

* For a symmetric polynomial \(E\) in \(n\) squares with
  elementary generators \(e_i\), multiply in the free
  polynomial quotient by \(L(t)=\prod(t-Z_i^2)\). Define
  \(c_0=1,\ c_j=e_j-t c_{j-1}\) and
  \(u(t)=4t(\sum_{j=1}^n c_{j-1} E_{e_j})^2\).
  Then \(u(Z_i^2)=(\partial_i E)^2\). The traces of
  multiplication by \(u,u^2\) are \(N_E,M_E\) respectively.
  This follows first with distinct roots, hence as a
  polynomial identity. The same routine works in five
  coordinates for the odd calculation.
* Give \(a,b,c,d\) weights \(1,2,3,4\). If \(v\) is the last
  variable occurring in the restricted divisor, every monomial
  of (1) must have weight at least \(2\,\mathrm{wt}(v)\) in
  the variables through \(v\), by divisibility. Impose these
  equations first. For every possible degree \(k\ge2\) of (1)
  in \(v\), set its higher coefficients to zero. A square
  involving \(v\) forces the degree-\(k\) discriminant in \(v\)
  to vanish identically.
* Specialize the other three variables, in order, to
  \((0,1,0),(0,0,1),(1,0,0),(1,1,0),(1,0,1)\), omitting
  any test where the polynomial degree in \(v\) is already
  lower than \(k\) before choosing the parameters. Keep the
  discriminant as a polynomial in the parameters, so later
  degree drops are included. Each nonzero equation can be
  replaced by the product of the distinct factors. The ideal
  contains eighth powers of all coefficients of \(V\) and
  of \(s\), or eighth powers of all coefficients of the
  degree-\(k\) term, forcing a lower degree. For \(l=10\)
  the first outcome means the unit ideal. Only the coefficient
  equations are carried down to lower degrees.

The first three rows permit one more constraint. The restricted
\(N_E\) is irreducible even over \(\mathbb C\) because its degree
is one in its last occurring variable and its coefficient and
constant term are coprime. Thus when (1) is just \(r N_E^2\), the restriction
of \(D\) is proportional to \(N_E\). The derivative \(F_h\)
in the invariant ring, evaluated at \(h=e=0\), must be divisible
by \(N_E\). The derivative of the norm square already is. Hence
the same is true of the coefficient of \(h\) of \(Q_p\)
evaluated at \(e=0\). The checker reduces the latter odd basis
restrictions modulo \(N_E\) and the remainder vectors have full
column rank. All odd coefficients of \(Q_p\) must also vanish.
This proves the radial conclusion.

## 2. The pure odd cases

For \(l=10\) the [pure odd test](E8_ALL_ODD_QUARTIC.md) applies.
For \(l=6\) normalize \(H_l=h\). The restriction of \(F\) to
\(h=e=0\) is just \(V\). If \(V\ne0\), the four-coordinate
test with zero quartic parameters already rules out any square.
Thus in the repeated case
\[
              F=h C+(r+s)e^2-2s d h^2 ,
\]
where \(hC\) is odd and \(C\) is even in \(h\). If \(C\ne0\),
\(C|_{h=0}\) is a scalar multiple of the one indicated odd
basis restriction. The checker verifies that this restriction
is squarefree and not divisible by \(e\). In particular the
displayed \(F\) is never zero.

When \(r+s=0\) and \(C\ne0\), \(h\) occurs once. A nonassociate
square factor would remain a square on setting \(h=0\) after
dividing by \(h\), impossible. With \(C=0\) only \(h\) can occur
twice. When \(r+s\ne0\) the restriction of any nonconstant
square divisor's base must be proportional to \(e\). Its degree
is then 10, so its square accounts for all of \(F\) up to a
scalar. The linear coefficient in \(h\) would be divisible
by \(e\), forcing \(C=0\). After normalizing the divisor to
\(e+hB\), weight gives \(B\) independent of \(h\), and the
linear coefficient forces \(B=0\). Thus \(s=0\). This exhausts
the cases.

## 3. Separate audit of the stationary equation

Let the first term be odd and let \(g_4=e_2(Y_i^2)\) after
normalization. In the notation of the axial proof, the gradient
of \(H_l\) at \((s,w)\) has components
\(f(w)+O(s^2),s Df(w)+O(s^3)\).
Thus the leading term of the transformed equation at \(t=0\)
is \(-s^2 f^2\|Df\|^2\). Over the real rational function field
this quadratic coefficient is nonzero. Any repeated divisor
whose initial includes \(h\) therefore meets this axis simply
after removal of its initial power of \(t\). Its root in \(s\)
must give a stationary value of zero by formal differentiation
and uniqueness for the simple derivative.

A perturbation of the even part of \(H\) at gap \(k\) adds
\(t^k DE\) to the transverse gradient on \(s=0\). At weight
two in \(s,t^k\), the contribution of the quartic is exactly
\(f^2\|s Df+t^k DE\|^2\). Higher target terms restricted
to a vector axis have no transverse linear term by the D5
stabilizer. Thus, writing \(P=\prod w_i\), the first possible
stationary correction comes by substituting
\[
         s=t^k\frac{P C-2 f^2(Df,DE)}{2 f^2\|Df\|^2}
              +o(t^k)
\]
in the equation. Earlier changes in the odd part of \(H\)
vary \(f\) by terms of positive order only. They do not change
the coefficients at the first possible gaps. The earlier
untied and tied value terms of the axial proof are separated
by setting one \(w_i=0\), since \(f=0\) there while a
nonzero even restriction remains nonzero as a polynomial.

For \(l\ge12\), \(Q=0\) and a tie with a higher axial term
requires the first even perturbation to have degree at least
\(3(l-1)+1\ge34\), beyond the last possible even degree 32.
The stationary identity would force \(Df,DE\) to be parallel
by real Cauchy–Schwarz. If \(m=\deg E\), Euler homogeneity
then gives \((l-1)f DE=m E Df\), and \(E^{l-1}/f^m\)
is constant. This is again impossible on setting a further
coordinate to zero. If there is no even perturbation, the
nonconstant axial term itself rules out the identity.

For \(l=6,10\) the checker constructs evaluation matrices
at ordinary \(w\) with entries in \(\mathbb F_{65537}\).
It computes the derivatives of the elementary generators from
\(\prod(1+w_i^2 t)\) by removing one factor and multiplying
by \(2w_i\), then differentiates the product \(P J\) directly.
For each gap \(k\), use the basis of \(V\), any possible
axial term \(f^{4+2k/(l-1)}\), and the unordered polarizations
of the quadratic expression
\[
              \frac{(P C-2 f^2(Df,DE))^2}{4f^2\|Df\|^2}
                         - f^2\|DE\|^2 .
\]
Only rows with invertible denominator are used. Full column
rank of these evaluations proves independence over characteristic
zero, by lifting the integer points and clearing the denominators.
The computation uses fixed points and needs no assertion of
genericity. Separate rank tests on four-coordinate evaluations
check the two-coordinate restrictions and the absence of even
terms beyond degree 32. In order \(k=2,4,\ldots,38-l\) the
stationary ranks are

* \(l=6\), \(11,7,11,6,11,3,6,3,3,2,1,0,1,0,1,0\).
* \(l=10\), \(6,1,6,1,3,3,1,1,2,0,1,0,0,0\).

## 4. Polar proof in the high odd case

The [six-coordinate polar calculation](E8_ALL_ODD_POLAR.md)
and the [four-coordinate normal calculation](E8_ALL_ODD_QUARTIC.md)
use different tests after construction of the common integral
bases. I checked the former argument against the following
points.

* The passage to a symmetric divisor uses the product with its
  conjugate only for **nonassociate** factors. A fixed associate
  must be even unless it is the exceptional \(h\). In the
  symmetric ring a factor of one \(y_i\) would imply a factor
  of their product and hence of \(h\) in the larger ring.
  So none of the cancelled coordinates can remove the divisor.
* With \(Y_i\) as in that proof the polar numerator divided
  by two is \(\sum (N Y_i-M)\partial_jY_i\). Its restriction
  at any \(y_k=0\) for \(k\ne j\) vanishes, since on this
  hyperplane \(M=N^2\) identically and \(j\) is tangential.
  The degree is \(3l-4\) in the squares before removing the
  five linear factors, and six in the coefficients. Thus the
  homogeneous line resultant has parameter degree \(12(3l-9)\).
  If one degree drops on dehomogenizing, the leading coefficient
  of the other form to the power of the drop is required.
  If both drop, the resultant vanishes at infinity. The checker
  implements these alternatives and tests the remaining
  parameter point at infinity. I reran it, obtaining constant
  gcds and both full degrees \(468,540,684,828,900\) on the
  five parameter lines in the indicated order.
* In degree 22 the parameter line first excludes reduction
  to \(L=0\), where \(L=[bv]J\). Thus the leading coefficient
  of degree seven in \(v\) is a nonzero **scalar**. A
  nonconstant square divisor is forced to have positive degree
  with a constant leading coefficient in \(v\). The restriction
  \(a=c=e=0\) keeps this degree, so the sextic discriminant
  obstruction applies. The line argument and this reduction
  use the same prime 32003.

For an independent computation of the last discriminants,
pair the six roots \(y_i\) as \(y,-y\). Their squares \(t\)
are the three roots of
\[
                         t^3+b t^2+d t+v.
\]
On this slice \(J\) has even weight eight, so derivatives in
the odd-weight generators vanish. Direct differentiation gives
\[
          W(t)=J+2vJ_v-2tJ_b-2t(b+t)J_d,\qquad
          Y_i=v W(t)^2/y_i .
\]
Thus \(N=0\) and the polynomial \(M/v\) is the trace on the
**cubic** quotient of
\[
                    -2(t^2+b t+d)\,W(t)^4.
\]
This uses \(v/t=-(t^2+bt+d)\). The auxiliary cubic concerns
the squared roots only. The resulting polynomial in \(v\)
still has degree six, with leading coefficient \(-96 L^4\)
and constant term \(-2d J(b,d,0)^4\).

The checker computes this trace by multiplication on
\(1,t,t^2\) and takes discriminants directly over both
\(\mathbb F_{32003}\) and \(\mathbb F_{1009}\).
In both fields the powers of \(L\) removed from the three
discriminants at \((b,d)=(0,1),(1,1),(1,2)\) are
\(8,7,7\). They differ by four from the resultant powers
because the leading coefficient is a scalar times \(L^4\).
The three residual forms have degrees \(32,33,33\) and
generate a homogeneous ideal of dimension zero in both
fields. The second prime corroborates this restricted
calculation. It is not combined with a different prime's
line exclusions to infer a projective exclusion.

These are checks of the indicated local implications, conditional
on the restricted-space and nonconstant-axis inputs. They do
not settle the transfer of the repeated divisor through earlier
scalings.

~~~sh
sage -python tools/check_e8_all_quartic_review.py
~~~
