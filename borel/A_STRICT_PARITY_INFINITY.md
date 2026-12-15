# A binary ramification test for three tying letters at infinity

This is a project deduction in the
[primary reciprocal slice](A_STRICT_CONTACT_INFINITY.md).
It starts with three maximal orders, a linear underlying
divisor and full pole order on all remaining letters.
Sections 6–8 then treat intermediate orders, quadratic
components, and a pole test for arbitrary tie sizes. It uses the gradient structure and
the strict concavity of the actual sequence of weight
coordinates. It does not assume that the infinity component
or its branches are real. The ingredients beyond the primary
slice are differentiation and the ordinary
Riemann–Hurwitz count for rational functions on the line,
recalled below.

## Statement

Work over the algebraic closure \(L\) of the angular coefficient
field in characteristic zero. As in the infinity test, use
polynomials \(p_i\) in the spatial variables on a vector space
\(E\), representing the output up to simultaneous translation.
Take a critical hypersurface \(S\) and reciprocal letters
\(W_i=p_i+T\) satisfying (1) there. In particular
\[
     \prod_i W_i^{a_i}=c\ne0,\qquad
     \sum_i\frac{a_i}{W_i}=0,\qquad
     \sum_i\frac{a_i\,dp_i}{W_i}=0.
 \tag{1}
\]
Here \(c\in L^\times\), and all \(a_i\) are positive integers
after common scaling. We require that **no value occurs
three times** among the \(a_i\). This holds in strict type A
since \(a_i-a_{i-1}=\lambda_i\) strictly decreases.

Suppose the output polynomials have degree at most \(d\)
and their degree-\(d\) differences are directions of the
gradient of a homogeneous polynomial \(F\) of degree \(d+1\).
Precisely, the leading part of each \(p_i-p_j\) is the
derivative of \(F\) in a constant direction attached linearly
to that contrast; degree below \(d\) gives zero in this
identity. This holds for any fixed linear transformation
of a polynomial gradient. As in the infinity test suppose
the leading forms of the nonconstant differences are
squarefree.

At a particular infinity branch assume the following.

* The component \(D\) at infinity is linear. Use its
  affine cone in \(E\), a hyperplane \(u=0\).
* The letters of maximal order \(\rho>0\) are just
  \(1,2,3\). All other letters have order \(-d\), in
  the normalization of the infinity test.
* For each cyclic triple \((i,j,k)\) of \(1,2,3\), the
  polynomial \(p_j-p_k\) has degree \(d\).
  Write \(v_i\) for its derivative direction, so
  \(v_1+v_2+v_3=0\). Its top form \(D_{v_i}F\) vanishes
  simply along \(D\). Write
  \[
          g_i=\left.(D_{v_i}F/u)\right|_{D}\ne0 .
  \]

**Theorem.** If \(g_1,g_2,g_3\) are not all proportional
over \(L\), then \(U=\langle v_1,v_2,v_3\rangle\) is a
plane in \(D\). Split \(D=U\oplus V'\) and write \(x\in U\),
\(Y\in V'\). Then all the ratios \(g_i/g_j\) belong to
\(L(Y)\). In particular the first nonzero normal coefficients
of the tying contrasts cannot give a varying direction in
either of the two tied source variables. If \(E\) has dimension
three the \(g_i\) must be proportional over \(L\).

## 1. The product forces a rational power identity

Put \(A_0=a_1+a_2+a_3\) and write
\(y_l=(p_l-p_1)_d|_D\ne0\) for \(l\notin\{1,2,3\}\),
using a subscript \(d\) for homogeneous part. Use the
infinity parameter \(z\) and the actual branch centered on
\(u=0\). Work on the affine cone by allowing the other
coordinates on \(D\) to be homogeneous parameters. Equivalently
one can dehomogenize a coordinate of \(D\) first, and restore
its common scale at the end. Set
\[
      \widehat p_i(z,u)=z^d p_i\big((x,Y,u)/z\big).
\]
Here \(x,Y\) may simply stand for the remaining independent
coordinates before choosing the splitting above. The ambient
\(\partial_u\) equation in (1) and the ordinary reciprocal
sum, at leading order, imply
\[
       \sum_{i=1}^3 \frac{a_i}{w_i}
        =\sum_{i=1}^3 f_i\frac{a_i}{w_i}=0,\qquad
       w_i=\operatorname{res}z^{-\rho}W_i,\quad
       f_i=\partial_u\widehat p_i(0,0).
\]
Since \(g_i=f_j-f_k\) and these differences are nonzero,
\[
               w_i=\frac{a_i B}{g_i},\qquad
                 B=\frac1{A_0}\sum_{i=1}^3 g_i w_i .
\]

The scalar \(B\) belongs to the rational function field of
\(D\), not just an extension of that field. Indeed
\(N=d+\rho\) is integral by the
[integrality test](A_STRICT_CONTACT_INFINITY.md). The
equation \(\widehat p_1-\widehat p_2=0\) has a simple root
in \(u\) at the generic point of \(D\) when \(z=0\).
Its implicit series therefore has rational coefficients,
and the actual branch agrees through every order below
\(N\). Now
\[
   A_0 B=[z^N]\sum_{i=1}^3 g_i\widehat p_i(z,u(z)),
\]
since \(\sum g_i=0\). The possible unknown order \(N\)
coefficient of \(u(z)\) enters this expression with
multiplier \(\sum g_i f_i=0\). This proves rationality.
Consequently
\[
       B^{A_0}=c'\,
           \frac{g_1^{a_1}g_2^{a_2}g_3^{a_3}}
                {\prod_{l\ge4}y_l^{a_l}},\qquad c'\in L^\times .
 \tag{2}
\]
This derivation uses the full conormal equation, not just
the existence of two or three positive orders.

## 2. The surviving binary polynomial

Suppose the three \(g_i\) are not all proportional.
The directions \(v_i\) then span a plane \(U\) with
three distinct projective directions. Commuting derivatives
of \(F\) gives on \(D\)
\[
                 (D_{v_i}u) g_j=(D_{v_j}u) g_i.
\]
Thus \(U\subset D\). In the indicated splitting,
\(F|_{u=0}\) is independent of \(x\) since both independent
derivatives there vanish. Put \(r=\partial_u F|_{u=0}\).
Then
\[
             g_i=D_{v_i}r,\qquad y_l=c_l r+b_l(Y)
 \tag{3}
\]
with \(c_l\in L\), because the remaining output contrasts
are also derivatives of \(F\).

Freeze \(Y\), working over the algebraic closure of \(L(Y)\).
We show that the ratios of the three derivatives do not
vary with the two remaining variables \(x\). Suppose they
do. In binary coordinates \((x_1,x_2)\), consider
\[
          \mathcal R=[-\partial_{x_2}r:\partial_{x_1}r]
\]
as a rational map to the projective line. The fiber over
the direction \([v_i]\) is given by \(g_i=0\) after removing
the common derivative divisor. Define
\[
             e_i=\frac{A_0}{\gcd(A_0,a_i)},\qquad
             \sum_{i=1}^3\frac1{e_i}\le1,\qquad e_i\ge2.
 \tag{4}
\]

## 3. A constraint on a binary homogeneous leading part

Let \(r_b\) be the highest homogeneous part of \(r\) in the
two variables, of degree \(b>0\). Suppose it has at least
two distinct linear factors. Then its corresponding rational
map \(R=[-\partial_{x_2}r_b:\partial_{x_1}r_b]\) on the
projective line has positive degree \(M\). Its fixed points
are exactly the roots of \(r_b\). Indeed a root of multiplicity
\(h\) contributes a common derivative factor of multiplicity
\(h-1\). After removing these common factors the degree is
the number of distinct roots minus one. In coordinates at
a root \([1:0]\), write \(r_b=x_2^h H\) with \(H(1,0)\ne0\).
The induced affine coordinate near the root has leading term
\(-((b-h)/h)x_2\) at \(x_1=1\), giving the nonzero negative
rational multiplier
\[
                              1-b/h .
 \tag{5}
\]
Away from the roots Euler's identity precludes a fixed point.

Take highest homogeneous terms in (2) in the two variables.
The derivative numerators are \(D_{v_i}r_b\), all nonzero
because \(r_b\) is not a power of one form. Each outside
factor has leading part either constant or a multiple of
\(r_b\). At a nonfixed point of the fiber over \([v_i]\)
therefore, (2) forces the local degree of \(R\) to be a
multiple of \(e_i\). Indeed at that point only the \(i\)-th
derivative vanishes. These are projective order comparisons
of homogeneous forms, or one may work in a chart where the
point is finite.

For a degree \(M\) rational function on the projective line,
the sum of local degrees minus one, taken pointwise over the
line, is \(2M-2\) by Riemann–Hurwitz. This also follows by
taking the divisor of its differential, subtracting twice
the pole divisor from its ramification divisor. If \(N_i\)
counts distinct preimages of \([v_i]\), then
\[
 M+2\ \le\ \sum_i N_i
    \ \le\ \sum_i\left(\frac M{e_i}+1-\frac1{e_i}\right)
    \ \le\ M+2 .
\]
The middle inequality allows one unramified fixed point per
fiber by (5). Thus every \([v_i]\) is fixed. In particular
\(M\ge2\), so equality also requires \(\sum 1/e_i=1\).
All nonfixed preimages of \([v_i]\) have local degree exactly
\(e_i\), and there is no other ramification.

The integer triples satisfying these conditions in (4) are,
up to permutation, \((3,3,3),(2,3,6),(2,4,4)\), by ordering
the denominators. Since \(1/e_i\le a_i/A_0\), equality of
the sums forces equality term by term. The first triple is
therefore excluded by the strict concavity of the marked
weight coordinates.

For the other two triples let \(l=\operatorname{lcm}(e_i)\).
Choose an affine coordinate where the three special points
have finite coordinates \(z_i\). Form the rational tensor
\[
          \Omega=\frac{(dz)^l}
              {\prod_i (z-z_i)^{l(1-1/e_i)}} .
\]
It is regular and nonzero at infinity, as the total denominator
degree is \(2l\). Pullback by \(R\) preserves its divisor.
Indeed at any nonfixed preimage of \(z_i\) the order is
\(-l(e_i-1)+l(e_i-1)=0\); at each fixed point the map is
unramified. Hence \(R^*\Omega=C\Omega\) for a single
nonzero scalar \(C\). Comparing the principal coefficients
at the fixed points yields
\[
                       C=R'(z_i)^{\,l/e_i}
                         \quad(i=1,2,3).
\]
The three multipliers in (5) are negative rational numbers,
but \(l/e_i\) have both parities in either remaining triple.
This is impossible, even over the algebraic closure.

## 4. A leading pure power does not evade the test

It remains to allow \(r_b\) a power of a single linear form
\(\ell\). On the affine binary plane, every irreducible
component of a fiber \(\mathcal R=[v_i]\) occurs with
multiplicity divisible by \(e_i\), except possibly an affine
line parallel to \(v_i\). To see this, away from all levels
of \(r\) in the denominator of (2), the same order comparison
applies after removing the common derivative divisor: its
total exponent in the numerator is \(A_0\). On an irreducible
factor \(Q\) of a level \(r-c_0\), of multiplicity \(a\),
the common derivative divisor has multiplicity exactly
\(a-1\). An additional zero of \(D_{v_i}r\) after cancellation
requires \(Q\mid D_{v_i}Q\). The derivative has smaller degree,
so it must vanish identically. This makes \(Q\) a line parallel
to \(v_i\). All such lines are in fact parallel to
\(\ker\ell\), by taking leading forms of \(r-c_0\).

Restrict to a generic affine line parallel to \(\ker\ell\).
It misses the exceptional lines, avoids base points of the
reduced rational map, and all finite points over \([v_i]\)
therefore have local degrees divisible by \(e_i\). If this
restriction has degree \(M>0\), the preceding count gives
\[
                      M+2\le\sum_i N_i
                      \le M\sum_i1/e_i+1\le M+1 ,
\]
since only the single point at infinity can be exceptional.
Thus the derivative ratio is constant on each such generic
line.

Take coordinates \(t=\ell(x), z\) along these lines.
If \(r_z=0\) the conclusion follows. Otherwise
\(r_t=c(t)r_z\) for a rational function \(c\). Write
\(r=\sum_{i=0}^m b_i(t)z^i\), \(m\ge1\). Comparing
coefficients gives \(b_m\) constant and
\(c=b_{m-1}'/(m b_m)\). Hence with \(B_1=b_{m-1}/(m b_m)\)
we have \(r=Q_1(z+B_1(t))\) for a univariate polynomial
\(Q_1\), by differentiating at fixed \(z+B_1(t)\).
If \(B_1\) is affine the derivative ratio is constant.
Otherwise no level of \(r\) has a linear component. The same
count now applies on an arbitrary generic line, ruling out
any nonconstant ratio. This completes the proof.


## 5. Consequence for the cubic gradient

Assume in addition that the top outputs are the image of
\(\nabla F\) under an **injective** linear map to the
quotient by common translation, that the same linear map
produces the complete output differences from a polynomial
gradient, and that \(F\) has no inactive linear direction.
Assume the full-degree differences are real harmonic in real
Euclidean coordinates on \(E\), allowing an invertible real
linear change of the source. Under these hypotheses the
triple branch of the statement requires **\(d\ge4\)**.

First, the three contrast directions cannot be proportional.
Otherwise all the pairwise output differences within the
triple are affine functions of a single polynomial. Since
all tend to zero, after shifting that polynomial these
differences are proportional. In the cyclic notation of §1
this makes
\(\sum g_i w_i=0\) by the same determinant cancellation
as \(\sum g_i f_i=0\), contradicting \(B\ne0\).
In fact if a linear relation among the full differences
has a constant term, taking residues shows that term is zero.

If the \(g_i\) were proportional over \(L\), a nontrivial
linear combination of two independent contrasts would have
top form divisible by \(u^2\). The hyperplane \(D\) is real
up to scale: a genuinely nonreal linear factor of a real
harmonic homogeneous polynomial would occur with its
conjugate, and the harmonic polynomial would be divisible
by a nonnegative quadratic. This is impossible by testing
spherical orthogonality against the quotient polynomial.
After choosing real \(u\), the proportionality constants of
the real \(g_i\) are real. The combination must therefore
vanish identically in top degree by harmonic squarefreeness,
contradicting that \(F\) has no inactive direction.

Thus we are in the case of (3), with a genuinely varying
ratio over \(L\). By the theorem, \(r\) depends on just one
linear form in \(x\) over \(L(Y)\), since its directional
derivatives are proportional over that field. At least one
outside factor \(y_l=c_l r+b_l(Y)\) has \(c_l\ne0\):
injectivity implies that all pairwise contrasts span the
direction space, and the tied ones are in \(D\). The scalar
\(B\) of (2) is regular wherever some \(g_i\ne0\), by
implicit differentiation in §1. Indeed its rational
expression uses only powers of that \(g_i\) in denominators.
Since the ratios of the \(g_i\) are constant over \(L(Y)\),
every zero of \(y_l\) in the binary plane over that field
must be a common zero of the \(g_i\) by (2).
Consequently \(r\) cannot have degree one in \(x\). Let
its degree there be \(b\ge2\).

Write the moving linear form as
\(A(Y)x_1+B_2(Y)x_2\), with coprime homogeneous coefficients
of the same degree \(s\). Such a representation follows by
taking the ratio of the coefficients of two binary derivatives
of the same degree; it is homogeneous of degree zero in \(Y\)
by simultaneous homogeneity. Nonconstancy over \(L\) gives
\(s\ge1\). The highest binary part of \(r\) is a multiple
of the \(b\)-th power of this form and the multiplier belongs
to \(L[Y]\), by coprimality of \(A^b,B_2^b\). Hence
\[
                         d\ge b(1+s)\ge4 .
\]
In particular this applies in the clean cycle setting with
a four-dimensional effective gradient and \(d=3\). The
[cycle degree bound](A_STRICT_PARITY_CYCLES.md) there
applies to the highest homogeneous part alone, so the
quartic potential already requires all four directions.
No nonlinear component or larger tie is excluded by this
corollary.

## 6. Removing the full outside pole assumption for a gradient

In the gradient setting of §5 we can in fact allow any
outside orders \(h_l<\rho\), **provided the entire family
of differences comes from the same polynomial potential
up to constants**, as specified there. Retain the full-degree
ties. In §1 replace \(y_l\) by the actual leading coefficient
of \(W_l\) for each \(l\ge4\). Since \(h_l<\rho\), this is
also the leading coefficient of \(p_l-p_1\) on the branch.
It is rational and regular wherever at least one \(g_i\)
is nonzero, because the required coefficient of the homogenized
difference has order \(d+h_l<N=d+\rho\), within the implicit
calculation of §1. All orders here are integral by the
integrality test. Formula (2) remains valid.

Assume the \(g_i\) are not all proportional, as is necessary
by §5. For \(h_l=-d\), (3) still holds. For \(h_l>-d\)
the leading degree-\(d\) contrast vanishes on \(D\).
Its derivative direction \(v_l'\) lies in \(D\). Indeed
the same mixed derivative equation used in §2 gives
\((D_{v_l'}u)g_i=0\), since \(v_i\in D\).
A zero contrast direction is harmless.

We claim that every such \(y_l\) is constant along generic
fibers of \(r,Y\). This is a consequence of the **full**
gradient identity. Let \(F_z\) be the degree-\((d+1)\)
homogenization of the potential, reducing to \(F\) at
\(z=0\), and substitute the rational implicit approximation
\(u=\phi(z,x,Y)\) through order \(N-1\).
On that graph put \(r_z=(\partial_u F_z)|_\phi\).
The two \(x\)-derivatives of \(F_z\) taken before substitution
reduce modulo \(z^N\) to constants in \(x,Y\), namely terms
from possible affine output offsets, since the tied
differences have order at least \(N\). Define
\(P_j=(\partial_{Y_j}F_z)|_\phi\), also with the derivative
taken before substitution. Taking the exterior differential
in \(x,Y\) of the exact differential of \(F_z|_\phi\)
gives
\[
          dr_z\wedge d\phi+\sum_j dP_j\wedge dY_j=0
                                           \pmod {z^N}.
\]
Use \(r_z,Y\) and one remaining binary coordinate as local
formal coordinates near the generic point. This is valid
because \(r_z\) reduces to \(r\) with nonzero binary
gradient. The displayed equation shows that every \(P_j\)
is independent of that remaining coordinate modulo \(z^N\)
at fixed \(r_z,Y\). The same holds for each homogenized
intermediate contrast, since its direction is in \(D\).
Taking its first nonzero coefficient gives the claim for
\(y_l\), now at fixed \(r,Y\).

Over the frozen coefficient field this says that
\(d y_l\wedge dr=0\) in the two variables. Every prime
divisor of an affine zero or pole of \(y_l\) is therefore
a component of a level of \(r\). For example take the
residue of \(d\log y_l\wedge dr=0\) along that divisor;
the differential of the restricted \(r\) must be zero.
The same conclusion at infinity used in §3 follows by
taking leading binary forms in \(d y_l\wedge dr=0\),
allowing a rational homogeneous leading form for \(y_l\).
If \(C\) denotes that leading form and \(a\) its degree,
Euler contraction gives \(b r_b\,dC=a C\,dr_b\). Thus
\(C^b/r_b^a\) is constant, and no extra points away
from the roots of \(r_b\) enter the order argument of §3.
The line argument in §4 is unchanged since all exceptional
affine divisors still come from levels. Finally, the outside
factor with \(c_l\ne0\) used in §5 still exists by spanning,
and it has full pole order because the corresponding
\(c_l r+b_l(Y)\) is nonconstant in the binary variables.
All other factors are regular wherever one \(g_i\ne0\),
which suffices for that argument.

## 7. A quadratic component in four effective variables

Take the gradient hypotheses of §§5–6 with \(\dim E=4\),
\(d=3\). We now allow the infinity component to be a
quadric \(D=0\) instead of a hyperplane. The top contrasts
of the triple have the form
\[
                  D_{v_i}F=D\,L_i,\qquad D=X^t QX ,
\]
with \(Q\) real symmetric of rank at least three and
\(L_i\) real linear forms. Here use real harmonic coordinates
as in §5, transforming the derivative directions with them.
The reality argument there applies to a complex quadratic
prime too. The \(v_i\) span a plane by §5, and two of the
\(L_i\) are independent since \(F\) has no inactive direction.

Harmonicity gives \(Q L_i=-(\operatorname{tr}Q)L_i/2\),
identifying forms by the Euclidean metric. The common
eigenvalue cannot be zero since the nullity is at most
one. Commuting derivatives shows
\[
           (D_{v_i}D)L_j-(D_{v_j}D)L_i=c_{ij}D .
\]
Restricting to \(L_1=L_2=0\) forces \(c_{ij}=0\):
the quadratic is not identically zero on the orthogonal
complement of this two-dimensional eigenspace by its rank.
It follows that \(D_{v_i}D=c L_i\) for all \(i\) with
a common nonzero \(c\). Thus \(F-D^2/(2c)\) is independent
of \(U=\langle v_1,v_2,v_3\rangle\). The restriction of
\(D\) to \(U\) is definite: each \(v_i\) is a common
nonzero multiple of \(L_i\) plus a kernel vector of \(Q\).
Take \(Y\) in the \(Q\)-orthogonal complement of \(U\).

The argument of §1 applies with the local coordinate \(u=D\)
at a smooth point and \(g_i=L_i\) on the quadric. In particular
\(B\) and all outside \(y_l\) are regular at every smooth point
where one \(L_i\ne0\). The implicit coefficients can be taken
in any local chart there, since a top contrast has nonzero
normal derivative. Equivalently choose a transverse linear
coordinate to solve the implicit equation and divide the
resulting \(g_i\) by the common nonzero derivative of \(D\).
Every outside factor of full pole order depends on \(Y\)
alone, by the formula for \(F\) on \(D=0\). At least one
such factor exists: otherwise all first derivatives of \(F\)
vanish on \(D=0\) by the injective output map, so \(D^2\)
divides \(F\), impossible by harmonic squarefreeness.
Here \(F\) itself is harmonic since all its first derivatives
are and its degree is four.

Now set \(Y=0\) and take a nonzero complex isotropic point
of the binary definite form \(D|_U\). The point is smooth on
the quadric and all \(L_i\) are nonzero there, since their
restrictions to \(U\) are nonzero real linear forms. But a
full outside factor vanishes at the point by homogeneity.
This contradicts (2) after clearing denominators, since
\(B\) and all other outside factors are regular there.

Thus in four effective variables with a cubic gradient in
this setting, the strict degree bound on an infinity component
from the [infinity test](A_STRICT_CONTACT_INFINITY.md) and
§§5–7 exclude a maximal set of exactly three letters. If
every contrast is given by the same injective transformation
of the polynomial gradient up to constants and the top
potential has no inactive direction, two letters in the maximal
set automatically have a full-degree difference: a zero
direction would give a constant, impossible for a difference
of positive order between distinct letter functions. The
infinity test excludes a set of two outermost orders with
a full-degree difference. Hence **at least four letters of
maximal order** are necessary in this regime. This is not
yet a contradiction for arbitrary rank.

## 8. The quadric exclusion holds for larger maximal sets too

In the full-gradient regime of §7 let \(J\) now have arbitrary
size at least three. Every pair in \(J\) still has a full-degree
difference. There is a replacement for the rational power
test that does not require the triple formula for \(B\).

**Pole test.** At a smooth point of the affine cone of the
infinity component, suppose all the first normal coefficients
\(f_i-f_j\), \(i,j\in J,\ i\ne j\), are nonzero. Then no
outside leading coefficient can vanish at that point.

Indeed use a transverse parameter as in §1 and truncate the
implicit solution at orders strictly below \(N=d+\rho\).
All its coefficients are regular at the point since a normal
difference is a unit. In particular all outside leading
coefficients \(y_l\) are regular there. There are regular
functions \(b_i\) at the point such that in an algebraic
extension of its ambient function field
\[
 w_i=T_0+f_i\,\xi+b_i,\qquad
 \sum_{i\in J}\frac{a_i}{w_i}=0,\qquad
 \sum_{i\in J}\frac{a_i f_i}{w_i}=0 .
\]
Here \(\xi\) is the unknown order-\(N\) coefficient of the
normal coordinate. The common unknown \(T_0\) exists by
subtracting pairs, with \(b_i\) obtained by substituting
the truncated series. Use any discrete valuation centered
at the point, extended to these algebraic coefficients.
For instance take lowest degree in regular local coordinates
and then extend the valuation. If \(T_0\) or \(\xi\) has a
pole, let their minimum order be \(p<0\) and divide the
equations for \(w_i\) by a term of order \(p\). Since all
the \(f_i\) have distinct residues, at most one leading
coefficient can cancel. A single cancellation would force
a unique lowest order in the reciprocal sum, impossible.
With no cancellation, taking the two reciprocal equations
in residue and combining them with the leading coefficients
of \(T_0,\xi\) would give \(\sum_{i\in J} a_i=0\), again
impossible. Hence every \(w_i\) is integral at the valuation.
The product of their powers and the outside powers is a
nonzero constant, so no outside \(y_l\) can vanish.

Let \(U\) be spanned by the directions of all tied differences.
Its dimension is at least two. Otherwise every such difference
is proportional to one polynomial after removing constants,
which are determined by the common zero limit. Then the
\(w_i\) are affine in the corresponding coefficients, and
so are the \(f_i\) with nonzero linear part. The same
combination of the reciprocal equations is impossible.
Thus the eigenspace argument of §7 applies to \(D\) quadratic,
using a basis of two or three directions of \(U\).
The whole eigenspace need not be two-dimensional there:
for any independent pair the quadratic remains nonzero
on the common kernel of their two linear factors by its
rank. Consequently \(D_{v}D=cL_v\) holds with the same
\(c\ne0\) on \(U\), by comparison with a fixed independent
pair. Again \(D|_U\) is definite and \(F-D^2/(2c)\) does
not depend on \(U\). At \(Y=0\) a nonzero complex isotropic
point of \(D|_U\) can be chosen avoiding every real nonzero
linear factor of a tied difference. For dimension two both
isotropic lines work; for three the irreducible cone is not
covered by finitely many hyperplanes. A full outside factor
vanishes there, contrary to the pole test. This rules out
**all quadratic infinity components** under these hypotheses.

There is also a restriction for a linear component in four
variables when \(\dim U=3\). Some two normal coefficients
of tied differences must be nonproportional by harmonic
squarefreeness and full effective dimension, as in §5.
Therefore \(U=D\) by the mixed derivative argument. The
quartic \(F\) vanishes on \(D\), and all full outside
coefficients are multiples of the cubic
\(r=\partial_u F|_D\). Every irreducible component of \(r=0\)
is contained in the zero locus of some nonzero directional
derivative of \(r\) by the pole test. A factor of degree
at least two could occur only once. For it to divide a
directional derivative it must be independent of that
direction, and hence a homogeneous binary form. This
contradicts irreducibility over the algebraic closure.
Thus \(r\) splits into linear factors. They are independent:
take \(u\) to be a real unit normal coordinate. Harmonicity
and \(F|_D=0\) give
\[
                F=u r-\frac{u^3}{6}\Delta_D r .
\]
Any inactive direction of \(r\) would then be inactive for
\(F\) itself. The unresolved cubic-gradient cases therefore
require linear infinity components with at least four maximal
letters, and in rank three of the tying contrasts this
additional splitting of the normal derivative.

## Reproducible algebra checks

The [exact checker](tools/check_a_strict_parity_infinity.py)
can be run as `python tools/check_a_strict_parity_infinity.py` from
this directory. It checks the cancellation of the unknown
normal coefficient in (2), the unit-fraction signatures on
integer triples through 48, the projective multiplier at
simple and multiple roots, the harmonic rank-four quadric
and its isotropic test point, and the harmonic extension
from a linear component. These are finite checks. The
arguments with arbitrary ramification and arbitrary
weights use the proofs above.
