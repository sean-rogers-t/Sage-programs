# Prime factors in an angular polynomial critical value

## The obstruction

This project deduction concerns anisotropic limits of the type A
problem. It gives a necessary condition at the scalar critical-value
stage. An application must separately show that the actual lift
produces the indicated setup.

Let \(X\) denote real Euclidean variables and \(P_i\) nonzero
real harmonic polynomials in \(X\), at least one nonconstant.
The intended examples are
\[
             P_i(X)=Y_i+\ell_i\cdot\nabla H(X)
\]
where \(H\) is harmonic or has constant Laplacian. Fix positive
rationals \(b_i\). Let \(Q(X,t)\) be a real polynomial of positive
degree \(m\) in \(t\) whose coefficient of \(t^m\) is harmonic in
\(X\). In particular this holds when \(Q\) is harmonic in \(X\) for
each \(t\). Suppose on an open set that
\[
                   c\prod_i |P_i(X)|^{-b_i},\quad c\ne0,         \tag{1}
\]
is a stationary value of \(Q(X,-)\). Stationary arguments may be
complex. Let \(D\) run over the distinct nonconstant irreducible
factors of the product, taken over \(\mathbb C\), and put
\(b(D)=\sum_{i:D\mid P_i} b_i\).

**Theorem.** There is one integer \(N\) with \(1\le N<m\) such that
\[
               b(D)=(m-N)/N\qquad\text{for every }D.            \tag{2}
\]
All \(D\)'s divide the top coefficient of \(Q\). Their product is
exactly the top coefficient of a primitive irreducible stationary
polynomial \(R(X,t)\) of degree \(N\) in \(t\), up to a constant.
Thus pairwise coprime moving coordinates must have identical
exponents. More generally the incidence sets
\(\{i:D\mid P_i\}\) form an antichain after duplicates are removed.

The squarefreeness used here holds for any nonzero real harmonic
polynomial over \(\mathbb C\), by the [harmonic argument](A_STRICT_HARMONIC_CONE.md).
Indeed a repeated factor gives a repeated factor on the leading
homogeneous polynomial. A real square or the product of a nonreal
factor and its conjugate would give a nonconstant nonnegative real
homogeneous factor. The inner product of the leading harmonic form
with the complementary factor on the sphere would then be positive,
contradicting orthogonality to lower degrees. In one variable a
harmonic polynomial is affine.

## Proof by the valuation of the stationary polynomial

Write \(Q=\sum_{j=0}^m Q_j t^j\). Fix an even common denominator
\(A\) for the \(b_i\), with every \(A b_i\) even. The polynomials
\[
             Q_t,\qquad Q^A\prod_i P_i^{A b_i}-c^A
\]
have a common irreducible factor of positive \(t\)-degree over
\(\mathbb C(X)\), by the resultant identity on the open set. Choose
one and take its primitive polynomial representative \(R\). Put
\(N=\deg_t R\). By Gauss's lemma it divides \(Q_t\) in the
polynomial ring, so \(R_N\) divides the squarefree polynomial
\(m Q_m\).

At the discrete valuation associated to \(D\), every root of
\(R\) must have strictly negative valuation. Otherwise the value
of \(Q\) there is integral, contradicting its valuation
\(-b(D)\). Consequently \(D\mid R_N\), to exact order one.
The constant coefficient \(R_0\) is a unit at \(D\), because
its valuation is one plus the strictly negative sum of root
valuations. All remaining coefficients are divisible by \(D\),
as is seen by using the reciprocal polynomial with unit leading
coefficient. Thus every root \(t_*\) has valuation \(-1/N\)
by balancing the extreme terms of the reciprocal polynomial.

Evaluate \(Q_t\) at \(t_*\). The top term has valuation
\(1-(m-1)/N\). Any lower coefficient divisible by \(D\) gives a
strictly larger valuation. Among unit coefficients the term of
largest index \(j\ge1\) is uniquely lowest. Thus there must be
such an index and it must equal \(m-N\). In \(Q\) itself the
two extreme contributing terms do not cancel. Indeed the initial
derivative relation is
\[
                m Q_m t_*^m + j Q_j t_*^j=0
\]
at that degree, and \(j\ne m\). This gives the value valuation
\(-(m-N)/N\), proving (2).

Conversely suppose some prime divides \(R_N\). It occurs to order
one there. By primitivity at least one root tends to infinity at
this prime, as otherwise every coefficient would be divisible.
For this root write its valuation as \(-u<0\). Again the top
coefficient \(Q_m\) vanishes simply. The same derivative balance
requires a largest unit index \(j\ge1\) below \(m\), and gives
\(u=1/(m-j)\) and value valuation \(-j/(m-j)<0\). Therefore
this prime divides some \(P_i\). This proves the top-coefficient
assertion. The antichain claim follows from strict positivity
of the \(b_i\).

## Laurent variant

If \(Q=\sum_{j=-l}^{m}Q_j t^j\), \(l,m>0\), and both end coefficients
are nonzero harmonic polynomials, allow only stationary
arguments \(t\ne0\). Take the primitive irreducible factor \(R\)
as before after clearing powers of \(t\). It has degree \(N\).
Every root has nonzero valuation at each \(D\). If \(p>0\) roots
have poles and \(q=N-p\) roots tend to zero, squarefreeness of
both ends forces the pole valuations to be \(-1/p\) and the zero
valuations \(1/q\) when the respective set is nonempty.

Indeed one first obtains the total pole order one from the
coefficient of index \(q\) in \(R\). The product of the \(p\)
pole roots is the unique smallest-valuation summand of its
elementary symmetric polynomial. The total pole order is
positive, integral and at most one. Now use the analogous
statement for the reciprocal polynomial. For the individual
orders, the monic factor for all the poles has coefficients in
the completed fraction field by invariance under Galois.
Its constant term has valuation \(-1\) and all other coefficients
have valuation at least zero by integrality of their orders.
Its reciprocal has Eisenstein orders. The same argument applies
to the zero roots.

The derivative balance now gives \(b(D)=(m-p)/p\) if \(p>0\)
and \(b(D)=(l-q)/q\) if \(q>0\). Hence the only possible values
are
\[
               (m-N)/N,\qquad(l-N)/N,\qquad(m+l-N)/N,
\]
and the mixed alternative requires \(p/q=m/l\).

## Why common factors matter

For \(P=(y,x)\), \(Q=2t-t^2xy\), the stationary value \(1/(xy)\)
on the positive orthant is genuine. There is also a common-factor
example with \(P=\nabla(xyz)=(yz,xz,xy)\). At \(b_i=1/2\) on the
positive octant, (1) is \(1/(xyz)\), realized by
\(Q=2t-t^2 xyz\). All these polynomials are harmonic in the
spatial variables. Translation of the spatial coordinates
makes the center a positive point with nonsingular gradient
Jacobian. The factor sums in the second example are one even
though each individual exponent is only one half. Additional
geometric data are therefore needed for a blanket exclusion.

## A countermodel with strictly concave type A masses

Neither ambient strict dominance nor distinct mass parameters
eliminate common factors at the level of the polynomial conditions.
Here is an explicit family illustrating the remaining issue. It
does **not** construct an actual additional Springer inverse.

Use \(A_{13}\) with end cuts \(1,13\) and masses
\[
 (a_1,\ldots,a_{13})
 =(49,84,116,145,169,188,200,187,167,142,115,85,51).
\]
With endpoint values \(a_0=a_{14}=0\), the successive differences are
\[
    (49,35,32,29,24,19,12,-13,-20,-25,-27,-30,-34,-51).
\]
They are strictly decreasing, so \(\sum a_i\alpha_i\) is an
integral strictly dominant weight. The masses are pairwise
distinct. Take \(b_i=a_i/100\) for the interior letters.
The three disjoint sets
\[
        S=\{2,3\},\qquad T=\{7\},\qquad U=\{11,12\}
\]
are separated by unused nodes and have the same mass sum 200.

For arbitrary positive \(Y_i\), put
\[
  V_S=\sum_{i\in S}Y_i\alpha_i,\quad
  d_S=\|V_S\|,\quad e_S=V_S/d_S,\quad X_S=(X,e_S),
\]
and use the same notation for \(T,U\). The unit vectors are
orthogonal with disjoint supports in the full 14-coordinate
model. They are killed by the endpoint normal and by every
growth vector constant on the middle positions. Let \(\ell_i\)
be the simple-coordinate functional on the middle root span
so that \(\ell_i(\alpha_j)=\delta_{ij}\) there. Any extension
to the ambient space gives the same formulas.

Choose positive \(c_S,c_T,c_U\) by
\(c_T c_U=d_S\) and the cyclic equations. Let
\[
   H_0=\prod_{B\in\{S,T,U\}}(X_B+c_B),\quad
   H=H_0-H_0(0)-DH_0(0)X,\quad
   \Sigma=H_0/H_0(0).
\]
The Hessian of \(H\) on the three-dimensional active space at
zero is invertible, with determinant \(2c_S c_T c_U\).
For \(i\in S\),
\[
     P_i=Y_i+\ell_i(\nabla H)
          =Y_i(1+X_T/c_T)(1+X_U/c_U).
\]
The other groups give the cyclic formulas. Unused coordinates
are constant. Hence on a neighborhood of zero
\[
 \prod_i(P_i/Y_i)^{-b_i}=\Sigma^{-4},\qquad
 Q(X,t)=t^4(5-4t\Sigma),\qquad
 Q_t(X,1/\Sigma)=0,\qquad Q(X,1/\Sigma)=\Sigma^{-4}.
\]
The stationary point is simple in each scalar fiber. All the
spatial polynomials here are harmonic. In fact extending them
to 14 coordinates by orthogonal projection gives polynomials
multilinear in the individual ambient coordinates. All power-sum
differential operators of degree at least two kill each of them.
They are also invariant under common translation. Thus adding
all invariant constant-coefficient differential equations to
the scalar harmonic tests does not rule out this shape.

The construction uses the freedom to vary the spatial directions
with \(Y\). It leaves open the integrability conditions on those
directions coming from slower terms of a common Laurent inverse.
