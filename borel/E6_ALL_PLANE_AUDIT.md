# A differential rank test on a general E6 plane

## 1. Result and relation to the endpoint

Work over algebraically closed constants of characteristic zero.
Use the notation of [the plane proof](E6_ALL_PLANE.md), §§1–3.
For a general linear map from a three-dimensional space to the
E6 Lie algebra, write the determinant of the 27 up to scalar as
\[
                     P=v^3+u^2 A v+u^3 B
\]
in ternary forms of degrees \(9,5,8,12\) for \(v,u,A,B\).
The following special representation is impossible:
\[
     B=T^3+AT+R^3\pmod{(u,v)},\qquad
                        \deg T=\deg R=4 .                       \tag{1}
\]
This gives an independent obstruction for the case where
the low-degree factor and the cubic-root candidate vanish at
all 45 triple points. It uses one finite rank computation and
does not assume the determinant itself is a general degree-27
form. Indeed the space of degree-27 ternary forms has dimension
406, exceeding even the 234 coefficients of the Lie triple.

Here \(P=s^3+fg\) and \(f\) is the irreducible factor chosen
in §3 of the plane proof, of degree nine or at most four.
If \(s,f\) vanish at every point of the reduced intersection
\(Z=(u,v)\), the factor \(f\) has degree nine by its
complete-intersection ideal. It is not divisible by \(u\).
After scaling, write \(f=v+uT,\ s=\alpha v+uU\).
Reducing the equality modulo \(f\), cancel \(u^3\) since
\((f)\) is prime. This gives (1) with \(R=U-\alpha T\).

I also checked the residual step of the plane argument.
Locally at a point of \(W=(f,s^2,g)\), a smooth one of \(f,g\)
cuts a curve on which some partial of the determinant has
order two. Otherwise the two partials of the squarefree
binary cubic initial form would have a common projective zero.
Thus \(W\) has length at most two there. In the residual
sequence with the smooth quintic, the residual of a double
point has length at most one even if the tangent scheme is
contained in the quintic. The intersection with the quintic
has length at most \(5\deg f\). For support of size at most
38, the uniform-position calculation gives surjectivity on
the residual in degree nine, and curve duality on the quintic
gives the complementary vanishing in degree 14. For the
linkage check the relevant socle shift is
\(\deg f+18-3-(\deg f+1)=14\). For larger support both \(s\)
and \(f\) vanish at every point of \(Z\) by uniform position,
which is precisely the case covered by (1).

## 2. The coefficient map

Let \(H_d\) be the space of ternary forms of degree \(d\).
Write \(M_j=\mathrm{tr}((d\rho_{27})^j)\) for the trace
polynomial on the Lie algebra. We use the
[determinant coordinates](E6_DETERMINANT_COORDINATES.md),
with their choice of initial generators the six moments
in degrees \(2,5,6,8,9,12\). In particular for a nonzero
constant \(c_0\) the determinant is
\[
 c_0\left(M_9^3+M_5 F_4 M_9^2+M_5^2 F_8 M_9+M_5^3 F_{12}\right).
\]
The \(F_j\) are polynomials of weighted degree \(j\) in
the other five generators. This follows from membership in
\((M_5,M_9)^3\) and weighted degree 27, with the pure
\(M_9^3\) coefficient nonzero by irreducibility.

Here is an independent check of these inputs, using the
classical basic degrees of E6 and the Chevalley restriction
theorem. The checker verifies a nonzero Jacobian of the six
moments at the Cartan point with simple-coroot coordinates
\((1,2,4,8,16,32)\) by reduction modulo 1009. They therefore
generate the invariant ring by their degrees. It finds three
weights summing to zero and checks by integral minors that
their span has rank two, contains no root, and contains no
other weight. On their common kernel the remaining 24 weights
occur in opposite pairs, also checked by these minors. Thus
\(M_5,M_9\) both vanish there, and this four-dimensional flat
maps onto the corresponding coordinate intersection by
finiteness. At the general point the quotient is étale since
the flat lies on no root wall. The triple vanishing order of
the determinant there gives the asserted ideal membership in
the polynomial invariant ring. Its irreducibility in this
ring follows from transitivity on its distinct linear factors
on the Cartan. In particular the coefficient of \(M_9^3\)
cannot vanish, since otherwise \(M_5\) would divide it.

Put
\[
 t=-F_4/3,\quad u=M_5,\quad v=M_9-tM_5,\quad
 A=F_8-3t^2,\quad B=F_{12}+tF_8-2t^3 .
\]
This is the depressed cubic above. In particular
\((u,v)=(M_5,M_9)\).

For each linear map \(\phi\) restrict these forms to the
plane by substitution. Allow four more independent inputs
\(a\in H_4,\ d\in H_3,\ e\in H_7,\ j\in H_3\). The map
\[
  (\phi,a,d,e,j)\longmapsto
   \left(M_5,\ M_9+aM_5,\ A+dM_5,\ B+eM_5+jM_9\right)
                 \in H_5\times H_9\times H_8\times H_{12}       \tag{2}
\]
is dominant, by the full rank in §3 below. Its target has
dimension \(21+55+45+91=212\). These changes preserve both
the ideal and (1). For a tuple \((p,q,r,w)\) in the target
satisfying (1), one can write
\[
               w=T^3+rT+R^3+pE+qJ,
               \qquad E\in H_7,\ J\in H_3 .
\]
The inputs \(p,q,r,T,R,E,J\) have total dimension
\(21+55+45+15+15+36+10=197\). Thus even the closure of
this exceptional locus is proper. If (1) held for a dense
set of \(\phi\), its persistence under the four extra inputs
would contradict (2).

## 3. Exact finite check

Run the [checker](tools/check_e6_all_plane.py) with Python
and NumPy in the borel directory. It imports the root datum
from [the marking check](tools/check_e6_all_lie_review.py).

~~~sh
python -B tools/check_e6_all_plane.py
~~~

The output is

~~~text
prime 1009 rank 212 additional rank 71 projection rank 141
~~~

Here is the verification protocol.

* The 27 weights are Dynkin labels. Put the raising entry
  equal to one on each edge with starting label \(-1\),
  take the transpose for lowering, and use the diagonal
  labels for the coroots. The code checks the commutators
  and Serre relations. The remaining ones follow by transpose
  or diagonality. The module is the minuscule module since
  the weight lines are distinct and the root edges connect
  them. Commutators give one nonzero vector in every positive
  root space, and the transposes supply the opposite spaces.
  The resulting 78 matrices have full rank modulo 1009.
* The polynomial identity of §2 is already known over
  \(\mathbb Q\). Evaluation on diagonal Cartan elements
  gives a linear system for its coefficients before dividing
  by \(c_0\). The checker uses the full list of monomials in
  each \(F_j\). In particular \(M_5^2 M_2\) is allowed in
  \(F_{12}\). A full-column-rank reduction and nonzero leading
  coefficient verify that the rational coefficients can be
  reduced modulo this prime and recover their actual reductions
  by Cramer's rule. The coefficients on \(M_8\) in \(F_8\)
  and \(M_{12}\) in \(F_{12}\) are nonzero after reduction,
  so \(A,B\) really replace these generators by a triangular
  change. The finite sample serves to solve the
  system, with no inference of polynomial identity from random
  evaluations.
* Set the last four inputs of (2) to zero and use the
  fixed-seed triple of linear combinations of the 78 matrices.
  At a point \((1,x,y)\) on the plane, differentiation of
  \(M_j\) at the matrix \(M\) in direction \(Q\) gives
  \(j\,\mathrm{tr}(M^{j-1}Q)\). The checker propagates the
  values and all 78 partial derivatives by the product rule.
  The three blocks for the coefficients of \(\phi\) are
  multiplied by \(1,x,y\), respectively. The extra columns
  use the four indicated monomial bases multiplied by the
  corresponding moment. Evaluate the four outputs at the
  91 integer pairs \(x,y\ge0,\ x+y\le12\), then row-reduce
  modulo the prime. Evaluation cannot increase rank. The
  computed rank 212 therefore certifies full differential
  rank over \(\mathbb Q\) already at the integer lift of
  this triple. The additional columns alone have rank 71.
* Every matrix multiplication involving a power first reduces
  the preceding power modulo the prime. The largest scalar
  and row operations use signed 64-bit integers with ample
  room, and modular powers in the coefficient system use
  Python integers. The fixed seed only selects input data.
  Repeating the calculation with modulus 1013 gave the same
  ranks.

This check establishes (1) as an obstruction to the
[degree-\(18m\) cubic pencil criterion](E6_ALL_LIE_REVIEW.md),
§5, in the indicated case. The lower-support branch of the
argument still requires the plane proof.
