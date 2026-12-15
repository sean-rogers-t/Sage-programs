# A harmonic polynomial obstruction on an open cone

This is a project deduction for the [strict type A problem](A_STRICT_SESSION.md).
It concerns possible additional critical lifts at infinity. Applications
must check the scale and direction hypotheses.

## An obstruction to scalar critical values

Let \(U\) be a full-dimensional open convex polyhedral cone in \(L\)
whose closure contains no line. Let \(h\) be real analytic on \(U\)
and homogeneous of degree \(0<\sigma<1\) under positive scaling.
Suppose that \(|h|\) tends to infinity from inside at every finite
nonzero boundary point. Take a map \(P:\mathbb R^l\to L\) with
harmonic polynomial components, degree \(d>0\), \(P(0)\in U\).
Suppose \(P\) has no real hypersurface of zeros and the top
homogeneous map \(P_d\) has image contained in **none** of the
linear hyperplanes supporting facets of \(U\).

Let \(Q(X,t)\) be a real harmonic polynomial in all variables,
of degree \(m\ge2\) in its last variable, with leading coefficient
\(D(X)\).

**Theorem.** On no open neighborhood of zero is \(h(P(X))\)
a critical value of the polynomial \(t\mapsto Q(X,t)\) for generic
\(X\). Even complex stationary arguments are forbidden.

For a nonconstant harmonic gradient a common real hypersurface of
zeros is impossible. The potential would have constant Cauchy data
and zero normal derivative, hence be constant by Taylor expansion
across a smooth noncharacteristic patch. This applies also after
constant translation of the gradient.

### A nodal domain at infinity

An identity of critical values extends as a resultant identity on
the full component \(\Omega\) of \(P^{-1}U\) containing zero. At
a boundary point with \(P\ne0\), divergence forces \(D=0\),
since otherwise the derivative roots and their values stay bounded.
Every component \(V\) of \(\{D\ne0\}\) meeting \(\Omega\)
lies inside \(\Omega\). Paths in \(V\) can avoid the algebraic
set \(P=0\) of real codimension at least two by general position,
so its complement there lies in \(\Omega\). A zero in \(V\) is
impossible by the minimum principle for a strictly positive linear
functional on the cone composed with \(P\).

Write \(e=\deg D\). Then \(D\) is harmonic by taking the leading
coefficient in \(t\). Some open cone of directions at infinity in
\(V\) has \(D_e\ne0\). Indeed \(|D|\) on \(V\), extended by zero,
is subharmonic by comparison in balls. Its maximum \(M(R)\)
on the radius \(R\) ball is bounded by a constant times
\(R^{-l}|V\cap B(2R)|M(2R)\) by the ball mean inequality.
The ratio \(M(2R)/M(R)\) is bounded along an unbounded sequence
since otherwise iteration contradicts polynomial growth. Thus the
rescaled sets have positive volume fraction along this sequence.
Take a limiting direction off the measure-zero zero set of \(D_e\).
A small open spherical neighborhood and all sufficiently large radii
give points in \(V\) by connectedness and uniform leading-term
dominance. The same is true on the entire connected sign component
of \(D_e\) on the sphere, point by point, by joining directions
inside that component.

On this spherical domain \(P_d\) lies in the closed cone by scaling.
A strictly positive functional thereon therefore gives a nonnegative,
nonzero spherical harmonic \(f\) of degree \(d\). It is strictly
positive inside by the minimum principle on the Euclidean cone.
We have \(e\ge d\). Indeed for \(l\ge2\) the spherical eigenvalue
identity and compactly supported integration by parts give
\[
  \int(|\nabla u|^2-d(d+l-2)u^2)
                       =\int f^2|\nabla(u/f)|^2.
\]
Approximate \(|D_e|\) on this domain by \((|D_e|-\delta)_+\)
extended by zero. These compactly supported Lipschitz tests converge
in first-order Sobolev norm by dominated convergence. Their limiting
Rayleigh quotient is \(e(e+l-2)\), by testing the eigenvalue
identity of the appropriately signed \(D_e\) with the same
truncations. This proves the inequality. Equality forces \(D_e\)
proportional to \(f\) on each interior ball. Varying the functional
forces the image of \(P_d\) to span one line. For \(l=1\),
\(P,D\) are affine. Constant \(D\) would place an entire affine
line in a pointed cone, so \(e=d=1\).

### Critical roots on a general ray

For a general unit direction \(X\) in the spherical domain the
hyperplane hypothesis gives \(P_d(X)\in U\). Thus
\[
                         h(P(RX))=O(R^{\sigma d}).
\]
The resultant identity gives stationary arguments \(t(R)\)
with this value. Take a subsequence among the finitely many
Puiseux germs of roots of \(Q_t(RX,t)\).

A nonzero real homogeneous harmonic polynomial is squarefree even
over \(\mathbb C\). Indeed a repeated complex factor would give
a nonconstant nonnegative homogeneous real factor using conjugation
or a real square. Integrating against the remaining factor on the
sphere contradicts orthogonality to all polynomials of smaller
degree. This orthogonality follows by integrating the spherical
Laplacian against homogeneous polynomials and inducting on their
degree, since the Euclidean Laplacian lowers degree by two. Taking
leading forms gives squarefreeness also in the nonhomogeneous case.

Let \(M\) be the total degree of \(Q\), so \(M\ge e+m>d\).
If \(t(R)=O(R)\), divide \(Q\) by \(R^M\) and \(Q_t\) by
\(R^{M-1}\). This gives a common root in the last variable of
\(Q_M(X,-)\) and its derivative, impossible for general \(X\)
by squarefreeness, including the case of a nonzero constant in
the last variable. If \(t(R)\sim cR^\beta\) with \(\beta>1\)
and \(c\ne0\), use weights \(1,\beta\) and top form \(Q_*\)
instead. The top weight is at least \(e+\beta m\). The weighted
top polynomial is harmonic in \(X\) because two derivatives in
the last variable drop strictly more weight. Thus \(Q_*(X,1)\)
is nonzero and squarefree. Any repeated factor involving the last
variable, other than a power of that variable itself, would survive
at \(t=1\). Indeed the factors of a weighted homogeneous polynomial
are weighted homogeneous, and the exponent of \(t\) in each monomial
is determined by its \(X\)-degree. Hence the common nonzero root
is again impossible for general \(X\). Only finitely many weighted
faces are involved. Generality on the unit sphere suffices by
weighted scaling.

### Variants

* In place of harmonicity of \(Q\), it suffices that \(\Delta Q\)
  be independent of \(t\), of degree at most \(d\), and the top
  map of \(P\) span at least two dimensions. The preceding argument
  gives \(e>d\), so \(M>d+2\) and the same leading forms are
  harmonic in the required variables.
* The proof uses only a growth bound strictly below \(e+m\) along
  a general ray of the sign component. If \(P_d\) lies identically
  in a facet wall the simple homogeneity estimate need not apply.
  Nor does the theorem apply to a degree-zero polynomial in the
  eliminated variable solely on the basis of a repeated pullback.

## Reciprocal version, without any direction test

For the open positive orthant take
\[
              h(y)=c\prod_{i=1}^k y_i^{-b_i},\qquad b_i>0,\quad c\ne0 .
\]
Here **any nonconstant real polynomial map** \(P\) with \(P(0)>0\)
works. No harmonicity of \(P\), zero-set condition, growth or leading
hyperplane test is required. Take \(Q\) with \(\Delta Q\) constant.
The same impossibility holds. If \(m=1\) the stationary condition
is already impossible. For \(m=0\) an actual identity
\(Q(X)=h(P(X))\) on an open set is impossible too.

In fact \(h\) now diverges even at the origin. Thus the entire
boundary of \(\Omega\) has \(D=0\), and a nodal domain gives
an open cone of directions in \(\Omega\) exactly as above. Along
each general ray all the \(P_i\) are eventually positive polynomials
at least one of which grows, so \(h(P)\to0\). If \(M\ge3\)
the squarefree leading form argument applies unchanged. If \(M=2\)
and \(m=2\), the only stationary value is polynomial, impossible
by the same limit. If \(Q\) is independent of \(t\), use the identity
directly, so \(\Omega\) has no boundary and again the ray argument
applies.

A useful application is to a nonunit square in the local pullback
\(Q(X,t)-h(P(X))\), when \(Q\) actually varies in \(t\). If at
\(X=0\) it still varies in \(t\), preparing in \(t\) gives a repeated
root for generic \(X\), hence the forbidden identity. More generally
the same applies whenever a repeated component projects dominantly
to the \(X\) variables. Vertical components require a separate check.
For example take \(P=(y,x)\), \(Q=2-xy\), \(h=1/(xy)\).
All polynomials are harmonic and \(P\) itself is a gradient. The
pullback is \(-(xy-1)^2/(xy)\). Inferring a stationary-value identity
from arbitrary double contact with an unused variable would therefore
be wrong.
