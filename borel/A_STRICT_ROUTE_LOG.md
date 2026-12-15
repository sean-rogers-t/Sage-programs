# Projection of logarithmic forms on a moving critical hypersurface

This is a project deduction in the setup of the
[primary angular comparison](A_STRICT_ALTERNATE.md) and the
[joint velocity comparison](A_STRICT_ALTERNATE_RADIAL.md).
It strengthens their degree tests by using all coordinates
of the normalized conormal at once. All varieties and fields
in the proof have characteristic zero.

## Result

Write \(m=k+1\) for the number of effective polynomial variables,
\(j>0\) for the relative angular rank and \(d=\deg P\) for the
degree of the polynomial map. In the first comparison \(j=k\).
In the second \(j=k\) or \(j=k-1\).

* If \(j=k\), then \(d\ge m+1\).
* If \(j=k-1\), then \(d\ge m\). At equality, the degree-\(m\)
  part depends on at most \(m-1\) variables provided that part
  is harmonic.

This excludes the [fast cycle range](A_STRICT_CYCLES.md) with
nonzero radial pairing and \(c>1+2p\), by the
[effective dimension estimate](A_STRICT_PARITY_CYCLES.md).
A degree estimate in other ranges needs separate verification.
We make no conclusion about zero angular rank here.

## A scalar projection lemma

Let \(S(x,t)\in L[x_1,\ldots,x_{h-1},t]\) be an irreducible
polynomial of total degree \(\delta\) over an algebraically
closed field \(L\). Use general linear coordinates and scale
to make \(S\) monic of degree \(\delta\) in \(t\). Write
\(D\) for its affine hypersurface and \(dx\) for the wedge
of the \(h-1\) coordinate differentials. Let \(\omega\) be
a rational relative top form on \(D\). Suppose it is regular
at every divisorial valuation centered in the affine part,
and at each place over the generic hyperplane at infinity of
the projection to the \(x\)-space it has order at least
\(-1-be\), where \(e\) is the ramification index of the place
over that hyperplane, and \(b\) is a nonnegative integer.
Then
\[
           \omega=A(x,t)\frac{dx}{S_t},\qquad
           \deg A\le\delta-h+b,\qquad \deg_t A<\delta.       \tag{1}
\]
This applies to singular hypersurfaces. Orders are taken on
the normalization, or equivalently by a local parameter and
a separating transcendence basis for the residue field.

Indeed write \(A=\sum_{\ell=0}^{\delta-1}A_\ell(x)t^\ell\)
with rational coefficients, initially by the field basis.
For \(0\le i<\delta\) let
\[
                      p_i\,dx=\operatorname{Tr}(t^i\omega).
\]
These traces have no affine divisorial poles. The integral
equation makes \(t\) regular over every affine base place,
and the pullback of a local generator of top forms has order
\(e-1\). Consequently the coefficient relative to this
generator has order greater than \(-1\) in base units, also
after summing over the embeddings. The trace has integral
order. At infinity \(t\) has order at least \(-e\) by the
total degree bound in its monic equation. The same comparison
with a pulled-back local generator gives order at least
\(-1-b-i\) in base units. Since \(dx\) has order \(-h\)
there, each \(p_i\) is a polynomial with
\[
                         \deg p_i\le i+1+b-h .
\]

Over the splitting field, \(\operatorname{Tr}(t^a/S_t)\)
is the coefficient of \(T^{\delta-1}\) in the remainder
of \(T^a\) on division by \(S(x,T)\), by interpolation at
the \(\delta\) roots. It vanishes for \(a<\delta-1\), equals
one at \(a=\delta-1\), and has degree at most \(a-\delta+1\)
in \(x\) for larger \(a\), by monic division. Thus the
equations
\[
             p_i=\sum_\ell A_\ell\operatorname{Tr}(t^{i+\ell}/S_t)
\]
solve successively for \(A_{\delta-1-i}\). Induction gives
polynomial coefficients of degree at most \(i+1+b-h\).
This proves (1).

## The logarithmic vector form

Use \(K=\lambda^\perp,\ \lambda=\sum_i a_i\alpha_i,\ A=\sum_i a_i\)
of the angular comparison, with all \(a_i>0\).
The full target hypersurface \(M\subset K\) has general point
\(Y=dR(v)\), where \(v\in\mathbb P(K)\), \(b_i=\alpha_i(v)\),
and \(R=C\prod b_i^{a_i/A}\) on the selected sheet, with
powers understood by clearing denominators. Recover the
projective normal \([v]\) rationally from \(Y\) and use
\[
        R=v\cdot Y,\qquad N=v/R,\qquad W_i=R/(A b_i).
\]
Write \(\Omega\) for the rational top form (2) of the
[angular comparison](A_STRICT_ALTERNATE.md). Every component
of \(N\Omega\) has at most a logarithmic pole at every
divisorial valuation on a dominating function field. Indeed,
in homogeneous coordinates \(z_1,\ldots,z_{r-1}\) on \(K\),
\[
       N\Omega=
           \frac{v}{\prod_i b_i}
              \sum_\ell(-1)^{\ell-1}z_\ell\,
                    dz_1\wedge\cdots\wedge\widehat{dz_\ell}
                                      \wedge\cdots\wedge dz_{r-1}.
\]
Take a projective chart containing the center of the valuation.
The vanishing hyperplanes \(b_i=0\) are coordinate hyperplanes
in suitable local coordinates, since any \(r-1\) of the \(r\)
forms are independent on \(K\). A wedge of logarithmic
differentials has at worst a simple pole after pullback, as
only one differential of a local uniformizer can contribute.

On the moving critical hypersurface the angular point
\(Y\in M\) is given by polynomial coordinates. At all
divisorial valuations with affine center, each \(W_i\) is a
unit. In fact
\[
          Y=\pi\sum_i a_i W_i\alpha_i,\qquad
                     \prod_i W_i^{a_i}=\text{constant}\ne0 ,
\]
where \(\pi\) is orthogonal projection to \(K\). The first
identity makes every difference \(W_i-W_j\) regular, since
the kernel on tuples is the common-translation direction.
A pole would be simultaneous in all entries, impossible by
the product. The same product excludes zeros. Thus one may
use \(v=N\) as a representative with all \(b_i\) units in
the valuation ring, giving regularity of \(N\Omega\).

Work over the algebraically closed field \(L\) of the angular
comparison, possibly enlarged by parameters for a hyperplane
section. Assume the moving source dominates \(M\) over
\(\mathbb C\) and has differential rank \(j\) there relative
to \(L\). Let \(D_0=\operatorname{trdeg}_{\mathbb C} L\),
and \(q=\dim M\). Wedge \(N\Omega\) with \(D_0-q+j\)
appropriate independent base differentials and factor out a
base volume of degree \(D_0\). This gives \(N\beta\) with a
**nonzero** rational relative \(j\)-form \(\beta\).
Indeed the \(q\) absolute differentials in the nonzero
pullback of \(\Omega\) have relative rank \(j\), so such a
choice exists by linear algebra. For all divisorial valuations
trivial on \(L\), the same logarithmic and affine bounds hold
for \(N\beta\). A separating basis of the base retains
independent differentials in the residue field, so these bounds
follow by completing the basis there before extracting the
relative coefficient.

## Application in full angular rank

In the two cited comparisons the family fills a hypersurface
in \(m=k+1\) variables. Denote its defining prime by \(S\),
of degree \(\delta\), and write \(J\) for the square Jacobian
of \(P\) in the effective variables, generically invertible.
Along that hypersurface a fixed linear transformation \(n\)
of \(N\), with coefficients in \(L\), gives a generically
nonzero left null vector of \(J\). More precisely the
transformation is restriction as a covector to the effective
target variation space. For the joint velocity comparison
the variation space is \(E\), \(J\) is symmetric and one may
take \(n=\operatorname{pr}_E N\). For the angular comparison
the variation space is \(L_0\), and the target map is already
projected modulo \(\lambda\). Nonvanishing follows from strict
curvature in the two comparisons.

For \(j=k\), apply (1) to \(n\beta\) componentwise with
\(h=m,\ b=0\). Its vector numerator \(U\) is nonzero and has
degree at most \(\delta-m\). The identity \(J^t n=0\)
implies that \(S\) divides every component of \(J^t U\).
If \(d\le m\), their degrees are at most
\(\delta-m+d-1<\delta\), so \(J^t U=0\) identically.
Generic invertibility gives a contradiction.

## One radial parameter

For \(j=k-1>0\), the joint comparison places \(\lambda\) in
\(E\). Put \(K_0=E\cap K\), so \(\dim K_0=m-1\). Along \(S\),
the restriction of \(P\) to \(S\) has rank \(k\), and the
projection to \(M\) has rank \(j\). A general affine hyperplane
cut leaves angular rank \(j\). Indeed the lost direction may
be taken transverse to the kernel line of the angular
differential on \(S\) by choosing the hyperplane transverse
to that line. On the incidence of hyperplanes through smooth
points of \(S\), this is an open condition. That incidence is
irreducible and projects dominantly to \(S\) and to hyperplane
space. Taking the generic hyperplane parameters in the base
and a geometric component of its section retaining the generic
point of the incidence gives dominance over \(\mathbb C\)
and the asserted relative rank, exactly as in the joint
comparison. The restriction of the polynomial
\(\det J\) to the entire chosen hyperplane is nonzero, since
a general hyperplane is not one of its components. Of course
\(\det J\) vanishes on the section of \(S\).

Now apply (1) on the chosen section with \(h=m-1,\ b=0\),
using the degree of its defining prime. Keep all \(m\)
components of \(n\) and restrict the entire matrix \(J\) to
the hyperplane as polynomial functions. The argument for full
angular rank then excludes \(d\le m-1\).

### The equality case

Suppose \(d=m\). Return to the full hypersurface \(S\) in
\(E\), with coordinates \(X_1,\ldots,X_m\). We have the
relative \((m-2)\)-form \(n\beta\). Apply (1) to all columns
\[
                         n\beta\wedge dX_\ell
\]
in the same projection, with \(h=m,\ b=1\). Here is the
infinity estimate. At a place over infinity, with local
parameter \(s\), \(s^e X_\ell\) is regular. Thus \(dX_\ell\)
is \(s^{-e}\) times a logarithmic differential. Its wedge
with the logarithmic vector form still has order at least
\(-e-1\), since a second \(ds/s\) contributes zero.

The resulting polynomial matrix \(U\) is nonzero, with
degree at most \(\delta-m+1<\delta\). Along \(S\) it is
a nonzero scalar multiple of \(nR_0^t\), where \(R_0\)
spans the tangent line to the angular fibers inside \(S\).
Indeed the wedge with a coordinate differential reads off
its value on the kernel line of the nonzero \((m-2)\)-form
\(\beta\) on the \((m-1)\)-dimensional tangent space. That
line is exactly the kernel of the angular map, by the
construction of \(\beta\). In particular \(JR_0\) is parallel
to \(\lambda\). Since \(n\in K_0\) and \(Jn=0\) along \(S\),
the degree bounds and symmetry of \(J\) give
\[
    \lambda^t U=0,\qquad JU=S C,\qquad UJ|_{K_0}=S C',
                                                               \tag{2}
\]
where \(C:E\to E\) and \(C':K_0\to E\) are constant linear
maps over \(L\). In particular \(C\ne0\).
Associativity gives the polynomial identity
\[
                            C J|_{K_0}=J C'.                  \tag{3}
\]

At a general point of \(S\), \(\ker J\) is exactly the line
of \(n\) since the restriction of \(P\) to \(S\) has rank
\(m-1\). Substituting \(n\) into (3) there makes \(C'n\)
parallel to \(n\). These lines are dense in \(\mathbb P(K_0)\).
In fact the angular image of the tangent space, identified
with a subspace of \(K_0\), has dimension \(m-2\) and is
annihilated by \(n\). The pairing of the variation of this
normal with the angular differential is nondegenerate on the
quotient by the radial line, by strict curvature of \(M\) on
the real family. Multiplication of the normal by a nonzero
scalar preserves this property. Hence the projective normal
map has full rank \(m-2\) there, proving density. It follows
that \(C'\) is a scalar \(c\) times inclusion.

Thus the images of \(J(X)|_{K_0}\) for all \(X\) are contained
in \(\ker(C-c I)\). They cannot span \(E\), since \(C=cI\)
would be invertible by \(C\ne0\), contradicting the first two
identities in (2) and generic invertibility of \(J\). Hence
there is a nonzero constant vector \(u\) annihilating those
images. The polynomial \(u\cdot P\) depends only on
\(\lambda\cdot X\). If \(P_m\), the degree-\(m\) homogeneous
part, has harmonic components, then \(u\cdot P_m=0\) since
\(\lambda\cdot\lambda\ne0\) and \(m\ge3\). By symmetry of
the Jacobian this gives \(\partial_u P_m=0\), the claimed
loss of one variable.

## Corollary for two angular target coordinates

We exclude two more cases under an explicit harmonicity
hypothesis. Suppose the highest homogeneous part of the
effective gradient has harmonic components in its Euclidean
source space. Then neither of the following can occur.

* \(m=2,\ j=k=1\).
* \(m=3,\ j=k-1=1,\ d=3\).

For the angular comparison the effective gradient here means
the gradient in \(E\) **before** the fixed output projection
to \(L_0\), as in (4) of that comparison. For the joint test
it is the gradient in \(E\). Thus in the first case, after
linear identifications of the effective spaces and a constant
translation, the angular map is a binary gradient followed
by a linear isomorphism onto a two-dimensional variation
space in \(K\).

### The binary argument

Consider a polynomial map \(Q\) from a real plane to an
affine plane in \(K\), allowing real parameters. Suppose its
highest part \(Q_d\), \(d\ge2\), is the image under a linear
isomorphism of the gradient of a nonzero homogeneous harmonic
polynomial \(H\) of degree \(d+1\). A constant real linear
change of source variables is allowed. If the gradient of
such a homogeneous potential has harmonic components,
harmonicity of \(H\) itself follows by commuting derivatives
with the Laplacian and using the degree.

In orthonormal coordinates \(x,y\), put \(z=x+\mathrm i y\).
Then \(H=a z^{d+1}+\bar a\bar z^{d+1}\) for \(a\ne0\), by
applying the Laplacian in these variables. Thus the two
gradient components are independent as polynomials, and
every nonzero real linear combination of them has \(d\)
distinct real zeros on the projective line. Indeed one
obtains a nonzero real part of a multiple of \(z^d\).
The Jacobian determinant of \(Q_d\) is a nonzero multiple
of \((x^2+y^2)^{d-1}\), so it has **no** real projective
zero. These assertions hold over real closed coefficient
fields as well, for example by the same linear factorization
over the complexification.

Suppose an irreducible component \(D\) of \(\det DQ=0\)
maps to the reciprocal sheet with positive relative rank
and dominance over \(\mathbb C\), as above. Express \(Q\)
as \(\sum_i a_i p_i\alpha_i\) and use its reciprocal letters
\(W_i\), rational on \(D\), so \(W_i-W_j=p_i-p_j\).
At least one difference is nonconstant. On the smooth
complete curve of this function field choose a place where
such a difference has a pole. This is at infinity. There
is a pole among the \(W_i\), hence also a positive order
by their product identity. The maximum positive order must
occur at least twice, by \(\sum_i a_i/W_i=0\). For the
corresponding indices \(i,j\), \(p_i-p_j\) tends to zero.
It cannot be identically zero on \(D\), since the general
point of \(M\) has \(W_i\ne W_j\) and the family is dominant
over \(\mathbb C\).

Thus \(p_i-p_j\) is nonconstant, and its degree is exactly
\(d\) since \(Q_d\) spans the whole variation plane. The
degree-\(d\) part vanishes at the projective direction of
the chosen place. This is impossible. That part has only
real projective zeros, whereas \(\det DQ_d\) must vanish
there too. This excludes \(m=2\) since \(S\) is just such
a critical component and \(\pi\) is injective on the
variation space before projection.

### Reduction from three variables

In the second case use the vector \(u\) obtained after (3).
The angular map \(\pi P\) is independent of \(u\), since
\(Ju\) is parallel to \(\lambda\). Thus it is a polynomial
map \(Q\) on \(u^\perp\subset E\) followed in the source by
ignoring the \(u\)-coordinate. Its target variation space
is \(K_0\), of dimension two. It has generic rank two by
generic invertibility of \(J\), and loses rank on \(S\) by
the conormal identity \(Jn=0\) with \(n\in K_0\). Hence the
defining polynomial of \(S\) divides the nonzero determinant
\(\det DQ\) in the full polynomial ring. Since that determinant
is independent of the ignored variable, so is its factor.
Thus \(S\) is a cylinder over a critical curve of \(Q\).
The curve retains relative angular rank one and dominance
over \(\mathbb C\).

If \(u\cdot\lambda\ne0\), the degree-three gradient takes
values in \(u^\perp\), depends only on the variables there,
and is the gradient of the restricted quartic potential.
It is harmonic there because the ignored derivative vanishes.
Projection from \(u^\perp\subset E\) to \(K_0\) is an
isomorphism. This is precisely the binary argument above.

If \(u\cdot\lambda=0\), take \(\lambda\cdot X\) and an
independent linear coordinate \(Z\) on \(u^\perp\).
One angular component, \(u\cdot P\), depends only on
\(\lambda\cdot X\). Thus the determinant is the product
of the derivative of that component and the \(Z\)-derivative
of a second component, up to a nonzero constant. Both
factors have degree at most two. But \(\deg S\ge k+1=3\)
by the joint velocity comparison. This contradiction
finishes the corollary.

### When the harmonicity hypothesis holds

In the joint comparison \(c\ge1\),
\(G(\epsilon^c X)=\lambda+O(\epsilon)\), and
\(c-p\ge1/2\) by the [pin estimate](A_STRICT_PINNED_CYCLES.md).
In the differentiated radial equation the terms for
\(\epsilon^{-1}\Delta_X G(\epsilon^c X)\) are
\[
    \epsilon^{2c-1}\big(\kappa G-(D d_0)G-(DG)d_0\big)
                                      \Big|_{\epsilon^c X},
\]
where \(d_0\) is the Weyl drift and the derivatives inside
are unscaled. Their orders are respectively at least
\(2c-1,\,2(c-p)-1,\,c-p\). Only the middle term can
contribute, and its residue is constant in \(X\), since
positive-degree drift terms gain at least \(c-p\) and
the gradient reduces to a constant. Hence \(P_d\) is
harmonic for \(d\ge3\). The full-space Laplacian equals
the effective Laplacian since the polynomial depends only
on the orthogonal projection to \(E\).

In the angular comparison the [transverse scale estimate](A_STRICT_TRANSVERSE_SCALE.md)
makes the Laplacian of the projected variation at most
linear, and constant if \(c>p+1/3\). Again the variation
depends only on the orthogonal projection to \(E\) and the
fixed target projection is injective on \(E\). Thus for
\(d\ge3\) the only case still requiring a harmonicity check
is \(d=3,\ c=1/3,\ p=0\), since \(p>0\) gives \(c-p\ge1/2\)
by the pin estimate. The corollary does not assert exclusion
of a nonharmonic binary cubic at this last scale.
