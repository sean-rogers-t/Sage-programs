# Nodal domains and the positive angular cone

This is a project deduction complementing the
[finite-zero obstruction](A_STRICT_CONTACT_RIDGE.md). There is a
rank-free obstruction to producing the two-ended mark as a stationary
value at an isotropic scale. It does not require a curvature calculation
or dominance of the angular map. Its precise residual case involves
ordinary faces of the middle permutahedron.

## Setup

Write \(n=m+2\), \(m\ge 3\), \(a=\lambda_1\), \(b=-\lambda_n\),
\(A=a+b\), \(s_i=\sum_{j\le i}\lambda_j\). The weights have
strictly decreasing, sum-zero coordinates. Write \(M\) for the
centered middle tuple, \(H\) for its character, and
\(g=D\log H(z)\). The positive projective letters \(z_i\) have
product one. Use linear target coordinates \(h=(R,Rg)\).
In original trace-zero notation the first and last letters are
\(aR,-bR\), with the middle entries
\(R(g_i+(b-a)/m)\).

Let \(C\) be the open cone with \(R>0\) and \(g\) interior to
the convex hull of the permutations of \(M\). It is equivalently
given, in addition to \(R>0\), by
\[
 L_I(h)=s_{k+1} R - h_1-\sum_{i\in I}h_i>0,
 \qquad \varnothing\ne I\subsetneq\{2,\ldots,n-1\},\quad k=|I|.
\]
Indeed the inequalities say that the sums of the largest \(k\)
centered entries are strictly bounded by the corresponding sums of
\(M\). Summation by parts against any decreasing linear functional
proves sufficiency by convex separation. The logarithmic map \(g\)
is a real analytic diffeomorphism onto this interior. Its Jacobian
is the positive definite covariance of the weights. To obtain any
interior value, minimize \(\log H(e^x)-(g,x)\) on the sum-zero
space. The extremal monomials imply coercivity by interiority.

The chosen coefficient on \(C\), up to a nonzero constant, is
\[
 q(h)=\left(R^{A-1}H(z)
           \left(\sum z_i\right)^a\left(\sum z_i^{-1}\right)^b
                                                 \right)^{1/A}.
\]
It tends to infinity on approach to every finite nonzero boundary
point of \(C\). Indeed \(R\) stays positive, the positive letters
leave every compact subset and the extremal monomials alone force
\(H\to\infty\). Both sums are bounded below by \(m\).

## The obstruction

Let \(P(X)\) be a nonconstant real polynomial gradient of a harmonic
polynomial in a Euclidean space, taking its values in the ridge
plane. One may identify this plane with a subspace of the spatial
space, or include the spatial space isometrically in the target
and add a constant orthogonal to it. Assume \(P(0)\in C\).
Put \(d=\deg P\ge1\) and write \(P_d\) for the top form. We
use \(P\) for the original target entries, including any constant
translations.

Suppose a real polynomial \(Q(X,t)\) harmonic in **all** variables
has, for \(X\) near zero, a stationary value
\[
             Q(X,t)=c\,q(P(X)),\qquad Q_t(X,t)=0,\qquad c\ne0 .
             \tag{1}
\]
It suffices to have a complex argument \(t\), with no global
choice or continuity. A polynomial independent of \(t\) would
mean the first equality alone. The following are necessary.

1. The image of \(P_d\) meets a proper face of \(\overline C\)
   in nonzero points on a real open set of directions. It is
   **identically in the linear span of this face**.
   In particular \(\deg R(P)=d\). An active top variation only in
   the middle letters is impossible.
2. If \(m_0=\deg_t Q\) and \(U\) is its leading coefficient,
   then \(m_0\ge2\), \(\deg U>d\) and
   \(\deg Q\ge d+m_0+1\).
3. Let \(\mathcal J\) consist of the facet forms with
   \(L_I(P_d)\equiv0\) and put \(d_I=\deg L_I(P)\).
   Then \(\mathcal J\) is a nonempty nested chain and
   \[
     d(1-1/A)+
       \sum_{I\in\mathcal J}\frac{s_{|I|+1}}A(d-d_I)
                       \ \ge\ \deg Q .                     \tag{2}
   \]

These are restrictions on a stationary model. In particular a
vertical repeated factor on a proper spatial subset would not
supply hypothesis (1).

## Why a full angular cone must be visible at infinity

Let \(\Omega\) be the component containing zero of
\(\{X:P(X)\in C\}\). The locus \(P=0\) has codimension at
least two, or is empty. In fact if a common irreducible
polynomial divided all components of the gradient, its potential
would be constant on that divisor by differentiation. Subtracting
the constant yields a repeated factor. This is impossible by
[harmonic squarefreeness](A_STRICT_HARMONIC_CONE.md),
also over the complex numbers for a real harmonic potential
shifted by a complex constant, by its real top form. Any
constant translation is absorbed in the linear part of the
potential. A nonzero constant orthogonal to the spatial space
makes the zero locus empty.

Take first \(m_0\ge2\). The resultant of \(Q_t\) and
\(Q-cq(P)\) vanishes identically on \(\Omega\), by real
analytic continuation. Thus on \(\Omega\) wherever \(U\ne0\)
there is a stationary value as in (1). Every finite boundary point
with \(P\ne0\) must have \(U=0\), since otherwise the roots and
the values stay bounded near it. Moreover \(U\) is harmonic in
the spatial variables by the coefficient of \(t^{m_0}\) in
the Laplace equation. For \(m_0=0\) take \(U=1\) for the moment.
The same boundary assertion holds by continuity. The case
\(m_0=1\) is impossible by \(Q_t=0\) on a spatial open set.

There is a full nodal domain \(D\) of \(U\) contained in
\(\Omega\), up to the locus \(P=0\). Indeed start with an
interior point with \(U\ne0\), and join points in its nodal
domain by paths avoiding \(P=0\). This is possible by real
codimension at least two, for instance by perturbing the
vertices of a polygonal path inside the domain. No such
path can cross the boundary. If \(U\) is constant this
would make \(R(P)\) an everywhere nonnegative harmonic
polynomial and hence constant. The closed cone bounds all
other entries by a constant times \(R\), so \(P\) would be
constant as well.

The function \(f\) equal to \(|U|\) on \(D\) and zero elsewhere
is subharmonic. This follows from harmonic comparison in balls
on \(D\), using its zero boundary values. Let
\(M(r)=\max_{|X|\le r} f(X)\). The submean inequality in a
ball of radius \(r\) centered at a maximizing point gives
\[
          M(r)\ \le\
        \frac{\operatorname{vol}(D\cap B_{2r})}
             {\operatorname{vol}(B_r)} M(2r).
\]
Since \(M\) is eventually positive and polynomially bounded,
the ratio on the right cannot tend to zero. Otherwise iteration
would force faster than polynomial growth. In particular along
a sequence \(r\to\infty\), \(r^{-1}D\) has volume bounded
below in a fixed ball.

Set \(u=\deg U\). Choose a limit point \(x\) of this sequence
of scaled domains where \(U_u(x)\ne0\), \(P_d(x)\ne0\).
Such a choice is possible by the volume bound and the
measure-zero polynomial zero sets. At this point \(P_d(x)\)
is in the closed cone. On the **entire** connected spherical
nodal domain of \(U_u\) containing the direction of \(x\)
we have \(P_d\in\overline C\). To see this, use a compact
path avoiding the zero set of \(U_u\) from \(x\) to any
point of that domain. On scaling by large members of the
sequence it lies inside \(D\), by locally uniform convergence
of \(r^{-u}U(rX)\). At the start one can connect to the
selected nearby scaled points by a short segment. Throughout
\(D\), \(P\) takes values in \(\overline C\), which suffices.

## Degrees on a spherical domain

In particular \(R(P_d)\) is nonzero and nonnegative on this
domain. It is strictly positive there by the minimum principle
applied on the corresponding open cone. It is harmonic homogeneous
of degree \(d\). This implies \(u\ge d\), with equality only
if \(R(P_d)\) is proportional to \(U_u\). Here are details.
On the unit sphere of a spatial space of dimension \(l\), a
harmonic homogeneous form of degree \(j\) satisfies
\(-\Delta_S f=j(j+l-2) f\) by polar coordinates.
Use \(V=R(P_d)>0\) and \(W=|U_u|\) on the chosen domain.
For test functions \(\phi\) supported inside it,
\[
 \int|\nabla_S\phi|^2-d(d+l-2)\int\phi^2
       =\int V^2|\nabla_S(\phi/V)|^2
\]
by integration by parts. Approximate \(W\) by
\((W-\eta)_+\) on the domain as \(\eta\to0^+\).
These functions have compact support there and converge in
the first Sobolev norm. Testing the equation for \(W\) with
the same functions shows that the left side tends to
\((u(u+l-2)-d(d+l-2))\int W^2\). Thus \(u\ge d\)
and equality forces \(W/V\) constant on every compact subset
by the right side. The one-dimensional spatial case cannot
occur since the potential would be affine.

In the equality case replace \(R(P_d)\) by
\(R(P_d)+\delta (P_d)_i\) for each entry and sufficiently
small real \(\delta\). These functions too are positive,
since the radius controls every entry on the closed cone.
All entries of \(P_d\) would be proportional to \(U_u\).
But a real harmonic gradient of positive degree cannot have
one-dimensional image. Its derivative is symmetric of trace
zero and would have rank at most one. This proves \(u>d\).

## Growth of a stationary value at infinity

On a general direction \(x\) in the spherical domain, we may
use rays \(rx\in\Omega\) for all sufficiently large \(r\).
Indeed \(U\) has constant nonzero sign on the tail, and the
path argument put points of the tail in \(D\). Also
\(R(P(rx))\) eventually stays positive. We claim that the
growth exponent of any stationary value there is at least
\(D_0=\deg Q\).

For an argument \(t=o(r)\), smaller growth would force the
top homogeneous form \(Q_{D_0}\) and its \(t\)-derivative
both to vanish at \((x,0)\). This is impossible for general
\(x\), since the harmonic Cauchy data determine a polynomial
uniquely by the Laplace equation. For \(t\sim c_0 r\),
\(c_0\ne0\), both would vanish at \((x,c_0)\), likewise
impossible at a general direction since the nonzero real
harmonic form \(Q_{D_0}\) is squarefree. Here and below
squarefreeness in \(t\) at a general spatial point follows
by Gauss's lemma and separability.

Finally if \(t\sim c_0 r^\gamma\) with \(\gamma>1\),
give the spatial variables weight one and \(t\) weight
\(\gamma\). The highest part \(Q_*\) has weight at least
\(D_0\) and is harmonic in the spatial variables, since
the two \(t\)-derivatives lower the weight by more than two.
It is squarefree away from \(t=0\). Indeed \(Q_*(X,1)\)
is nonzero real harmonic, as distinct \(t\)-powers have
distinct spatial degrees. Any nontrivial square factor other
than a power of \(t\) would persist on this specialization
by weighted homogeneity, impossible. Therefore its value and
\(t\)-derivative do not vanish simultaneously at \((x,c_0)\)
for general \(x\). These are all possibilities by taking
Puiseux roots of \(Q_t(rx,t)\) at infinity. There are only
finitely many possible positive slopes, obtained from the
fixed degrees of the coefficients on general rays.

If \(P_d\) meets the interior of the cone on this domain,
the growth exponent of \(q(P)\) is \(d(1-1/A)<d\), a
contradiction. Hence \(P_d\) takes values in the proper
faces there. By polynomial identity at least one facet form
annihilates \(P_d\) identically. On general such directions
exactly the forms in \(\mathcal J\) vanish.

## The face exponent

At a nonzero point of the closed cone the vanishing forms
are nested. If two subsets \(I,J\) were not comparable,
strict decrease of \(M\) would give the strict inequality
\[
 M([|I|])+M([|J|])>
                 M([|I\cup J|])+M([|I\cap J|]),
\]
where \(M([k])\) means the sum of the first \(k\) entries.
This contradicts the bounds on \(I\cup J,I\cap J\) and
additivity. Thus the limiting angular point lies in the
relative interior of an ordered block face.

Here are details for the asymptotic comparison. Order the
letters according to the chain, with the consecutive blocks
defined by its differences. In each block write the logarithms
as the block mean plus centered coordinates, and let
\(v_I\) be the exponential of the next block mean minus
the preceding one at a cut \(I\). As the angular gradient
approaches the indicated relative interior, these centered
coordinates converge to finite limits and the \(v_I\)
tend to zero. One proof uses the normalized positive weights
\(\pi_\mu\) proportional to multiplicity times \(z^\mu\).
The expectation tending to the face implies that the total
mass off the face tends to zero, by testing all its supporting
inequalities. Conditional on the face, the mean tends to its
relative interior. The same coercivity argument as for the
full diffeomorphism gives convergence of the centered
coordinates, since the face weights span the block directions.
For each cut, lowering the highest weight once by its simple
root gives a monomial with positive coefficient, by strict
dominance. Its ratio to the highest monomial is a unit times
\(v_I\), and the highest monomial has positive limiting
mass. This proves \(v_I\to0\).

Factoring out the highest monomial, each monomial contains
only nonnegative integral powers of these cut ratios, by
dominance. Its deficit in the \(I\) inequality is precisely
the exponent of \(v_I\). The single lowering gives a
nonzero linear coefficient with no other cut ratios.
Consequently \(L_I(P)/R(P)\) is asymptotic to a positive
constant times \(v_I\), hence \(v_I\asymp r^{d_I-d}\)
on a general ray. The powers of \(v_I^{-1}\) in
\(H(\sum z_i)^a(\sum z_i^{-1})^b\) are
\[
   M([k])+a(1-k/m)+bk/m=s_{k+1}.
\]
The remaining factors tend to positive finite limits.
This proves exactly the left side of (2) as the growth
exponent of \(q(P)\), proving all the claims.

## Limits

The proof gives no exclusion when all leading directions
are confined to the linear span of a proper face and its
growth test (2) is satisfied. It needs ordinary harmonicity
in all variables for the comparison at infinity. The nodal
and leading-coefficient bounds alone use only harmonicity
of \(U\) and of the spatial gradient potential.
