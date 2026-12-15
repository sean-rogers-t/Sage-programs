# A finite-value obstruction on the full angular ridge

This is a project deduction about one possible polynomial
degeneration at a [two-singleton ridge](A_STRICT_CONTACT.md).
It addresses the case where the remaining angular map sees
all projective directions. It does not assert that all hidden
competitors have that property.

## The angular function

Write \(m=n-2\ge3\), \(a=\lambda_1\), \(b=-\lambda_n\),
\(A=a+b\). On the middle torus let \(H\) be its centered strictly
dominant character, \(X=\sum z_i\), \(Y=\sum z_i^{-1}\). Work on
a monomial cover when centering. Set \(g=D\log H\). At positive
letters the logarithmic covariance is invertible. The leading
transverse coefficient from the full ridge is the germ
\[
    q(R,g)=\left(R^{A-1} H(z) X(z)^aY(z)^b\right)^{1/A},       \tag{1}
\]
up to a nonzero constant and choices of local powers. The linear
target coordinates are \((R,Rg)\), with angular \(g\) in the
\((m-1)\)-dimensional sum-zero space. In particular (1) is
homogeneous of degree \(1-1/A\).

**Finite-value obstruction.** On the angular torus there is a
divisor where \(q\) tends to zero with fractional order \(a/A\)
while \(g\) is a local coordinate system. Its image in \(g\)-space
is an irreducible hypersurface not contained in any affine
hyperplane. There is a second test using fractional order \(b/A\)
after taking duals.

Consequently suppose a polynomial map \(P\) in real spatial
variables gives the linear targets \((R,Rg)\), with \(g\)
dominant as a function of these variables. Suppose the spatial
map to \(g\) is finite étale over a neighborhood of the generic
point of the indicated hypersurface, and \(R\) is a unit above
that point. Then the selected germ \(q(P)\) cannot be a
stationary value of a polynomial in one more variable with
polynomial coefficients and nonzero harmonic top coefficient in
the spatial variables. For this formulation assume equal source
and angular dimensions. It suffices more generally to have one
unramified dominating lift to a divisor of the chosen component
of the angular fiber product, with \(R\) a unit and the top
coefficient vanishing at most simply there.

## The divisor and its log Hessian

Take \(X=0\), irreducible on the projective ratio torus by
eliminating one letter. We check that \(Y,H\) and the determinant
of \(Dg\) are generically nonzero there. The first assertion is
immediate since \(m\ge3\). The calculation of the other two
starts with three letters.

Let \(p,q_0\ge2\) be the first two shifted gaps of the middle
character. Write \(x=z_2/z_1,\ u=z_3/z_2\) and
\(S_j(x)=1+\cdots+x^{j-1}\). After a monomial is removed, the
three-letter character is
\[
  C(x,u)=
     \frac{S_p(x)-u^{q_0} S_{p+q_0}(x)
                    +x^p u^{p+q_0} S_{q_0}(x)}
          {(1-u)(1-xu)} .
\]
This follows by expanding the three alternant columns. On
\(X=0\) one has \(x=-1/(1+u)\) in these three letters.
Take the logarithmic Hessian of \(C\) in the two independent
coordinates **before** this substitution. Denote it by \(T\).
As \(u\to0\) the character is nonzero to leading order, with
leading coefficient one for odd \(p\), and \(pu/2\) for even
\(p\).

* For odd \(p\),
  \[
   T_{xx}\sim(p^2-1)/4,\quad
   T_{xu}\sim-u,\quad
   T_{uu}=(5-4[\,q_0=2\,])u^2+O(u^3).
  \]
  The determinant is nonzero since \(p\ge3\).
* For even \(p\),
  \[
   T_{xx}\sim-u^{-2},\quad T_{xu}=O(u),\quad
   T_{uu}=\left(5-\frac{4(p+2)}p[\,q_0=2\,]
                    -\frac{18}p[\,q_0=3\,]\right)u^2+O(u^3).
  \]
  For instance the denominator gives
  \(u(1+x)+2u^2(1+x^2)\) to this accuracy. The first correction
  in the numerator log is
  \(-u^{q_0} S_{p+q_0}/S_p\). At the substitution its ratio
  factor tends to \((p+2)/p\) for \(q_0=2\) and is asymptotic
  to \(2/(pu)\) for \(q_0=3\). The higher terms have order
  greater than two after two \(u\)-derivatives in log coordinates.
  The only cancellation is \(p=8,q_0=2\). There one can instead
  set \(x=2,u=-3/2\), which gives
  \(\det T=-18225/10903552\).

For more letters take the remaining ratios
\(v_i=z_{i+1}/z_i\), \(3\le i<m\), to zero and maintain \(X=0\)
by adjusting \(x\). Leave \(u\) general. At vanishing \(v_i\)
the top face is the three-letter character times a monomial.
The linear terms in its normalized log at the remaining cuts
come only from the Weyl denominator. The first is
\(v_3 z_3\sum_{i=1}^3 z_i^{-1}\) and the others are \(v_i\).
The complementary log Hessian block has these diagonal leading
terms, with off-diagonal entries divisible by both corresponding
ratios. Its entries against the first two directions are divisible
by the corresponding single ratio. Thus the coefficient of
\(\prod_{i=3}^{m-1}v_i\) in the determinant is nonzero by the
three-letter check. This proves the generic assertions.

The image closure \(D_X\) of this torus divisor under \(g\) is
therefore irreducible of codimension one. It is invariant under
all \(m\) permutations. No affine hyperplane can be invariant
under all these permutations because the standard sum-zero
representation is irreducible of dimension at least two.
This proves the nonlinearity assertion. At a general point
of the divisor the ratio \(a/A\) is precisely the order in
(1) for any radial unit, and lies strictly between zero and one.

## Why a stationary polynomial cannot produce this order

Let \(Q(U,t)=\sum_{j=0}^d Q_j(U)t^j\) with \(U\) spatial
coordinates and \(d\ge1\). At a divisor in \(U\) with \(Q_d\)
a unit or of order one, a stationary argument approaching
infinity forces its value to have a pole. This is the last
Newton comparison in [the prime test](A_STRICT_CONTACT_POLES.md).
If the top coefficient is a unit, the derivative already
excludes escape. Harmonicity of \(Q_d\) ensures that no divisor
of \(U\) has higher vanishing order.

Take the irreducible component of the fiber product with the
angular variables belonging to the chosen germ. It dominates the
angular torus since the angular map in the spatial variables is
dominant and the log-gradient map is generically finite.
Finiteness and étaleness over the generic point in the statement
give an unramified lift at \(X=0\) also on this component. One
can see this directly by base changing the open finite étale
cover to the angular torus. Each nonempty component over that
connected open is finite étale and surjective. Since \(g\) is
étale at the general angular point, the projection back to the
spatial source is unramified there too.

Use a local transverse parameter \(s\). A stationary-value
identity on the open germ extends algebraically after clearing
all powers and taking a common finite extension. The prescribed
value on this arc then has order \(a/A\) in \(s\), so a
stationary argument \(t\) stays finite. But along the arc
\[
        \frac{d}{ds}Q(U(s),t(s))
                 =\sum_i (Q_i^{\rm spatial})(U(s),t(s))\,U_i'(s)
\]
where the notation on the right means ordinary spatial partial
derivatives. The term \(Q_t t'\) vanishes identically. The right
side is bounded even after Puiseux extension of \(t\), whereas
the left side has negative order \(a/A-1\). This contradiction
proves the obstruction.

## Two direct applications

1. Take an affine \((m-1)\)-plane in the linear target whose
   projective image is dominant. It has an equation
   \(R(c+\eta(g))=1\) for a scalar \(c\) and linear \(\eta\).
   Its map to \(g\) is an isomorphism off the indicated
   hyperplane, which cannot contain \(D_X\). Thus the theorem
   applies to any affine parametrization of that plane.
2. Suppose \(m=3\), the target plane is as above, and use an
   affine invertible change of coordinates after a dominant
   harmonic gradient in two real variables. Such a gradient
   complexifies to a pair of one-variable polynomials in
   \(u_1+i u_2\) and \(u_1-i u_2\), up to an invertible target
   change, by the decomposition of a planar harmonic polynomial
   into holomorphic and antiholomorphic summands. Hence this
   finite map is branched only over finitely many affine
   lines. Each line on the plane maps projectively to a line
   in \(g\). Again the nonlinear hypersurface avoids this
   exceptional set generically.

These applications require the indicated spatial parametrizations.
An image of smaller projective dimension, or a general nonlinear
harmonic gradient ramifying over the entire obstruction divisor,
is not covered.

## An obstruction with no assumption on projective rank

The following version uses a real elliptic patch and applies even
when many angular outputs collapse together. We give the exact
hypotheses since the formation of a scalar stationary model at an
anisotropic scale is a separate problem.

Let \(L\) be the linear target space of the ridge, with an
orthogonal embedding in a real Euclidean space \(V\). Let
\(h_*\ne0\) be a regular real point of the cone on \(D_X\) in
the local angular sheet, with \(H,Y\ne0\), \(Dg\) invertible
and finite nonzero radial coordinate. Regularity here also
requires distinct entries in the original type A target.
Let \(\ell\) be a real analytic local defining function of the
sheet. Assume an orientation for which
\[
 B=\tfrac12 D^2\ell(h_*)|_{\ker D\ell(h_*)}
\]
is positive semidefinite and has nullspace exactly the radial
line. This is the elliptic hypothesis. The selected coefficient
is a nonvanishing analytic unit times \(\ell^{a/A}\).

Approach \(h_*\) by \(h_\delta=h_*+O(\delta)\) real with
\(\ell(h_\delta)=-\delta<0\). Suppose there exist nonconstant
polynomial maps \(P_\delta:V\to L\) of uniformly bounded degree
with \(P_\delta(0)=h_\delta\). For now assume that they are
gradients of real harmonic polynomials. There cannot be
stationary representations of \(q(P_\delta)\) near zero for
arbitrarily small \(\delta>0\) by polynomials \(Q_\delta(X,t)\)
whose top scalar coefficient is squarefree. Constants in \(t\)
are allowed if one means an identity of values. For Laurent
polynomials straddling zero require both ends squarefree.
One may choose a different nonzero phase for each germ.

### Proof

Choose a positive dilation \(r_\delta\) so that all nonconstant
coefficients of
\[
 W_\delta(X)=\frac{P_\delta(r_\delta X)-h_\delta}{\sqrt\delta},
 \qquad
 N_\delta(X)=\frac{D\ell(h_*)\big(P_\delta(r_\delta X)-h_\delta\big)}
                   {\delta}
\]
have absolute value at most one, with equality for at least one.
This is possible by continuity as \(r_\delta\) ranges from
zero to infinity. Pass to coefficientwise limits \(W,N\), at least
one nonconstant. Then \(W\) is a harmonic gradient taking values
in the tangent plane, and \(N\) is harmonic. On every fixed
compact subset of the complexified space, analytic continuation
in the local chart gives
\[
     \delta^{-1}\ell(P_\delta(r_\delta X))
                  \ \longrightarrow\ F(X)=-1+N(X)+B(W(X),W(X)).
\]
The polynomial \(F\) is real and nonconstant. Indeed
\[
       \Delta F=2\sum_j B(\partial_j W,\partial_j W)\ge0.
\]
If \(W\) is nonconstant the right side is nonzero and cannot
vanish on a real hypersurface. At such vanishing the derivative
matrix of \(W\) has image in the radial line, so is zero by
symmetry and trace zero. If this held on a hypersurface then
each harmonic component would have zero differential on that
hypersurface, hence be constant by uniqueness of analytic
Cauchy data. One can also subtract its constant value on a
smooth patch and use that a nonzero real harmonic polynomial
cannot have a repeated factor. When \(W\) is constant we have
just the nonconstant harmonic \(N\).

The subharmonic polynomial \(F\) must take positive values.
Otherwise its leading form is nonpositive and nonzero, so
its spherical average on large spheres tends to minus infinity,
contradicting the subharmonic mean inequality. Since \(F(0)=-1\),
there is a sign-changing real hypersurface of zeros. At a
generic smooth point of such a component its multiplicity is
odd. If at least three, its Laplacian vanishes on that
component. This was excluded when \(W\) is nonconstant, and
harmonic squarefreeness handles the other case. Thus \(F\)
has a simple zero.

For sufficiently small \(\delta\), the analytic functions on
the left therefore also have a simple zero in a fixed bounded
region, by restricting to a transverse line. Their images in
the original targets stay within the local angular chart.
The stationary identity extends there by the resultant after
clearing powers, since all unit factors are analytic in the
chart. Along the generic point of the smooth zero divisor,
the stationary value has fractional order \(a/A\). The
finite-value obstruction above gives a contradiction. If the
end coefficient of \(Q_\delta\) vanishes on this divisor it
has order one there by squarefreeness, which is sufficient.

### A moving-wall extension

The same proof works when \(P_\delta\) is the gradient of a
polynomial invariant under a product of permutation groups
about a translated center. Require it to be equivariant under
the corresponding affine reflections of the source, acting by
ordinary reflections on the target. Assume the potential
satisfies the radial Laplace equation of multiplicity one for
that arrangement. With \(l_\alpha(X)\) the translated root
linear form and \(\sigma_\alpha\) its affine reflection, put
\[
 \mathcal D=\Delta+2\sum_\alpha
       \left(\frac{\partial_\alpha}{l_\alpha}
           -\frac{1-\sigma_\alpha}{l_\alpha^2}\right).
\]
The sum is over positive roots, of squared length two.
Differentiating the radial equation gives \(\mathcal D P_j=0\)
for each component, since
\(P(X)-P(\sigma_\alpha X)=(\alpha,P(X))\alpha\).
The operator kills constants and linear functions, and also
the radial potential itself.

In the dilation above every translated reflection hyperplane
must go to infinity. Otherwise at a bounded point of the
hyperplane equivariance makes the corresponding two entries
of \(P_\delta\) equal, contradicting convergence to the
regular \(h_*\). In the component equations for
\(W_\delta,N_\delta\) the ordinary drift terms disappear.
For the reflection terms an additional check is needed.
The reflected evaluation of a general bounded-degree polynomial
at a receding wall need not be bounded. On the unnormalized
\(P_\delta\), equivariance replaces the reflection by a
fixed linear transformation, so both the numerator and its
fixed-order derivatives are bounded. For the normalized
functions one must control the two powers of wall distance
against \(\sqrt\delta\) and \(\delta\). A sufficient condition
is that every rescaled wall distance \(M_\delta\) has
\(\delta M_\delta^2\to\infty\), and
\(\sqrt{\delta} M_\delta\to\infty\) for the gradient divergence
equation of the potential. Under these conditions the limit
equations are the ordinary ones used in the proof. Without
such control this paragraph alone would leave a gap for
receding walls.
