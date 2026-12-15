# Raising the angular order slightly on a transverse branch

This is a project deduction for the real
[adjusted comparison](A_STRICT_CONTACT_ADJUSTED.md).
Assume strict type A with \(n\ge7,\ c=1+\rho>1,\ j=0,\ \lambda(w)=0\),
\[
  0<\rho\le p<C<\beta=\rho+q,\quad q<1,\qquad
  \alpha=C-\rho,\quad \delta=C-p,\quad \Delta=\beta-C>0 .
\]
Write \(G=\nabla g,\ h=-\nu DG(0)\), with
\(\rho\le h\le p\) by the [scale bound](A_STRICT_CHANGE_SCALE.md).
Let \(K=\lambda^\perp\) inside the sum-zero space, \(\pi=\operatorname{pr}_K\),
\(U\subset K\) the span of the normalized angular residues and
\(v\in K\) the marked normal in residue. Use
\(e_x=\lambda/\|\lambda\|,\ b\in K\cap U^\perp\) unit,
\(E=U^\perp=\langle e_x,b\rangle\), and \(x,y\) for coordinates
in this plane. Put \(L=\lambda\cdot X\).

**Theorem.** Suppose \(v\notin U\). The first three Taylor
degrees of \(\epsilon^{-p}(g(\epsilon^p X)-g(0))\) are
integral with residue
\[
                   L+\tfrac k2 L^2+\tfrac12 L^2 L_1(X)       \tag{1}
\]
for \(k\) real and \(L_1\) linear. This includes \(k=0\),
which occurs precisely when \(h<p\).

The purpose is just to obtain (1). The proof treats the
transverse normal without the full pin drift calculation
in the [partial Legendre proof](A_STRICT_CHANGE_LEGENDRE.md)
or the borderline cubic lift there and in the
[cubic transition](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md).
It uses the [early bound](A_STRICT_SECOND_EARLY.md),
including its Schur lemma, and the same alternant estimates
as the [augmented proof](A_STRICT_SECOND_AUGMENT.md).

## 1. The moving plane and its Hessian

Write \(B_d(X)=G(\epsilon^d X)\), \(P_d=\pi B_d\) on
**all** spatial variables. The subscript \(d\) here is a
displacement exponent. Every positive degree of \(B_C\)
has order at least \(\delta\) by the early bound. Thus every
positive degree of \(B_d\) has order at least \(d-p\)
for \(d\ge C\). All coefficient polynomials used below are
well-defined because the character is a finite exponential
sum and the scales are positive.

Use the single motion and the Jacobian estimates of
[the Schur lemma](A_STRICT_SECOND_SCHUR.md), through (1)
there. In particular \(M=D_X B_\beta\), restricted at each
actual point of the moving family, has order
\(l=\beta-h\in(0,q]\) and leading term only in the \(xx\)
entry. Also
\[
   M_{Kx}/M_{xx}=O(\epsilon^{1-q}),\qquad
       M_{KK}-M_{Kx}M_{xK}/M_{xx}=o(\epsilon).               \tag{2}
\]
These assertions use only transversality. Indeed the moved
angular columns and actual conormal project to a basis of
\(K\) in residue. Their \(x\) components cost at least
\(1-q\) by symmetry and the adjusted velocity equation,
and \(M\) sends these columns to \(o(\epsilon)\) by
\(\beta>C\). Both block rows give (2).

The corrected log displacement is
\(\epsilon^\beta(x_\epsilon e_x+y_\epsilon b)\), with
nonconstant residue \((x_*,y_*)\). Its projected target is
\[
              P_\beta(x_\epsilon,y_\epsilon)
                      =\epsilon(\bar Y'+o(1)),                \tag{3}
\]
a nonconstant marked angular target in residue after division
by \(\epsilon\). Throughout this proof, rational dependence
of this target on one varying parameter contradicts the
[moving top differential](A_STRICT_ALTERNATE.md), since
the initial marked point is general over the absolute constants.

If \(h=\rho\), then \(x_*\) varies. Indeed the leading
Hessian sends the initial adjusted velocity \(\bar e\) to
\(-A\lambda\), so \(\lambda(\bar e)\ne0\). In this case
\(l=q\) and (2) implies
\[
                   (\partial_b P_\beta)(x_\epsilon,y_\epsilon)
                         =o(\epsilon) .                        \tag{4}
\]
The product subtracted in (2) has order at least \(2-q>1\).
If \(h>\rho\), then \(x_*=0\) identically and \(y_*\)
varies. At each moved point the leading Hessian kills the
adjusted velocity, hence that velocity has zero reduced
\(x\) component. The angular corrections also have this
property. Integrate along the motion, starting at zero.

## 2. The first projection and the two scales

Let \(s=\nu P_\beta\), \(P=[\epsilon^s]P_\beta\).
Here \(0<s\le1\) by (3). For each normalized angular column
one has
\[
     \partial_{u_i}P_d=\epsilon^{d-C_i}D_i P_d .
\]
Thus for \(d>C\) the first coefficient is independent
of \(U\). Its \(K\)-Jacobian is symmetric, so in particular
\[
          P=F(x)+bQ(x,y),\qquad F(x)\in U .                   \tag{5}
\]
We claim that \(P\) must contain a nonlinear term.

When \(h=\rho\), (4) gives \(Q_y=0\) along the reduced
motion. In fact \(\deg P\le2\) is impossible. If \(Q_y\)
is identically zero, (5) is a polynomial in the varying
\(x_*\). This contradicts either (3) for \(s<1\), or the
moving differential for \(s=1\). Otherwise the affine
polynomial \(Q_y\) has nonzero constant \(y\)-derivative
since \(x_*\) varies. Solve
\(\epsilon^{-s}\partial_y (b\cdot P_\beta)=0\)
in \(E\) with \(x\) free. Its lift \(y_0(x)\) has polynomial
coefficients by constant linearization. At \(x_\epsilon\)
it differs from \(y_\epsilon\) by \(o(\epsilon^{1-s})\)
by (4), hence replacing \(y_\epsilon\) changes (3) only
by \(o(\epsilon)\). Every coefficient of the substituted
output below one vanishes identically since \(x_*\) varies.
Its coefficient at one thus gives the same forbidden
polynomial output. This argument includes \(s=1\).

When \(h>\rho\), \(s=1\) already gives a polynomial output
in \(y_*\) since \(x_*=0\). Thus \(s<1\). If \(P\) is
affine, (3) and variation of \(y_*\) imply \(P=xD\) with
\(D\in K\) a fixed nonzero vector. The order-\(s\) conormal
equation gives \(v'\cdot D=0\) throughout the reduced motion.
Indeed the discarded \(x\) component of the exact conormal
is \(O(\epsilon)\) and the full scaled Hessian has positive
order. Solve a component of \(\epsilon^{-s}P_\beta=0\)
in \(E\) for \(x\), with nonzero corresponding entry of
\(D\). Its lift has polynomial coefficients in \(y\) and
differs from the actual \(x_\epsilon\) by
\(O(\epsilon^{1-s})\). Modulo \(D\) every \(x\)-derivative
of the projection has order strictly above \(s\).
Thus replacement now gives polynomial dependence in \(y_*\)
modulo \(D\), impossible by the
[bounded chamber argument](A_STRICT_ALTERNATE_FOLD.md), §3.

This proves the claim. Put \(m=\nu P_C\). Regrading one
nonlinear term and the linear terms gives
\[
              \delta\le m\le s-2\Delta<1,\qquad
          \nu(\epsilon^C\pi DG(0))\ge s-\Delta>m.             \tag{6}
\]
In particular the first projection at \(C\) has no linear
part. Its constant part is zero since the full gradient
at the origin is \(\lambda+O(\epsilon)\).

## 3. A degree reduction before \(2\delta\)

Suppose \(m<2\delta\). Let \(i\ge2\) be the **least**
spatial degree occurring at order \(m\) in \(P_C\).
Increase the displacement exponent to \(d=C+\eta\)
for sufficiently small rational \(\eta>0\). By discreteness
of the orders in the finitely many lower degrees, the
first coefficient of \(P_d\) is now homogeneous of degree
\(i\), at order
\[
       m'=m+i\eta<\min(1,2\delta'),\qquad
          \delta'=d-p=\delta+\eta,\qquad m'\ge\delta'.
\]
Every degree above \(i\) automatically costs more.
Write \(V_d=\epsilon^{-d}(g(\epsilon^d X)-g(0))-L\).

The Laplacian of each coefficient of \(V_d\) through order
\(m'\) is constant, by the scaled radial equation. Indeed
the scaled Weyl drift starts at \(\delta'\), its varying
part at \(2\delta'\), and the scaled scalar term varies
only from \(2d\). All coefficients in degrees at least
two below \(m'\) are therefore pure multiples of \(x^2\),
since their gradient is radial. At \(m'\) the term in
degree \(i+1\) is a nonzero harmonic form \(H\), and
the only other possible nonlinear potential term is a
multiple of \(x^2\).

In fact \(H\) depends only on \(E\). Its \(K\)-gradient
is independent of \(U\) by \(d>C\), and its \(U\)-part
depends only on \(x\) by symmetry, just as in (5).
But this last part is harmonic and homogeneous of degree
\(i\ge2\), hence zero. Were \(i+1\ge4\), the degree rule
of [the augmented proof](A_STRICT_SECOND_AUGMENT.md), §1,
would exclude this degree for \(\gamma=\nu g(0)>p\),
and give longest-cycle support otherwise. The latter
forces at least \(i\ge3\) essential variables by §1 of
[the projected graph proof](A_STRICT_SECOND_GRAPH.md),
contrary to the plane. These two degree arguments use
only the displacement exponent \(d>p\), nonconstant
gradient order at least \(\delta'\), the pure quadratic
coefficients below \(m'\), and
\(\delta'\le m'\le\min(1,2\delta')\), with the same
central scalar and gradient precision. No angular order
needs to equal \(d\). Thus \(i=2\) and the cubic \(H\)
is binary harmonic. Regrading this term back to \(C\)
does not change its coefficient.

## 4. The possible cubic projection

Suppose \(m\le2\delta\) and at order \(m\) in \(P_C\)
there is a nonzero quadratic part. This includes every
\(m<2\delta\) by §3. Regrading it gives
\(s\le m+2\Delta\), hence equality by (6). In particular
\(P\) has degree two since each higher degree costs
strictly more at \(\beta\). By §2 we must have \(h>\rho\)
and \(s<1\). Since \(x_*=0\), (3) and (5) give
\[
               P=xD_1+x^2D_2+a x y b                            \tag{7}
\]
for constant \(D_1,D_2\in K\) and a scalar \(a\).
We claim \(a=0\).

Suppose \(a\ne0\). On the actual motion the \(Kx\) block
of \(M\) has order exactly \(s\), with first term
\(D_1+a y_* b\ne0\). Thus (2) gives
\[
                             s\ge l+1-q>l .                   \tag{8}
\]
All nonlinear terms of the **full** gradient \(B_C\)
have order at least \(m\). In fact any earlier term
would be radial, and the constant Laplacian below
\(2\delta\) excludes all earlier degrees except the
linear one. Thus all nonlinear terms of \(B_\beta\)
cost at least \(s\). We may solve in the plane
\[
       e_x\cdot B_\beta=\|\lambda\|+\epsilon^q t,\qquad
       x=\xi(t,y),\qquad Z(t,y)=P_\beta(\xi(t,y),y).
\]
Indeed after division by \(\epsilon^l\) the linearization
in \(x\) reduces to the nonzero constant
\(\theta=\operatorname{res}\epsilon^{-l}M_{xx}(0)\),
and \(q>l\). The lifted \(\xi\) has polynomial coefficients
and is \(o(1)\). It is the actual solution on the motion,
where \(t_\epsilon\) is integral by the radial parameter
ratio \(1+O(\epsilon^q)\).

The chain rule and (7) now give, coefficientwise,
\[
 Z_t=\epsilon^q M_{Kx}/M_{xx}
     =\epsilon^{q+s-l}\big((D_1+a y b)/\theta+o(1)\big).
\]
On the actual motion \(Z_y=o(\epsilon)\) by (2).
If (8) is strict the marked output has zero derivative
by (3), impossible. At equality the coefficients of \(Z\)
below order one are independent of \(t\), hence vanish
successively by (3) and variation of \(y_*\).
At order one we obtain
\[
          Z_1=B_0(y)+t(D_1+a y b)/\theta,\qquad
             B'_0(y_*)+t_* a b/\theta=0.
\]
This makes \(t_*\) polynomial in \(y_*\), and gives the
forbidden polynomial output. Thus \(a=0\).

For \(m<2\delta\), the quadratic part of (7) is the
\(K\)-gradient of the binary harmonic cubic of §3.
This is harmonic, so it cannot be nonzero and proportional
to \(x^2\) alone. Hence \(m\ge2\delta\). In the equality
case (7) gives a projected quadratic at that order which
is zero or of the form \(x^2D_2\).

## 5. The pin jet

Every potential coefficient in degrees at least two below
\(2\delta\) is a multiple of \(x^2\), by radiality
and the constant Laplacian there. At order \(2\delta\)
the cubic part has \(K\)-gradient zero or \(x^2D_2\),
so the cubic itself is \(x^2\) times a linear form.
Returning to \(p\) subtracts \(\delta\) in the linear
gradient and \(2\delta\) in the quadratic gradient.
These are exactly the bounds and residues in (1).
The argument makes no assertion about spatial degrees
above three at \(p\).

For the remaining comparison one can now use the
[late scalar proof](A_STRICT_ROUTE_LATE.md) and
[skew moment proof](A_STRICT_ROUTE_SKEW.md) followed
by the [closure calculation](A_STRICT_SECOND_CLOSE.md).
In particular for \(\gamma>p\) the necessary full
pin-scale bound follows from the
[three-derivative estimate](A_STRICT_DEFORM_MEETING.md).

When \(v\in U\), the [tangent comparison](A_STRICT_CHANGE_TANGENT.md)
also gives (1) for **all** \(h\ge\rho\), including \(h=\rho\).
In detail the corrected motion preserves \(U\) in residue
since \(\beta>C\), so \(v'\cdot b=0\). At \(s=1\),
(5) gives a polynomial output modulo this direction in
\(x_*\), excluded by the bounded chamber argument,
including constant \(x_*\) by uniqueness. For \(s<1\)
an affine \(P\) would define a line in the plane containing
the reduced motion. Take one affine coordinate along that
line and the other transverse. The constant-slope lift
in §2, with these coordinates, gives the same contradiction.
Thus (6) holds and the [general projected estimate](A_STRICT_ROUTE_GENERAL.md)
through §4 applies. It gives \(m\ge2\delta\) and a
projected quadratic proportional to \(x^2\) at equality.
The same last regrading gives (1), with no rank hypothesis
on the initial Hessian in this tangent case.
