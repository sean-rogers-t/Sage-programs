# A tangent normal above the angular order

Work in the real [adjusted chart](A_STRICT_CONTACT_ADJUSTED.md),
with \(n\ge7,\ \lambda\cdot w=0,\ j=0,\ c=1+\rho>1\).
Use the notation
\[
   \rho<h\le p<C<\beta=\rho+q,\quad q<1,\qquad
    h=-\nu DG(0),\quad \delta=C-p,\quad \Delta=\beta-C .
\]
In the sum-zero space write \(K=\lambda^\perp\),
\(\pi=\operatorname{pr}_K,\ e_x=\lambda/\|\lambda\|\).
Let \(U\subset K\) be the span of the normalized angular
columns in residue. Assume the leading conormal satisfies
**\(v\in U\)**. This is a project deduction for strictly
dominant type A. It uses the [general projected estimate](A_STRICT_ROUTE_GENERAL.md).

**Theorem.** The first Hessian at order \(-h\) must be
a nonzero multiple of \(\lambda\lambda^t\).
The largest pin order then gives the same jet as in the
[augmented argument](A_STRICT_SECOND_AUGMENT.md):
\[
    \operatorname{res}\Big[\epsilon^{-p}
         (g(\epsilon^p X)-g(0))\Big]_{\le3}
       =L+\frac k2 L^2+\frac12 L^2 L_1(X),                  \tag{1}
\]
with \(L=\lambda\cdot X\), \(L_1\) linear and \(k=0\)
if \(h<p\). In particular all active letters have
one growth and the sole omitted letter has another.
The theorem does not itself eliminate every such jet.

## 1. The moving plane

Write \(E=U^\perp=\langle e_x,b\rangle\) with \(b\in K\)
unit, and \(x,y\) for the coordinates along \(e_x,b\).
Use the single corrected motion at scale \(\beta\) of
[the projected comparison](A_STRICT_ROUTE_PROJECTED.md),
§1. Here the construction does not require
\(\lambda(\bar e)\ne0\). The division by the radial
ratio increment uses the unit derivative of
\(\epsilon^{-q}(\epsilon'/\epsilon-1)\), independent
of that pairing. The correction coefficients on angular
derivations have strictly positive orders
\(\beta-C_i\) or higher. Hence the displacement is
\(\epsilon^\beta X_\epsilon\) in the frozen plane
\(E\), its residue has initial derivative \(\bar e\ne0\),
and the first projected target \(\bar Y'\) varies with
rank one through the absolute general point. As in that
proof the normalized angular span remains \(U\), because
differentiation at fixed radial ratio changes the
unnormalized columns by \(O(\epsilon^\beta)\).
Since \(v\in U\) identically, the moving normal \(v'\)
annihilates the fixed direction \(b\).

Set \(P_\beta(X)=\pi G(\epsilon^\beta X)\) on all
variables and \(s=\nu P_\beta\). We have
\(0<s\le1\), by the angular bound and actual moving target.
Its first coefficient has the form
\[
                P_s=F(x)+b Q(x,y),\qquad F(x)\in U .
\]
Indeed \(\partial_{u_i}P_\beta
=\epsilon^{\beta-C_i}D_iP_\beta\) gives independence
of \(U\), and the \(K\)-Jacobian is symmetric.
If \(s=1\), the moving target is polynomial in \(x_*\)
modulo \(b\), where the star denotes the reduced motion.
This is excluded by the [bounded chamber argument](A_STRICT_ALTERNATE_FOLD.md),
§3, using \(v'\cdot b=0\). When \(x_*\) is constant the
same conclusion follows from uniqueness of the two
stationary shifts there. Thus \(s<1\) and
\(P_s(x_*,y_*)=0\).

We will also use the following elimination. If
\[
                   P_s=D z+B(t)
\]
on the plane for a constant nonzero vector \(D\in K\)
and independent affine coordinates \(z,t\), with \(t_*\)
varying and \(v'\cdot D=0\), this is again impossible.
Solve one scalar component of \(P_\beta=0\) with nonzero
slope in \(z\), after division by \(\epsilon^s\).
The constant linearization gives a lift with polynomial
coefficients in \(t\). Its value at \(t_\epsilon\)
differs from \(z_\epsilon\) by \(O(\epsilon^{1-s})\).
All \(z\)-derivatives of the projection modulo \(D\)
have order strictly above \(s\), so the lifted projection
differs by \(o(\epsilon)\). Since \(t_*\) varies,
every term below order one vanishes on that lift.
The remaining target is polynomial in \(t_*\) modulo
the fixed direction \(D\). This contradicts the same
bounded chamber argument. In this use, \(v'\cdot D=0\)
also follows directly by taking the order-\(s\)
conormal equation in the \(z\) direction: the discarded
radial component of the actual conormal is \(O(\epsilon)\)
and the full scaled Hessian has positive coefficient order.

## 2. Transferring the projected coefficient

The leading polynomial \(P_s\) must have a nonlinear
term. If it were affine, the reduced motion would lie in
its zero line in the plane, since \(P_s\) is nonzero,
depends only on the plane and vanishes at zero.
Taking a coordinate along that line and another transverse
to it gives the forbidden constant-slope elimination above.

Write \(P_C=\pi G(\epsilon^C X)\), \(m=\nu P_C\).
Regrading the nonlinear term of \(P_s\) and the actual
linear term shows
\[
       m\le s-2\Delta<1,\qquad
                  \nu(\epsilon^C\pi DG(0))\ge s-\Delta>m .
\]
These are exactly the hypotheses of the general
projected estimate. Consequently
\[
        2\delta\le m\le3\delta,\qquad
           [\epsilon^m]P_C=x^2 D(X),\qquad
           D\ \text{affine},\quad D(0)\ne0 .
\]
In particular the nonzero quadratic term gives
\(s\le m+2\Delta\), hence equality. Terms of degrees
at least three cost strictly more after regrading.
The only nonlinear term of \(P_s\) is therefore
\(x^2D(0)\).

If \(x_*\) varies, vanishing on the motion forces
\(F(x)=0\) identically. The \(b\)-component is then
\(a y+f(x)\), with constant \(a\ne0\) because its
quadratic term is nonzero. This is precisely the
forbidden elimination with \(t=x,\ z=y\). Thus
\(x_*=0\) and \(y_*\) varies.

The leading Hessian has rank one. Indeed it is nonzero
and it kills the span of \(U,\bar e\) since \(h>\rho\).
Since the first displacement derivative \(\bar e\)
lies in \(E\) and is perpendicular to \(e_x\), the image
of the Hessian is the radial line. This proves the
alignment assertion.

For completeness, at this stage one can strengthen the
form of \(P_s\) to
\[
                              P_s=x^2 D(0) .
\]
Its linear part must be \(x D_1\) by vanishing on
\(x=0\). Suppose \(D_1\ne0\). The exact projected
conormal at order \(s\) then kills \(D_1\).
Solve the scalar equation in §1 with variable \(x\)
at the simple root \(x=0\), with \(y\) free.
Although the residual polynomial now has a quadratic
term, its derivative in \(x\) at \(x=0\) has constant
nonzero chosen component. The polynomial lift still
exists, and replacing \(x_\epsilon\) still changes the
output modulo \(D_1\) by \(o(\epsilon)\). Its derivative
after this projection is \(o(\epsilon^s)\) along the
two arguments since both reduce to zero in \(x\).
This again contradicts the bounded chamber argument.

## 3. The common pin jet

The scalar induction of §1 of the general projected
estimate gives order at least \(\min(i\delta,m)\)
for every positive gradient degree \(i\) at scale \(C\).
In particular the quadratic gradient term costs at least
\(2\delta\), and the order-\(2\delta\) term of its
projection is either zero or \(x^2D(0)\), according as
\(m>2\delta\) or \(m=2\delta\). The cubic potential term
at this order is therefore a multiple of \(x^2\) times
a linear form. Integrate the \(K\)-gradient, with the only
undetermined cubic a multiple of \(x^3\). Likewise the
linear gradient term at order \(\delta\) comes only from
a multiple of \(x^2\) in the potential. Returning just
these derivatives to scale \(p\) gives (1).

For \(\gamma=\nu g(0)>p\), the angular potential at
order \(\delta\) in degrees at least two is at most
quadratic by the same induction and \(m\ge2\delta\).
Thus the boundedness condition in §5 of the
[weighted test with arbitrary scalar order](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md)
holds by its first-meeting proof. The conclusion of that
test for all \(\gamma>0\) is exactly the isolated growth
assertion of the theorem.
