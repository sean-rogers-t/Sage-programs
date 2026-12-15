# A maximal pin at the order of the radial Hessian

This is a project deduction in the
[adjusted angular chart](A_STRICT_CONTACT_ADJUSTED.md)
with \(n\ge7,\ c=1+\rho>1,\ j=0,\ \lambda(w)=0\).
Assume
\[
      p=\rho<C,\qquad
      a=\alpha=C-\rho>0,\qquad q\ge\alpha ,
\]
where \(a\) is the order of the nonconstant gradient variation
at scale \(C\). Thus \(q<1\). We prove two exclusions.

* The matrix \(M=\operatorname{res}(\epsilon^\rho D G(0))\)
  cannot have rank two.
* In rank one, \(2q-\alpha<1\) is necessary.

Here \(G=\nabla g,\ g(X)=\epsilon^A\Phi(s\exp X)\), with real
ordered coefficients as in the adjusted chart. No upper bound
on the central scalar order \(\gamma\) is required. The argument
below does not exclude rank one in the remaining range.

## 1. The first polynomial and its Hessian

Use the adjusted notation
\[
  D_i\log s=\epsilon^{C_i}u_i,\qquad
  \dot{\log s}=\sum a_i u_i+\epsilon^\rho e,\qquad
  D_*=\epsilon^q\dot{\ }-\sum_i \epsilon^{q-C_i}a_iD_i .
\]
All these derivations preserve orders, and \(D_*\log s=
\epsilon^\beta e\), where \(\beta=\rho+q\ge C\). Write
\(U=\langle\bar u_i\rangle\), with bars denoting residue,
and \(K=\lambda^\perp\). The adjusted derivative identities are
\[
       DG(0)e=\epsilon^{-\rho}(-A\lambda+o(1)),\qquad
       DG(0)u_i=O(\epsilon^{1-C_i}) .
\]
Consequently \(U\subset K\) by symmetry,
\(E_0=U^\perp\) in the sum-zero space has dimension two,
\(\bar e\in E_0\), and \(M\bar e=-A\lambda\), \(MU=0\).
In particular the only possible ranks are one and two. In
rank one \(M=\tau\lambda\lambda^t\) for \(\tau\ne0\), and
\(\lambda(\bar e)\ne0\).

Write
\[
       G(\epsilon^C X)=\lambda+\epsilon^\alpha\nabla H(X)
                                     +o(\epsilon^\alpha),
\]
with \(H\) having zero linear and constant terms.
Then \(H''(0)=M\) and \(\Delta H\) is constant, by multiplying
the radial Weyl equation by \(\epsilon^\rho\). Indeed the
leading drift times that factor depends only on the initial
maximal pin differences since \(C>p=\rho\). Its pairing is
with the constant leading gradient. The scalar term disappears.
Thus if \(d=\deg H\ge3\), its highest part is harmonic.

For use at a tied scale, the following two implications hold:
\[
 \lambda(X)\mid H\ \Longrightarrow\ \deg H\le3,\qquad
 \deg H\ge4\ \Longrightarrow\
    H_d\ \text{has the cycle support of the stationary test}.   \tag{1}
\]
In the second implication the range \(\gamma>\rho\) is
already impossible when \(q=\alpha\), the case in which we use
(1). In fact when \(\gamma\le\rho\) the
[large scalar cycle theorem](A_STRICT_CONTACT_CYCLE_FACTOR.md)
only requires \(C-\gamma\ge\alpha\) and \(C-p\ge\alpha/2\).
It gives the cycle support and excludes a factor \(\lambda(X)\)
in the top form. When \(\gamma>\rho\), measure orders in
\(\epsilon^\alpha\), take \(t=(C-\min(C,\gamma))/\alpha<1\)
and allow the usual generic recentering when \(t=0\).
The denominator entry orders are at least **one**, and
\(C/\alpha>1\) for the eigenvalue orders. In
[the quartic proof](A_STRICT_QUARTIC.md) the rank-one
perturbation uses entry orders at least \(1/2\), and the
active chord comparison for \(1/2\le t<1\) uses pair orders
strictly above \(2t\). Both apply here, with the first
gradient error at least order one in this normalization.
They exclude degree at least four except the possible
quartic (2) there at \(t=0\). That quartic is also excluded
by the mixed coefficient argument in §3 there since
\(\partial_w H=0\). Indeed spatial differentiation along
\(\dot{\log s}\) of the scaled gradient costs at least \(C\)
by radial differentiation and the scalar and Euler
corrections, strictly more than \(\alpha\).

## 2. Rank two

For \(\beta>C\), regrading from \(C\) gives
\[
          G(\epsilon^\beta X)=\lambda+\epsilon^q M X
                                                +o(\epsilon^q).
\]
Indeed a homogeneous piece of degree \(i\ge1\) in the
gradient variation has order at least
\(\alpha+i(q-\alpha)\) at scale \(\beta\).
Thus in the moving two-plane of the
[radial line proof](A_STRICT_CONTACT_RADIAL_LINE.md)
the initial potential is quadratic. Its Hessian is invertible
on \(E_0\) by rank two. The first two sections of that proof
apply directly. They use harmonicity only to obtain this
invertibility at the preceding stage. To recall the argument,
write \(E_0=\langle\lambda,b\rangle\) with \(b\) a unit
vector in \(K\). Correct the adjusted motion by angular
derivations of orders at least \(\beta-C_i>0\) to stay
in the frozen \(E_0\). Its reduced angular parameter velocity
is nonzero by the definition of \(q\). The linear equation
\(b\cdot M X=0\) defines a line, the conormal kills \(b\)
along the motion, and the lift of that equation has polynomial
coefficients on the line by constant linearization. This
gives a polynomial first angular output modulo \(b\), with
a moving conormal killing \(b\), since \(q>0\). The bounded
chamber argument excludes it.

Now let \(\beta=C\), so \(q=\alpha>0\). Write \(T\) for
the span of the slower normalized angular residues,
\(E=T^\perp,\ W=E\cap K\) and \(l\) for the multiplicity
of \(C\). The [quadric proof](A_STRICT_CONTACT_QUADRIC.md)
uses the corrected motions of \(D_*\) and of the \(l\)
fast angular columns, keeping the displacement in \(E\).
They have joint rank \(l+1\) there. The gradient \(\nabla H\)
is parallel to \(\lambda\) along that family, and zero along
the fixed-radial angular family, of rank \(l\) in \(W\).
These statements only use the velocity and normalization
identities. Differentiation in the slower directions makes
\(H\) independent of \(T\).

If \(\lambda(\bar e)=0\), the joint family fills \(W\).
In the coordinate \(x\) in the unit direction of \(\lambda\)
and \(Z\in W\), \(H\) is divisible by \(x\). By (1)
and the constant Laplacian, its form is
\[
             H=x Q(Z)+h x^2+b_3 x^3,\qquad
             Q(0)=0,\quad dQ(0)\ne0,\quad \deg Q\le2 .
\]
Indeed an \(x^2\) times a nonconstant linear form in \(Z\)
would give a nonzero linear term in \(Z\) in the Laplacian.
The nonzero differential follows from \(M\bar e=-A\lambda\).
The change from the quadric proof is precisely the term
\(h x^2\). It alters the implicit matrix in \(x,\xi\)
to
\[
                         \begin{pmatrix}2h&1\\1&0\end{pmatrix}.
\]
This is still constant with determinant \(-1\). Generic
recentering along \(W\) retains the form and allows the
same smooth level of \(Q\). The tangent mixed derivatives
on the level are unchanged. Therefore the polynomial output
formula (4) and conormal equation (5) there hold without
change. The subsequent chamber and bordered determinant
exclusions give a contradiction.

Finally let \(\lambda(\bar e)\ne0\). In the orthonormal
frame \((\lambda/\|\lambda\|,b)\) of \(E_0\) write
\[
                         M|_{E_0}=\begin{pmatrix}u&v\\v&z\end{pmatrix}.
\]
Rank two and \(M\bar e=-A\lambda\) imply \(z\ne0\) by
the inverse formula. Thus \(H_{ZZ}(0)\) has rank one,
precisely the Hessian condition used in §1 of the
[stationary divisor proof](A_STRICT_CONTACT_STATIONARY.md).
The irreducible joint hypersurface \(G_1=0\) divides
every \(Z\)-derivative of \(H\), since these derivatives
vanish there and some has nonzero \(Z\)-gradient at zero.
Its section at \(x=0\) through the origin is smooth there.
The angular family fills this component. If the component
were linear then \(H_{ZZ}\) there would have the same fixed
nonzero image line at general points. Every moving normal
would kill that line by the conormal equation, contrary
to strict curvature. Thus the section has degree at least
two. Its square divides the nonzero polynomial \(H(0,Z)\),
giving \(\deg H\ge4\). The rest of §§2–4 of the stationary
proof uses harmonicity only for squarefreeness of the top
part and the cycle support proved in (1). Both hold here,
so its exclusions apply. This proves the rank-two claim.

## 3. Rank one and a late quadratic variation

Suppose \(M=\tau\lambda\lambda^t\) with \(\tau\ne0\).
An important consequence is
\[
               D^3 H(0)[u,\cdot,\cdot]=0\quad (u\in U).        \tag{2}
\]
Indeed \(M\) is the same constant matrix along the reduced
fixed-radial angular family at scale \(C\). At a moved point
the rank-one identity with image \(\lambda\) still holds,
as an identity of the original angular coefficients. The
trace of its left side equals the trace at the old center
since \(\Delta H\) is constant, so the scalar multiplier
also stays fixed. Differentiation along the angular family
gives (2) for the fast normalized residues. One may take
all columns at once by using \(\epsilon^{C-C_i}D_i\)
in the displacement flows, with \(\epsilon\) fixed. These
derivations preserve orders, the displacements divided by
\(\epsilon^C\) have initial derivatives \(\bar u_i\),
and the same rank-one identity specializes along the
flows.

Take \(2q-\alpha\ge1\). Then \(q>\alpha\), hence
\(\beta>C\). Use \(b\), \(E_0\) and the corrected adjusted
motion of §2. In the frozen plane write
\(X=x\lambda/\|\lambda\|+y b\) and use the actual displacement
\(\epsilon^\beta X_\epsilon\). Its reduction \(X\)
has nonconstant \(x\) since \(\lambda(\bar e)\ne0\).
The projected first output \(\bar Y'\) has rank one by
the nonzero angular motion, and its point on \(M\) of
the [primary comparison](A_STRICT_ALTERNATE.md) is dominant
over \(\mathbb C\) by passage through the original generic
point. Here \(M\) as a target sheet is distinguished from
the rank-one matrix by context. Put
\[
                    P_\epsilon(X)=\pi G(\epsilon^\beta X),
                          \qquad \pi=\operatorname{pr}_K .
\]
Then \(P_\epsilon(X_\epsilon)=\epsilon(\bar Y'+o(1))\).
In all variables the reduction of the conormal relation is
available through order one:
\[
                   (v'_\epsilon)^t D_XG(\epsilon^\beta X_\epsilon)=0,
             \qquad v'_\epsilon=v'+o(1),\quad
                         \lambda\cdot v'_\epsilon=O(\epsilon).
\]
Here the \(X\)-derivative includes the scaling. In pairing
this derivative with the normal we may project it onto
\(K\) with error of order at least \(1+q\), since
the entire derivative has order at least \(q\).

By regrading, every nonlinear term of \(P_\epsilon\) has
order at least \(2q-\alpha\ge1\). At order one the only
possible nonlinear term is quadratic and takes values
parallel to \(b\) by (2). Let \(s\le1\) be the first order
of any coefficient of \(P_\epsilon\) in all variables,
using \(s=1\) if none occurs earlier. Its coefficient
\(P_s\) is invariant by \(U\). Indeed
\[
         \partial_{u_i}P_\epsilon
                           =\epsilon^{\beta-C_i}D_i P_\epsilon
\]
with \(D_i\) fixing \(\epsilon,X\) and acting on the
angular data. Its right side has order strictly greater
than \(s\). Moreover \(\partial_b P_s\) takes values in
\(\mathbb R b\), by symmetry of the Jacobian restricted
to \(K\) and invariance by \(U\), using the real coefficient
field in place of \(\mathbb R\) when necessary.

If \(s<1\) then \(P_s\) is linear, and \(P_s(X)=0\)
on the moving curve. Its \(U\)-part is linear in \(x\)
alone, hence zero. Thus \(P_s=b(\mu y+\nu x)\) with
\(\mu\ne0\), as \(x\) varies. The conormal gives
\(v'\cdot b=0\). Solve
\(b\cdot P_\epsilon(x,y)=0\) for \(y_0(x)\) at the
line \(\mu y+\nu x=0\) after dividing by \(\epsilon^s\).
The linearization is constant nonzero, so all coefficients
are polynomial in \(x\). The actual \(y_\epsilon\) differs
from \(y_0(x_\epsilon)\) by \(O(\epsilon^{1-s})\).
The \(U\)-part of \(P_\epsilon\) has derivatives of order
strictly above \(s\), so its value changes by \(o(\epsilon)\).
At the lifted argument no coefficient in this projection
below order one survives, since \(x\) is nonconstant.
Consequently \(\bar Y'\) is polynomial in \(x\) modulo
\(b\). The [bounded chamber proof](A_STRICT_ALTERNATE_FOLD.md),
§3, excludes this in the presence of \(v'\cdot b=0\).

If \(s=1\), (2) and the preceding calculation give
\[
               \bar Y'=P_1(X)=A_0+x A_1+Q(x,y)b ,
                       \qquad A_0,A_1\in U,\quad\deg Q\le2.
\]
If \(v'\cdot b=0\), use the same chamber exclusion.
Otherwise conormality gives \(Q_y=0\) on the moving
curve. If this derivative vanishes as a polynomial then
the output is polynomial in \(x\). Otherwise its linear
equation forces \(y\) affine in \(x\) since \(x\) varies.
In both cases this yields the impossible moving rational
curve in the reciprocal sheet by the primary top form.
Thus necessarily \(2q-\alpha<1\).
