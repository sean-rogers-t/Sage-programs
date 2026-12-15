# Following the single unscaled adjusted velocity in its two-plane

Work in the [binary chart](A_STRICT_CONTACT_BINARY.md) of the
strict type A comparison, \(n\ge5\), with
\[
           c=1+\rho>1,\qquad j=0,\qquad \lambda(w)=0,
       \qquad p<\rho,\qquad C<\beta=\rho+q,\quad 0\le q<1 .
\]
Let \(U\subset K=\lambda^\perp\) be the span of all normalized
angular residues. Use the fixed two-plane \(E=U^\perp\)
in the sum-zero space. It contains \(\lambda\). Choose
a unit vector \(b\) in \(E\cap K\).

**Theorem.** There is no such competitor when \(q>0\).
This proof uses the [binary cubic exclusion](A_STRICT_ALTERNATE_BINARY.md)
when the central scalar order \(\gamma\le\rho\).
It also records the explicit residual formula when \(q=0\).

## A one-parameter moving family

Use the adjusted derivative \(D_*\) of the binary proof.
Add angular derivatives to keep the moving log point
in the affine plane parallel to the frozen \(E\).
The required coefficients on \(D_i\) have order at least
\(\beta-C_i>0\) by projecting the normalized angular frame
onto the initial \(U\). The resulting derivation preserves
orders and the corrected velocity has order at least
\(\beta\). Its scaled projection at the initial point
is \(\bar e\ne0\). Its angular parameter velocity in
residue is nonzero because
\(q=\max_i(C_i-\nu a_i)\) and the \(D_i\) are obtained
by an integral invertible angular change of frame.

On the formal flow write the actual log displacement as
\(\epsilon^\beta X_\epsilon\), with \(X_\epsilon\in E\),
and denote the new-to-old parameter ratio by \(r\).
When \(q>0\), \(r=1+O(\epsilon^q)\), and when \(q=0\)
it has nonzero residue \(\tau\) with value one and
derivative one at the origin. The first marked angular
output \(\bar Y'\) has rank one since the angular parameter
velocity is nonzero and the marked angular differential
is injective. Denote the residue of \(X_\epsilon\) by \(X\).
It also has rank one. Put
\[
       W_\epsilon(X)=\epsilon^{-q}(G(\epsilon^\beta X)-\lambda).
\]
The full series has integral coefficients, polynomial
order by order, with residue \(\nabla H_\beta(X)\) in \(E\).
On the actual family
\[
 G(\epsilon^\beta X_\epsilon)
   = r^{-A}\lambda+\epsilon r^{1-A}Y'_\epsilon+O(\epsilon^2).
\]
Thus
\[
             \partial_b H_\beta(X)=0,\qquad
   b\cdot W_\epsilon(X_\epsilon)=O(\epsilon^{1-q}) .           \tag{1}
\]
Furthermore \(D^2H_\beta(X)\operatorname{pr}_E v'=0\)
by the actual conormal. The Hessian is invertible on \(E\)
at zero by the binary proof and hence also at the general
moving point. Thus the marked normal \(v'\) kills \(b\)
identically on this family.

## Polynomial elimination along a line

Suppose \(H_\beta\) is quadratic. Then (1) defines a
line \(S\) since the Hessian on \(E\) is invertible.
Choose a constant vector \(b_0\in E\) such that
\(\mathrm d(\partial_b H_\beta)b_0=1\).
Use coordinates \(Z+\xi b_0\) with \(Z\in S\).
The equation
\(b\cdot W_\epsilon(Z+\xi b_0)=0\) has a unique
small lift \(\xi_0(Z)\) with coefficients polynomial on
the line by the constant unit Jacobian. The actual
\(\xi\) differs by \(O(\epsilon^{1-q})\) at its own
parameter \(Z_\epsilon\), by (1). Since the order-zero
part of \(W_\epsilon\) lands in \(E\), **all** spatial
derivatives of \(\operatorname{pr}_U W_\epsilon\) have
strictly positive order. Therefore replacing the actual
\(\xi\) by the lift changes this projection only by
\(o(\epsilon^{1-q})\). The projection evaluated at the
lift has no lower coefficient than order \(1-q\), since
any first nonzero coefficient there would survive on the
dominant reduced line. Denote its coefficient at order
\(1-q\) by \(P(Z)\), a polynomial on \(S\). This proves
\[
               \bar Y'=r_0^{A-1}P(Z)+t b,\qquad
               v'\cdot b=0,\qquad r_0=\operatorname{res}r ,
 \tag{2}
\]
where the scalar \(t\) need not be known. The projections
in this argument are onto the **frozen residue** spaces,
not the varying series-level angular span.

For \(q>0\), \(r_0=1\). The bounded real chamber argument
of [the angular contact proof](A_STRICT_ALTERNATE_FOLD.md), §3,
applies directly. The projected target has polynomial
part in the line parameter, a fixed slope \(b\ne0\)
in \(K\), and the moving normal kills \(b\).
The marked reciprocal letters thus have both stationary
equations and the fixed product required there. The rank
one formal family supplies the general line parameter,
and the negative definite two-parameter Jacobian gives
the same real analytic lift after generic specialization.
The chamber argument forces a constant projected output,
contrary to rank one.

When \(q=0\), in the quadratic case let
\(M=D^2H_\beta|_E\). Then
\[
             Z=(\tau^{-A}-1)M^{-1}\lambda .
\]
Consequently the form given by this calculation is
\(\bar Y'=\tau^{A-1}P_0(\tau^{-A})+t b\), with \(P_0\)
polynomial. A nonconstant radial factor cannot be
discarded when applying a chamber test.

## Why the cubic cannot occur for positive \(q\)

By the binary proof only a quadratic or cubic is possible.
If \(\gamma\le\rho\), use
[the crossing-pair cubic theorem](A_STRICT_ALTERNATE_BINARY.md)
directly at scale \(\beta\). For \(\gamma>\rho\), a cubic
of the binary potential would give a nonzero angular
degree-three scalar coefficient at order
\(q-2(\beta-C)\) in the gradient variation convention.
Thus the angular order \(a\) would satisfy
\[
                    a\le q-2(\beta-C)<C-\rho .
\]
The uniform consequence of
[the angular triple argument](A_STRICT_CONTACT_SINGULAR.md)
excludes this because \(2p<2\rho<\rho+\gamma\).
This proves the theorem.

Equivalently, once the quadratic case has been excluded
by the chamber argument the same triple test eliminates
all \(2p\le\rho+\gamma\) at \(q>0\). The separate
crossing-pair cubic theorem is needed here only when
\(2p>\rho+\gamma\). For \(q=0\), those same two cubic
tests also exclude a cubic. Use the crossing-pair theorem
at \(\gamma<\rho=\beta\), and the angular triple test at
\(\gamma\ge\rho\). The surviving issue in this note is
then precisely the radial factor of (2).
