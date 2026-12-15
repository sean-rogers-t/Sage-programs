# A transverse normal and a binary cubic on the adjusted radial flow

This project deduction is part of the
[second type A comparison](A_STRICT_SECOND_SESSION.md).
Use the real [adjusted chart](A_STRICT_CONTACT_ADJUSTED.md),
\(j=0,\ \lambda(w)=0,\ c=1+\rho>1\). We suppose
\[
     \rho\le p<C<1+\rho,\qquad
                \beta=\rho+q>C,\qquad q<1 .
\]
Here \(U\) is the span of normalized angular residues,
\(K=\lambda^\perp\), \(E=U^\perp\) in the sum-zero space.
Use orthonormal coordinates \(x,y\) on \(E\), with the first
axis \(e_x\) along \(\lambda\), the second \(e_y\in K\).
Suppose the moving conormal has \(v\notin U\) in residue.

**Lemma.** Let \(a<1\) be the first order of nonconstant
variation of \(G(\epsilon^C X)\), with polynomial coefficient
\(\nabla H(X)\). Its degree-three potential term at the
origin cannot be a nonzero binary harmonic cubic on \(E\).
No hypothesis on higher degrees of \(H\) is needed.

## The adjusted motion

Take the [one-parameter motion](A_STRICT_CONTACT_RADIAL_LINE.md)
at scale \(\beta\). Only the construction of the motion
is used from that proof.
Indeed
\[
 D_*=\epsilon^q\dot{\ }-\sum_i\epsilon^{q-C_i}a_i D_i
\]
preserves orders and has log velocity \(\epsilon^\beta e\),
where \(e\perp u_i\) and \(\bar e\ne0\).
Correct by angular motions with coefficients of order at
least \(\beta-C_i>0\) to keep displacement in the frozen
plane \(E\). The projection of the normalized angular frame
on the initial \(U\) is invertible in residue near the starting
point, which justifies the correction. The leading angular
parameter velocity is nonzero since \(q=\max(C_i-\nu a_i)\).
The new-to-old ratio of radial parameters has the form
\(r=1+\epsilon^q R\), with \(\bar R\) starting at zero
with nonzero derivative. Here \(q>0\).

Write \((x_\epsilon,y_\epsilon)\) for the displacement
divided by \(\epsilon^\beta\), and \((x_*,y_*)\)
for its residue. The latter has velocity \(\bar e\)
at zero, hence is nonconstant. Put
\[
    B(X)=G(\epsilon^\beta X),\qquad M=D_X B.
\]
The notation here refers to the gradient and its Jacobian.
On the flow
\[
 B=r^{-A}(\lambda+\epsilon rY'+O(\epsilon^2)).
\]
In particular \(\epsilon^{-1}\pi B\) is integral on this
motion, with residue a nonconstant \(\bar Y'\in M_{\rm ang}\),
where \(\pi\) is projection to \(K\) and \(M_{\rm ang}\)
is the marked reciprocal hypersurface. This follows from the
injectivity of the first angular differential. The general
point of \(M_{\rm ang}\) occurs over the constants
\(\mathbb C\), since we started with general angular
parameters. Thus the residue cannot be rationally
parametrized by one variable over the angular coefficient
field, by the [moving differential](A_STRICT_ALTERNATE.md).

## The Jacobian on the motion

Put \(h=-\nu DG(0)\). By the
[scale estimates](A_STRICT_CHANGE_SCALE.md),
\(\rho\le h\le p\), so
\[
            0<\tau=\beta-h\le q .
\]
At the origin and at every formal point of the motion the
Jacobian \(M\) has order \(\tau\), with leading matrix on
the \(xx\) entry alone. We justify the more precise estimates
\[
  M_{Kx}/M_{xx}=O(\epsilon^{1-q}),\qquad
   M_{KK}-M_{Kx}M_{xK}/M_{xx}=o(\epsilon).                  \tag{1}
\]

Use the moved normalized angular velocities and the moved
exact conormal. Their projections to \(K\) form a basis in
residue by \(v\notin U\). The \(x\) components of these
vectors are \(O(\epsilon^{1-q})\). For the angular columns
this follows from symmetry and
\[
    DG(0)e=\epsilon^{-\rho}(-A\lambda+O(\epsilon^{1-q})),
          \qquad DG(0)u_i=O(\epsilon^{1-C_i}).
\]
Indeed \(1+\rho-C_i>1-q\). These are the adjusted
equations before displacement, and hold identically at the
moved points with their own scale. The moved conormal has
\(x\) component \(O(\epsilon)\). Changes of scale by \(r\)
only give unit factors in the actual bounds.

Thus in the fixed splitting \(\langle e_x\rangle\oplus K\)
there is a graph with slope \(s=O(\epsilon^{1-q})\)
from \(K\) to the first axis on which \(M\) takes values
of order at least \(1+\beta-C>1\). In particular the
order-\(\tau\) coefficient has only the \(xx\) entry,
which is nonzero. The first block row gives
\(M_{xx}s+M_{xK}=o(\epsilon)\), and the second gives
\(M_{Kx}s+M_{KK}=o(\epsilon)\).
Solving the first and substituting in the second proves (1).

Let \(F\) be the asserted binary harmonic cubic. At the scale
\(\beta\) the first nonlinear term of \(B\) is
\(\epsilon^\eta\nabla F\), where
\[
                         \eta=a+2(\beta-C).
\]
This follows by regrading, since every higher degree
gains strictly more. Necessarily \(\eta>\tau\). Otherwise
subtract \(M(0)\) from \(M\) on the motion and take the
order-\(\eta\) coefficient. The resulting binary Hessian
of \(F\) at \((x_*,y_*)\) has only a possible \(xx\)
entry. A real nonzero harmonic binary cubic has trace-free
invertible Hessian away from zero on the real plane,
as follows by writing it as the real part of a multiple
of \((x+\mathrm i y)^3\). This contradicts nonconstant
displacement.

## The radial coordinate of the output

Take a new coordinate
\[
              t=\epsilon^{-q}(B_x-\|\lambda\|).
\]
Subscripts on \(B\) denote components. On the motion
\(t_*=\bar t=-A\|\lambda\|\bar R\) has nonzero
derivative. In the fixed plane solve for \(x=x_\epsilon(t,y)\).
Indeed after division of the equation by \(\epsilon^\tau\)
its reduced left side is a nonzero constant times \(x\),
and the desired right side is integral. The solution
has polynomial coefficients order by order by constant
linearization. The actual displacement uses this solution
by uniqueness. Define
\[
                  P(t,y)=\pi B(x_\epsilon(t,y),y).
\]
The chain rule gives
\[
      P_t=\epsilon^q M_{Kx}/M_{xx},\qquad
      P_y=M_{Ky}-M_{Kx}M_{xy}/M_{xx}.
\]
Here the second formula is one column of the full
complement in (1). Therefore **on the motion**
\(P_t=O(\epsilon),\ P_y=o(\epsilon)\).
The first possible nonconstant term in \(P_t\) has order
\(\ell=q+\eta-\tau\). At that order it is
\[
        \frac{F_{xy}(x_0(t,y),y)}{m_0}\, e_y,\qquad
              m_0=\operatorname{res}\epsilon^{-\tau}M_{xx}(0),
\]
where \(x_0=t/m_0\) for \(\tau=q\), and \(x_0=0\)
otherwise. Indeed expand the ratio using \(\eta>\tau\)
and (1) at the origin. The contribution from varying the
denominator is of higher order by \(1-q>0\). Purely
constant terms in \(P_t\) begin at order at least one.
On the motion we also have
\[
 P_y(t,y_\epsilon)-\big(M_{Ky}(0)-
            M_{Kx}(0)M_{xy}(0)/M_{xx}(0)\big)
    =\epsilon^\eta\big(F_{yy}(x_*,y_*) e_y+o(1)\big),
                                                               \tag{2}
\]
with \(t\) here evaluated on the motion. Each changed
term from the product in the complement has a factor
of positive order in addition to \(\epsilon^\eta\),
by the initial tilt estimate and \(\eta>\tau\).

If \(\tau=q\), then \(\ell=\eta\). For \(\eta<1\)
both \(F_{xy},F_{yy}\) vanish on the reduced displacement,
by (1)–(2), impossible. At \(\eta=1\), \(F_{yy}=0\)
there, so the displacement lies on a fixed line and
\(y_*\) is linear in \(t_*\) since \(x_*=t_*/m_0\)
varies. Thus the residue of \(\epsilon^{-1}P_t\) is
affine in \(t_*\) on the motion. At \(\eta>1\)
that residue is constant. Since \(P_y=o(\epsilon)\)
there, the differential of the reduced angular target
is this residue times \(dt_*\).
Integration gives a polynomial parametrization in \(t_*\),
contradicting the moving differential.

If \(\tau<q\), then \(x_*=0\) and \(y_*\) is nonconstant.
When \(F_{yy}(0,y)\ne0\) as a polynomial, (2) forces
\(\eta>1\), hence \(\ell>1\). Whenever \(\ell>1\) the
preceding integration gives the same contradiction.
We must therefore have \(F_{yy}(0,y)=0\) identically.
Harmonicity of the cubic now gives \(F_{xy}(0,y)=c_0 y\)
with \(c_0\ne0\). The bound on \(P_t\) then forces
\(\ell\ge1\), so only equality remains.

At \(\ell=1\) the coefficients of \(P\) below order one
are independent of \(t\) as polynomials, by the expansion of
\(P_t\). They vanish successively since \(y_*\) is
nonconstant and \(P=O(\epsilon)\) on the motion.
The order-one vector polynomial is
\[
              P_1(t,y)=D(y)+t(d_0+c_0 y e_y/m_0)
\]
with \(d_0\) constant. The condition \(P_y=o(\epsilon)\)
implies \(D'(y_*)+c_0 t_* e_y/m_0=0\).
Thus \(t_*\) is polynomial in \(y_*\), giving the
excluded parametrization once more. This proves the lemma.
