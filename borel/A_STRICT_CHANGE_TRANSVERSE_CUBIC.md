# The cubic transition on a transverse radial motion

Continue the [partial Legendre argument](A_STRICT_CHANGE_LEGENDRE.md)
for a real competing family in the strict type A calculation,
\(n\ge7,\ \lambda\cdot w=0,\ j=0,\ c=1+\rho>1\).
Assume
\[
            \rho<h<p<C<\beta=\rho+q,\quad q<1,\qquad
             l=\beta-h\ge2\tau,\quad\tau=\beta-p.
\]
As before \(K=\lambda^\perp\) in the sum-zero space,
\(U\subset K\) is the span of the normalized fixed-radial
angular columns in residue, and \(v\) is the leading
marked normal. These are project deductions.

**Theorem.** If \(v\notin U\), then \(l>2\tau\).
In that remaining range the actual Taylor polynomial in
unscaled displacement \(D\), through degree three and
rescaled in the pin order \(p\), is integral with residue
\[
  \operatorname{res}\left[
       \epsilon^{-p}(g(\epsilon^p D)-g(0))
                       \right]_{\le3}
           = L(D)+\frac{a}{6}L(D)^3,\quad
             L=\lambda\cdot D,\quad a>0 .                     \tag{1}
\]
Only the jet is asserted to have this reduction.
Furthermore \(w\) is constant on the active slots
\(\lambda_i\ne0\).

## 1. The first cubic

Assume \(v\notin U\) and put
\(e_x=\lambda/\|\lambda\|\), \(b\) a unit vector in
\(K\cap U^\perp\), \(X=x e_x+Z\) with \(Z\in K\),
\(y=b\cdot Z\). Set \(B(X)=G(\epsilon^\beta X)\).
At the center the Hessian \(\partial_X B\) has order
\(l\), with leading matrix \(\theta e_xe_x^t\),
\(\theta\ne0\). The argument is the same as in §2
of the partial Legendre proof, since \(h>\rho\)
and \(U,v\) span \(K\). The corrected adjusted
motion stays in the frozen plane \(\langle e_x,b\rangle\)
and has nonconstant \(y_*\) in residue. Its first
displacement is a nonzero multiple of \(b\), since
the adjusted velocity \(\bar e\) is killed by the
leading Hessian. The original gradient on the motion
is \(\lambda+O(\epsilon^q)\). We will use
\(2\tau\le l<q<1\).

The first order of the nonconstant variation of \(B\)
is exactly \(2\tau\). As before the first coefficient
is a polynomial gradient depending only on \(x,y\).
An earlier term would have harmonic potential by the
scaled trace equation. The constant trace first occurs
at order \(l\), the drift variation begins at \(2\tau\),
and the drift itself multiplying the gradient variation
has positive order \(\tau\). Such a gradient would vanish
on the moving curve, contradicting harmonic squarefreeness.
The first order is positive by boundedness at scale \(C\)
and regrading. If the variation began later than
\(2\tau\), the scaled trace equation at order \(2\tau\)
would have a nonzero linear term on its right side alone.
Indeed the leading derivative of the drift times
\(\lambda\) is proportional to \(L_d\lambda\), where
\(L_d\) is the positive Laplacian of the maximal pin
clusters as in §1 of the partial Legendre proof, so
it is nonzero by pairing with \(\lambda\).

Thus the first coefficient \(\nabla H\), with \(H(0)=0\),
has potential of affine Laplacian with nonzero linear part.
It must vanish on the moving curve. In higher degree
than three the highest part of \(H\) would be harmonic
with a repeated real factor, impossible. Hence \(\deg H=3\).
The irreducible equation of the moving curve divides
\(H\) twice, so the curve is a line. Its tangent at
the origin is the \(y\)-axis. Consequently
\[
          H=\tfrac12 x^2(D(y)+c_3 x),\qquad
                 D(y)=\theta_0+c_1 y,                        \tag{2}
\]
where \(\theta_0=\theta\) if \(l=2\tau\), zero otherwise.

If \(l>2\tau\), at each formal point of the motion the
actual Hessian still has order \(l\) since the change
of scale is a unit and the order holds at general angular
parameters. Therefore \(H''(0,y_*)=0\), forcing \(c_1=0\).
The cubic in (2) becomes \(a L^3/6\).
For its coefficient the differentiated radial equation
at order \(2\tau\) gives
\[
                a\|\lambda\|^2\lambda=2L_d\lambda,
\]
so \(a>0\). Regrading just the first three Taylor
coefficients back from \(\beta\) to \(p\) proves (1).
The scaled fourth derivative has strictly larger order
than \(2\tau\) at scale \(\beta\), hence
\(\nu D^4g(0)>-3p-\tau\).
In particular every active slot has a maximal pin partner
by the nonzero eigenvalue.

## 2. The equality case and its radial inversion

Suppose \(l=2\tau\), so \(\theta_0=\theta\ne0\).
Write \(\ell=\|\lambda\|\) and \(B_x=e_x\cdot B\).
As in the partial Legendre proof solve
\(B_x=\ell+\epsilon^q t\) for \(x=\xi(Z,t)=o(1)\).
After division by \(\epsilon^l\) the derivative at
\(x=0\) in residue is \(D(y)\). It is a unit near the
initial point and a nonzero polynomial on the line.
The lifted coefficients belong to
\[
                 \mathcal L[Z,t,1/D(y)]
\]
over the angular coefficient field \(\mathcal L\).
Thus one may solve coefficient by coefficient equally
well with rational functions of \(y\). On the motion
\(t_*\) is nonconstant by the radial output variation,
and \(x_*=0\), so this is the actual solution.

Set \(P(Z,t)=\pi_K B(\xi e_x+Z)\) and let \(s\) denote
its first coefficient order capped by one. We use the
following facts from §§2 and 4 of the partial Legendre argument:
\[
 \begin{split}
      & q<s\le1,\qquad P_s=A_0(t)+b f(y,t),\quad A_0(t)\in U,\\
      & P(y_\epsilon b,t_\epsilon)=
                   \epsilon(\bar Y'+o(1)),\qquad
             P_t=O(\epsilon),\quad P_Z=o(\epsilon)
                           \quad\text{on the motion}.          \tag{3}
 \end{split}
\]
To check their use with this denominator, the projection
has order strictly above \(l\) because (2) has zero
\(K\)-gradient at \(x=0\). Its leading coefficient is
independent of \(U\) by the exact fixed-\(t\) angular
identity. A function there independent of \(y\) is
polynomial in \(t\) by evaluating at \(y=0\). Symmetry
and \(P_t=-\epsilon^q\nabla_Z\xi\) hold identically
as before, so \(s\le q\) would give a nonzero function
of \(y\) alone vanishing at a nonconstant \(y_*\).
The basis estimate at the moving points uses only the
order \(l<q\) of \(M_{xx}\) and the independent
projections of the actual angular and conormal columns.
It gives \(P_t=O(\epsilon)\) and \(P_Z=o(\epsilon)\).
For the latter, the Schur complement in (3) of that
proof takes each projected basis column to its original
\(K\)-image minus its \(x\)-image times \(M_{Kx}/M_{xx}\).
Both original images have order strictly above one.
All rational substitutions near the initial formal point
are legitimate by \(D(0)\ne0\).

If \(c_1=0\), use (11) in the partial Legendre proof.
The derivation there requires \(r=q-l>0\) and
\(r+2\tau-l>0\) for the error from differentiating
\(\xi\). Both hold also at \(l=2\tau\).
The argument needs only that \(\xi=o(1)\), the denominator
of the radial equation has constant nonzero residue
\(\theta\), and (3) holds. These are satisfied when
\(c_1=0\), so the same rational or quadratic recovery
excludes this case.

Suppose \(c_1\ne0\). Differentiating the radial inversion gives
\[
  \xi_t=\epsilon^{q-l}(1/D(y)+o(1)),\qquad
  P_{tt}=\epsilon^{2q-l}\left(\frac{c_1 b}{D(y)^2}+o(1)\right).
                                                               \tag{4}
\]
Consequently \(s\le2q-l\), and \(f\) has degree at most
two in \(t\). If \(s<1\), (3) gives \(A_0=0,\ f=f_t=0\)
on the reduced curve, so \(f\) must be quadratic in \(t\).
Solve the actual \(b\cdot P_t=0\) over the rational
functions of \(y\) as in §4 of the partial Legendre proof.
The leading derivative after division by \(\epsilon^s\)
is the unit \(c_1/D(y)^2\), so the unique lift differs
from \(t_\epsilon\) at the actual \(y_\epsilon\) by
\(O(\epsilon^{1-s})\) by (3). This changes \(P\)
by \(o(\epsilon)\). Thus the first marked output is
rational in \(y_*\), contradicting the projective differential.
If \(s=1<2q-l\), then \(f\) is affine in \(t\), and
\(f_y=0\) on the reduced curve gives either rational
\(t_*\) in \(y_*\), or \(f\) independent of \(y\).
In the second case the marked motion is rational in
\(t_*\). Both are impossible.

## 3. Clearing the affine denominator at the transition

It remains to handle \(s=1=2q-l\). Then
\(\xi_Z=O(\epsilon^{1-q})=O(\epsilon^{q-l})\)
coefficientwise by \(P_t=-\epsilon^q\nabla_Z\xi\).
Also \(\xi(0,t)=O(\epsilon^{q-l})\) by inversion at
\(Z=0\), using \(B_x(0)-\ell=O(\epsilon)\).
Hence \(\xi=O(\epsilon^{q-l})\) as a series in all
variables. Indeed any earlier coefficient would have
all \(Z\)-partials zero and vanish at \(Z=0\).
The original equation for \(B_x\) now shows that
\[
       B_x(0,Z)=\ell+\epsilon^q(A(Z)+o(1)),\qquad
       \xi=\epsilon^{q-l}\left(\frac{t-A(Z)}{D(y)}+o(1)\right)
\]
with \(A\) polynomial. Use the potential
\[
       \mathcal H(x,Z,t)=\epsilon^{-\beta}
             (g(\epsilon^\beta(xe_x+Z))-g(0))-(\ell+\epsilon^q t)x .
\]
At \(x=\xi\) its \(x\)-derivative vanishes and its
\(Z\)-gradient equals \(P\), also after substituting.
Taylor expansion through order one gives
\[
 \mathcal H(\xi,Z,t)=
        \mathcal H(0,Z,t)
         -\epsilon\frac{(t-A(Z))^2}{2D(y)}+o(\epsilon).
\]
Indeed \(q+(q-l)=l+2(q-l)=1\), while the cubic and
higher terms use coefficients of order at least \(l\).
Let \(E(Z)\) be the order-one coefficient of
\(\mathcal H(0,Z,t)\), a polynomial independent of \(t\).
Restricting to \(Z=yb\) gives
\[
      f(y,t)=\partial_y
         \left(E(yb)-\frac{(t-A(yb))^2}{2D(y)}\right).
\]
Divide \(A(yb)=a_0+D(y)A_1(y)\) with \(a_0\) constant
and \(A_1\) polynomial. Then
\[
     f(y,t)=p_0(y)+t p_1(y)+
                    \frac{c_1(t-a_0)^2}{2D(y)^2}
\]
for polynomials \(p_0,p_1\). On the reduced curve the
equation \(f_y=0\) from (3) reads
\[
           (t-a_0)^2=\frac{D(y)^3}{c_1^2}
                            (p'_0(y)+t p'_1(y)).
\]
This is monic quadratic in \(t\) over \(\mathcal L[y]\).
Further, it makes \(f\) polynomial in \(y,t\) there.
Thus the entire marked output is integral over the line
in an extension of degree at most two, impossible by
the [quadratic unit argument](A_STRICT_ALTERNATE_RADIAL.md)
as detailed in §5 of the partial Legendre proof.
This concludes the exclusion of \(l=2\tau\).

## 4. A weighted test with unrestricted central scalar order

Now \(l>2\tau\). We prove that \(w\) is constant on the
active letters. This argument works also if the scalar
is zero at the center. The improvement over the first
[weighted test](A_STRICT_DEFORM_PIN.md) is to apply its
exact determinant identities at scale \(\beta\) and project
the derivative to \(K\).

Write \(\gamma=\nu g(0)>0\), allowing infinity. The
positivity follows from \(\lambda\cdot w=0\) and the
scalar radial identity. If \(\gamma\ge\beta\), move the
center first by \(\epsilon^\beta X_0\) with generic constant
\(X_0\). This makes the scalar order \(\beta\), by the
leading linear variation of the scalar, and the same
maximal pins have the same offsets since \(\beta>p\).
The displaced letters still have growth \(w\).
Without that move use \(X_0=0\).
Put
\[
       u=\epsilon^\beta/g(\epsilon^\beta X_0),\qquad
              t=\nu u=\beta-\min(\gamma,\beta)\in[0,\beta).
\]
This \(t\) is an order, unrelated to the variable of §§2–3.
Let \(D_N,D_R\) be the Weyl numerator and denominator
normalized to value one at the new center, in independent
displacements \(X\) at scale \(\epsilon^\beta\).
Their ratio is \(1+uJ(X)\), where
\[
   J(X)=\epsilon^{-\beta}\big(
      g(\epsilon^\beta(X_0+X))-g(\epsilon^\beta X_0)\big).
\]
At zero its first derivative is \(\lambda+O(\epsilon^{2\tau})\),
its second is \(O(\epsilon^{2\tau})\), and its third is
\(\epsilon^{2\tau}(a\lambda^{\otimes3}+o(1))\), by §1.

Use (1)–(3) of the weighted test with \(p\) there replaced
by the displacement scale \(\beta\) and \(F=W\), the
negative diagonal log velocities of the new center.
Write \(\Delta_F=\sum_i F_{ii}\partial_i^2\).
The reference diagonal entries have orders at least
\(\tau\) and the pair products at least \(2\tau\) by
the Vandermonde formula. The corresponding numerator
bounds are \(m=\min(t,\tau)\) and \(2m\) by the first
and mixed second log derivatives of \(1+uJ\).
For either matrix \(\mathcal B\), the commutator
\(\mathcal R=\mathcal B^2 W-\mathcal B W\mathcal B\)
has entry orders at least the corresponding entry orders
of \(\mathcal B\) plus \(\beta\). Thus the diagonal of
\(\mathcal B\mathcal R\) has order at least \(\beta+2m\),
using the pair products. The weighted identity now gives
\[
   \frac1u\nabla\left(\frac{\Delta_F D_N}{D_N}
                           -\frac{\Delta_F D_R}{D_R}\right)(0)
                   =O(\epsilon^{\beta+2m-t})=o(\epsilon^{2\tau}).
\]
For \(t\ge\tau\) the strict gain is \(\beta-t>0\);
for \(t<\tau\) it follows from \(\beta>2\tau\).

The left side equals the gradient at zero of
\[
 \frac{\Delta_F J+2\langle F\nabla\log D_R,\nabla J\rangle}
      {1+uJ}.
\]
Project to \(K\). The derivative of the denominator gives
only higher order, since \(\pi_K\nabla J=O(\epsilon^{2\tau})\)
and the displayed numerator has order at least \(\tau\).
The \(\nabla\Delta_F J\) term at order \(2\tau\) is parallel
to \(\lambda\), and the product involving \(J''\)
and \(\nabla\log D_R\) is of order at least \(3\tau\).
Finally the Hessian of \(\log D_R\) at order \(2\tau\)
is \(-L_d\). It commutes with the reduced diagonal
\(\overline W\) since each maximal pin cluster has one
growth. This gives
\[
         \pi_K\overline W L_d\lambda=0,\qquad
         \pi_K\overline W\lambda=0
\]
by §1. The common-translation component of
\(\overline W\lambda\) is zero by \(\lambda\cdot w=0\).
Thus \(w\) is constant on the active letters. Since it
is nonconstant on all letters, exactly one slot is
omitted and its growth differs. This proves the theorem.

The [isolated growth proof](A_STRICT_DEFORM_DRIFT.md)
treats precisely the residual jet (1), with the positive
pin eigenvalue, the fourth-derivative bound and the growth
pattern just proved. Subject to that calculation the
transverse normal is excluded also at \(l>2\tau\).

## Exact controls

Run the [deterministic controls](tools/check_a_strict_change_legendre.py)
with

    python -B tools/check_a_strict_change_legendre.py

These verify the Schur and second-derivative formulas by
direct differentiation in three variables, test six
critical denominators including the last divisibility
identity, compare both derivatives of the pin sum with
the block matrices for sizes three through eight, and
check the Euler combination in the [lower Hessian
proof](A_STRICT_CHANGE_TRANSVERSE.md) on 36 harmonic binary
forms including 12 with a vertical direction. A finite
order grid checks 24,120 elimination and 43,152 weighted
commutator inequalities. These test the algebraic steps,
independently of the formal motion and the geometric
exclusions.

## 5. A version for a nonzero pin Hessian

A related use of §4 is the jet (1) of the
[augmented angular argument](A_STRICT_SECOND_AUGMENT.md).
Let its pin-order Taylor terms through degree three be
\[
       L+\frac k2 L^2+\frac12 L^2 B_1(X)
\]
in residue, with \(B_1\) linear and \(k\) unrestricted.
For this paragraph assume the same moving gradient at the
original center, nonconstant growth \(w\), positive maximal
pin order \(p\), and \(\gamma=\nu g(0)>0\), allowing infinity.

**Claim.** This jet forces \(w\) constant on the active
slots provided either \(\gamma\le p\), or the full
pin-scale gradient has bounded coefficients. In the latter
case we need no bound on \(\gamma\).

For \(\gamma\le p\), apply the
[original weighted pin argument](A_STRICT_DEFORM_PIN.md)
through its variance conclusion; only these jet and
central scalar hypotheses were used there. Otherwise choose
\(0<\eta<\min(1,p)\) and take displacement scale
\(b_0=p+\eta\). Recenter at a generic displacement
at this scale if \(\gamma\ge b_0\).
Boundedness of the full gradient at order \(p\)
makes every gradient degree \(i\) have coefficient
order at least \(i\eta\) at this finer scale. Hence
for the normalized difference \(J(X)\) of §4 with
\(\beta\) replaced by \(b_0\) we have at the new center
\[
 \begin{split}
     & \nabla J=\lambda+O(\epsilon^\eta),\qquad
                \pi_K\nabla J=o(\epsilon^\eta),\\
     & J''=\epsilon^\eta(k\lambda\lambda^t+o(1)),\\
     & J'''=\epsilon^{2\eta}
                      (D^3(\tfrac12 L^2 B_1)+o(1)).
 \end{split}
\]
In particular the leading gradient shift is parallel
to \(\lambda\). This is why a nonzero \(k\) is allowed.

Use §4 with \(\tau=\eta,\ \beta=b_0\), first for \(W\)
and then for \(W^2\). The pair products still have order
at least \(2m\) since \(uJ''\) has order at least \(t+\eta\).
For \(W^2\), formula (3) in the original weighted argument
gives the same diagonal estimate. Thus the divided gradient
is \(o(\epsilon^{2\eta})\), using \(2\eta<b_0\).
In its \(K\)-projection the differentiated denominator
contributes \(o(\epsilon^{2\eta})\) since the numerator
is \(O(\epsilon^\eta)\) and \(\pi_K\nabla J=o(\epsilon^\eta)\).
The product involving \(J''\) and \(\nabla\log D_R\)
has leading term parallel to \(\lambda\). The remaining
identity, including the ordinary radial one, is
\[
         \pi_K\{S_f B_1^\sharp-2 F_0 L_d\lambda\}=0,\qquad
            S_f=\sum_i f_i\lambda_i^2,\quad
            F_0=\operatorname{diag}(f_i),\quad
             f_i=1,\ w_i,\ w_i^2 ,
\]
where \(B_1^\sharp\) is the vector of the linear form.
Every vector inside the braces has zero coordinate sum:
common-translation invariance gives this for \(B_1^\sharp\),
and each \(F_0\) is constant on pin clusters. Subtracting
the first identity times \(S_f/S_1\) gives exactly the
cluster sign test (6) of the original calculation.
Its variance argument yields the claim.

For the application with \(\gamma>p\), full pin-scale
boundedness follows if the potential at order \(C-p\)
in the angular scale is at most cubic. More precisely
the first angular order is assumed at least \(C-p\),
\(0<C-p<1\), and the pin jet through degree three
is bounded as above. If any gradient degree \(i\ge3\)
were unbounded at pin scale, decreasing the displacement
exponent \(b\) from \(C\) to \(p\) would give a first
meeting of some such coefficient order with \(b-p\)
at \(b>p\). Finiteness follows from the finite exponential
sum since \(p>0\). At that meeting all lower gradient
degrees also satisfy this order bound in positive degree
by the pin jet, and the gradient error at the center
has order at least one. With order unit \(b-p\), the
denominator entry orders are at least one, and
\((b-\min(b,\gamma))/(b-p)<1\). The moving
[quartic estimate](A_STRICT_SECOND_AUGMENT.md), §1,
excludes a potential of degree at least four exactly as
there, since the first variation is independent of \(w\).
This argument uses only the small-scalar degree bound
at a first meeting, not a conclusion of the augmented
argument about the surviving coefficients.
