# Audit of the change from angular motion to the pin jet

These are local project deductions and an internal dependency
check for [strict type A](A_STRICT_SECOND_SESSION.md).
I checked the transitions below directly from the orders and
identities. The proof uses the indicated algebraic and geometric
lemmas, including the real chamber and logarithmic differential
obstructions. Their individual proofs and checks are separate.
The audit includes competing weights of smaller or equal marked
height, over a common real Puiseux field.

## 1. Common entrance and exit

Use the [adjusted chart](A_STRICT_CONTACT_ADJUSTED.md) for
\(n\ge7,\ j=0,\ c=1+\rho>1,\ \lambda(w)=0\). Here consider
only \(0<\rho\le p<C\). Write \(G=\nabla g\),
\(K=\lambda^\perp\) in the sum-zero space, and \(\pi\)
for the orthogonal projection onto \(K\).
The [scale bound](A_STRICT_CHANGE_SCALE.md) and
[early comparison](A_STRICT_SECOND_EARLY.md) give
\[
  \rho\le h=-\nu DG(0)\le p,\qquad
  \delta=C-p\le a\le\min(2\delta,\alpha),\qquad
                     \alpha=C-\rho<1 .
\]
Here \(a\) is the order of the first nonconstant coefficient
of \(G(\epsilon^C X)\). The scalar order
\(\gamma=\nu g(0)\) is positive, possibly infinite.
Indeed a leading term of order \(\gamma\le0\) would survive
in \((\epsilon\partial_\epsilon-A)g(0)\), whereas the
radial velocity pairing with \(G(0)\) has zero residue
and is bounded.

The relevant pin tensors are
\[
   J=\epsilon^p D^2g(0),\quad T=\epsilon^{2p}D^3g(0).
\]
The isolated growth calculation uses the first three Taylor
degrees of the potential at \(p\). After subtracting the
constant and dividing by \(\epsilon^p\) their residue is
\[
    L+\frac{k}{2}L^2+\frac12 L^2 L_1,\qquad L=\lambda\cdot X.
                                                               \tag{1}
\]
Here \(L_1\) is linear and the two tensors are integral.
In this formula \(k\ne0\) exactly when \(h=p\).
This equivalence uses (1). Before proving it, a matrix
with order zero need not have the indicated radial image.

## 2. Which motions can be used

Put \(\beta=\max(C,\rho+q)\), \(Q=\beta-\rho\).
With the adjusted chart's columns
\(D_i\log s=\epsilon^{C_i}u_i\) and radial decomposition
\(\dot{\log s}=\sum a_i u_i+\epsilon^\rho e\), use
\[
    D_*=\epsilon^Q\dot{\ }-\sum_i\epsilon^{Q-C_i}a_iD_i .
\]
It preserves orders since \(Q\ge q=\max_i(C_i-\nu a_i)\),
and \(D_*\log s=\epsilon^\beta e\).
For the scaled Hessian \(M=\epsilon^\beta DG(0)\) one has
\[
   M e=-\epsilon^Q A\lambda+O(\epsilon),\qquad
   M u_i=O(\epsilon^{1+\beta-C_i}),\qquad M v_\epsilon=0,
\]
with \(v_\epsilon=v+O(\epsilon)\) the true marked conormal.
These follow by differentiating
\(G(0)=\lambda+\epsilon Y+O(\epsilon^2)\),
keeping its normalization when differentiating.
As \(Q<1\), symmetry gives
\(U=\langle\bar u_i\rangle\subset K\).
In particular \(\dim U=n-3\) and \(U^\perp\) is a plane.

At fixed radial parameter the angular motions at scale \(C\)
use all \(\epsilon^{C-C_i}D_i\). With \(D_*\) included at
\(\beta=C\), their reduced log displacement has rank \(n-2\).
For the smaller family frozen perpendicular to the slow
residues \(T_0=\langle\bar u_i:C_i<C\rangle\), correct the
fast and adjusted motions by the slow ones.
The rank becomes \(m=\dim W\) where \(W=T_0^\perp\cap K\).
The original fixed-radial target has rank \(m-1\) in a
translate of \(W\). The full target is allowed to leave
this translate.

When \(\beta>C\), correct \(D_*\) alone to stay in the
frozen plane \(U^\perp\). All correction coefficients on
the original angular frame have positive order
\(\ge\beta-C_i\). The initial displacement derivative
in residue is \(\bar e\), since it is already
perpendicular to \(U\). Some original angular parameter
moves in residue by \(Q=q\), the definition of \(q\),
and independence of the frame. Therefore the projected
angular target has rank one. The scaled change
\(\epsilon^{-q}(\epsilon'/\epsilon-1)\) is a local
coordinate with unit derivative. At fixed value of this
coordinate the new radial parameter is independent of
the old angular parameters. Differentiating the whole
log displacement changes the unnormalized angular
columns by \(O(\epsilon^\beta)\), later than every
\(C_i\). The moved angular frame differs by an invertible
integral change of parameters near the start. Thus its
normalized residue span stays \(U\). This argument
does not use \(\lambda(\bar e)\ne0\).

## 3. The case \(q\le\alpha\), including equality

Apply the [augmented proof](A_STRICT_SECOND_AUGMENT.md).
Set \(x=L/\|\lambda\|\).

* When \(\lambda(\bar e)\ne0\), \(x\) varies already in
  reduction on the joint motion. If the projected gradient
  appeared at order \(s\le 2\delta\), all earlier terms in
  potential degrees at least two would be pure \(x^2\)
  by the constant Laplacian. This permits the degree
  rule at \(s\), including \(s=2\delta\). The
  [moving graph](A_STRICT_SECOND_GRAPH.md) gives a
  contradiction. In its affine-hyperplane subcase the
  fixed-radial variation forces \(v\notin U\) generically
  by strict curvature, so the \(u_i,v_\epsilon,e\) form a
  basis and the estimates above imply \(\pi M=O(\epsilon)\).
  The conormal projection itself loses only \(o(\epsilon)\)
  since \(M=O(\epsilon^\delta)\).
  Thus \(s>2\delta\), forcing \(2\delta<1\) and a
  radial potential through this order. The \(e\)-column
  along the varying \(x\) forces \(a=\alpha=C-h\),
  so \(h=\rho\). The cubic in (1) is pure. Here \(k\ne0\)
  requires \(p=\rho\).
* When \(\lambda(\bar e)=0\), use both the family filling
  \(K\) in reduction and the smaller one filling \(W\).
  The [affine slope argument](A_STRICT_SECOND_PENCIL.md)
  excludes \(a=\alpha\). The slope is in \(W\) and the
  reduced \(x\) is zero, so successive lifting uses only
  its nonzero first derivative. At \(a<\alpha\) the first
  potential term vanishes twice on \(K\). At \(a=2\delta\)
  this gives the required jet immediately with \(k=0\).
  For \(a<2\delta\) invert the radial gradient after
  extracting its order \(a\). This is legitimate because
  the first potential is a nonzero multiple of \(x^2\).
  The stopping order \(b\) of §4 there satisfies
  \(a<b\le a+1-\alpha<1\). The slope at order
  \(\alpha+b-a\) is affine with symmetric linear part on
  \(W\) and constant projection off \(W\). At equality
  with one, its extra component is allowed by the pencil
  lemma because the complementary intercept is constant,
  by symmetry and slow invariance. At earlier order the
  full projected expression vanishes on the motion, so
  the constant extra slope is zero by radial variation.
  The lifting lemma forces zero slope. Hence \(b=2\delta\)
  with \(\alpha+b-a<1\), and \(x^2\) divides this last
  potential coefficient. In particular for \(k\ne0\)
  one has \(a=\delta,\ h=p>\rho,\ \alpha+\delta<1\).

Both surviving branches give integral \(J,T\) with (1).
Indeed changing \(C\) to \(p\) subtracts \(i\delta\) from
the order of degree \(i\) in the gradient. Only \(i=1,2\)
are used. In particular no bound for the entire Taylor
series at \(p\) has been inferred from this subtraction.

## 4. The case \(q>\alpha\)

Here \(\beta=\rho+q>C\), \(\Delta=\beta-C>0\).
This is the coverage by Hessian order and conormal position.

| Condition | Result and proof |
| --- | --- |
| \(h=\rho,\ v\notin U\) | [Transverse projection](A_STRICT_CHANGE_TRANSVERSE.md), now also valid for \(p=\rho\) |
| \(h=\rho,\ v\in U\) | [General projected estimate](A_STRICT_ROUTE_GENERAL.md), §5 |
| \(h>\rho,\ v\notin U,\ \beta-h<2(\beta-p)\) | [Partial Legendre transform](A_STRICT_CHANGE_LEGENDRE.md), including \(h=p\) |
| \(h>\rho,\ v\notin U,\ \beta-h\ge2(\beta-p)\) | [Cubic transition](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md), excluding equality, otherwise a pure cubic with \(k=0\) |
| \(h>\rho,\ v\in U\) | [Tangent argument](A_STRICT_CHANGE_TANGENT.md), giving (1) including \(h=p\) |

In the first row the matrix at order \(-\rho\) annihilates
\(U,v\), spanning \(K\), and has nonzero radial image by
the adjusted equation. Thus there is no rank-two subcase.
The scaling requires only \(0<\beta-p\le q<1\).
The independent [rank-one proof](A_STRICT_ROUTE_RANK_ONE.md)
also treats \(p=\rho\) there.

Here are details for both tangent rows, where an incorrect
assumption on \(\bar e\) would lose a case. Let \(b_0\)
be a fixed unit vector of \(K\cap U^\perp\). The motion
of §2 has moving normal killing \(b_0\). In the **full**
spatial variables the leading coefficient of
\(\pi G(\epsilon^\beta X)\) at order \(s\le1\) is
\[
         F(x)+b_0 Q(x,y),\qquad y=b_0\cdot X,\quad F(x)\in U .
\]
The gains \(\beta-C_i>0\) remove dependence on \(U\),
and symmetry on \(K\) gives the indicated shape. At
\(s=1\) the target modulo \(b_0\) is polynomial in the
reduced \(x\). If \(x\) varies the
[bounded chamber argument](A_STRICT_ALTERNATE_FOLD.md),
§3, gives a contradiction. If \(x\) is constant, so are
the maximizing letters by the same stationary equations.
At \(s<1\) the coefficient vanishes along the reduced
motion. An affine coefficient would force the motion
onto its zero line. The surviving slope is killed by
the conormal, and the constant-derivative lift gives
the same chamber contradiction.

Consequently there is a nonlinear term. With
\(m_0=\nu\pi G(\epsilon^C X)\) this gives by regrading
\[
   m_0\le s-2\Delta<1,\qquad
   \nu(\epsilon^C\pi DG(0))\ge s-\Delta>m_0 .
\]
The [general projected theorem](A_STRICT_ROUTE_GENERAL.md)
thus applies before making any assumption on the rank or
direction of the initial Hessian. It gives \(m_0\ge2\delta\)
and a nonzero quadratic term \(x^2 D(0)\). Returning to
\(\beta\) forces \(s=m_0+2\Delta\), with no nonlinear
term except this quadratic. If \(x\) varies then \(F=0\)
and \(Q\) has constant nonzero derivative in \(y\), again
impossible by lifting.

Thus in both tangent rows \(x_*=0\) in reduction and
\(\bar e\in K\).

* For \(h=\rho\) this yields a shorter check of the
  second row. The matrix \(M_0=\overline{\epsilon^\rho DG(0)}\)
  sends \(\bar e\in K\) to \(-A\lambda\), so
  \(\pi M_0\ne0\) by symmetry. Therefore
  \(\nu(\epsilon^C\pi DG(0))=\alpha\), giving \(m_0<\alpha\).
  When \(m_0<3\delta\) the projected theorem gives
  \(m_0\ge C-h=\alpha\), impossible. Thus
  \(m_0=3\delta<\alpha\). We are already in the
  \(\alpha>2\delta\) branch of §5 of that theorem,
  where \(h<p\) and the pin quadratic vanishes.
  The projected gradient is absent through \(2\delta\),
  so the cubic is pure. The pure-cubic contradiction
  there applies. This check bypasses the separate rank-two
  and rank-one arguments in the \(\alpha\le2\delta\) range.
* For \(h>\rho\), the first Hessian kills \(U,\bar e\)
  spanning \(K\), so is radial of rank one. The scalar
  divergence induction gives the full gradient degree
  bounds \(\min(i\delta,m_0)\) at \(C\). Thus \(T\)
  is integral. Its projected quadratic gradient term
  in residue is zero when \(m_0>2\delta\), and
  \(x^2 D(0)\) at equality. Integrating in \(K\)
  leaves only a possible radial cube. This gives (1).

For \(k\ne0\), therefore, the only branch passed on from
\(q>\alpha\) has \(h=p>\rho,\ v\in U\) and
\(2\delta\le m_0\le3\delta\). The equality \(p=\rho\)
cannot survive on this side.

## 5. Passing on a nonzero quadratic

In all surviving \(k\ne0\) branches the angular potential
in degrees at least two at order \(\delta\) is purely
quadratic. For \(q\le\alpha\) this follows from §3.
For \(q>\alpha\) it follows from the full degree bounds
in §4. This extra fact matters for \(\gamma>p\).

* If \(\gamma\le p\), use §§1–3 of the
  [weighted test](A_STRICT_DEFORM_PIN.md). Only the
  integral jet, real pin data and
  \(0\le\nu(\epsilon^p/g(0))<p\) are used. Its §4
  independence of the radial vector from angular residues
  is **not** available in this chart and is unnecessary.
* If \(\gamma>p\), use §5 of the
  [recentered test](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md).
  Any unbounded gradient degree at \(p\) first meets
  the order \(b-p\) at some \(p<b<C\) when decreasing
  \(b\) from \(C\). Degrees one and two are bounded
  at \(p\) by the jet. A higher meeting gives potential
  degree at least four, excluded by the
  [quartic bound](A_STRICT_QUARTIC.md). Indeed in order
  units \(b-p\), denominator entries have order at
  least one, the scalar ratio parameter is
  \((b-\min(b,\gamma))/(b-p)<1\), and
  \(b>b-p\) ensures invariance of the first variation
  in direction \(w\) by radial differentiation. Thus
  the extra full-gradient bound is available for this
  scalar range, also for \(\gamma=\infty\).

The two tests force one inactive letter with different
growth from all active letters. The
[scalar-tie theorem](A_STRICT_DEFORM_TIE.md) now excludes
\(\gamma\ge p\), including equality without a prior full
gradient bound at \(p\). In \(0<\gamma<p\) use the
[first velocity test](A_STRICT_SECOND_LARGE.md). Its
nonzero-quadratic branch gives
\(\gamma=1<p,\ \Delta_oY_o=(1-A)\Gamma\), with
\(\Delta_o\) the isolated radial velocity gap.
Choose a fixed-radial derivative moving \(Y_o\), possible
by marked curvature, and subtract a multiple of
\(\epsilon\partial_\epsilon\) fixing the ratio between
\(o\) and a chosen active letter. Its coefficient is
integral since the gap is a unit. The
[velocity moments](A_STRICT_CHANGE_MEANS.md),
[centered transfer](A_STRICT_CHANGE_CENTERED.md) and
[singleton proof](A_STRICT_SECOND_SINGLETON.md) force
active differences of this derivative to have order
at least \(p\). The fixed ratio and sum-zero condition
therefore give this order on every slot. This is exactly
the hypothesis used in §4 of the
[final transfer](A_STRICT_SECOND_FINAL_PIN.md).
No late radial-difference hypothesis from its §1 needs
to be added here.

The different fourth-derivative estimates needed on
some \(k=0\) paths are checked separately in the
[zero-quadratic audit](A_STRICT_DEFORM_ZERO_REVIEW.md).
I found no missing interface for \(k\ne0\) in the range
audited here. The stated reductions use actual formal
motions and coefficientwise polynomial estimates,
without a parity assumption on the denominators of
the orders. They establish no assertion about the
number of nonreal folds.
