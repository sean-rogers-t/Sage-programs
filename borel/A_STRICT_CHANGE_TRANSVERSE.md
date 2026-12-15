# A transverse normal when the Hessian starts at the radial order

Use the real [adjusted chart](A_STRICT_CONTACT_ADJUSTED.md)
for the second strictly dominant type A problem. Assume
\(n\ge7,\ c=1+\rho>1,\ j=0,\ \lambda\cdot w=0\) and
\[
                    \rho=h\le p<C<\beta=\rho+q,\qquad q<1 ,
\]
where \(h=-\nu DG(0)\). The marked leading normal is
\(v\in K=\lambda^\perp\) in the sum-zero letter space.
Let \(U\subset K\) be the span of the normalized fixed-radial
angular residues.

**Theorem.** Under these hypotheses \(v\in U\).

This is a project deduction extending the
[rank-one projection test](A_STRICT_ROUTE_RANK_ONE.md),
including an alternative proof in the shared case
\(h=p=\rho\). Its degree estimate allows a cubic in
the large-gradient coordinate. An Euler identity compensates
for that extra degree.

## 1. The normal and the projected motion

Suppose \(v\notin U\). Use the frozen plane
\(E=U^\perp=\langle e_x,b\rangle\) where \(e_x\)
is the unit direction of \(\lambda\), \(b\in K\)
has unit length, and \(x,y\) are coordinates along these
directions. Write \(\pi\) for projection to \(K\).
The matrix \(\operatorname{res}\epsilon^\rho DG(0)\)
kills \(U\) and \(v\), and sends the adjusted velocity
\(\bar e\) to \(-A\lambda\). Thus it has rank one with
image \(\langle e_x\rangle\), and \(e_x\cdot\bar e\ne0\).
The same assertions hold generically on the moving family.

The one-parameter motion of
[the adjusted line argument](A_STRICT_CONTACT_RADIAL_LINE.md)
stays in the frozen plane by angular correction coefficients
of orders at least \(\beta-C_i>0\). Its actual log displacement
is \(\epsilon^\beta X_\epsilon\) with residue coordinates
\(x_*,y_*\); \(x_*\) has nonzero derivative by the preceding
observation. The radial parameter ratio is \(1+O(\epsilon^q)\).
As in §1 of the rank-one projection test,
\[
     P_\epsilon(X)=\pi G(\epsilon^\beta X),\qquad
     P_\epsilon(X_\epsilon)=\epsilon(\bar Y'+o(1)),\qquad
     D_X P_\epsilon(X_\epsilon)b=o(\epsilon).                  \tag{1}
\]
Indeed the normalized angular velocities, actual conormal
and adjusted velocity have independent residues, since
\(\bar e\) has nonzero \(x\)-component. The \(x\)-components
of the first two groups are \(O(\epsilon^{1-q})\) by the
same symmetry estimate as there, since \(1+\rho-C_i>1-q\).
Thus the coefficient of the adjusted velocity in \(b\)
has order at least \(1-q\). The projected scaled Hessian
on that velocity has order at least one, and on all angular
velocities has order at least \(1+\beta-C_i>1\). The
conormal is killed exactly. This proves the derivative
estimate also at moved points. The normal there has
nonzero \(b\)-projection generically, and the first
projected output \(\bar Y'\) is a rank-one motion through
the general point of the marked reciprocal hypersurface.

Let \(s\) be the least coefficient order of \(P_\epsilon\)
capped at one, and let \(P_s\) be the term there. It is
nonzero by (1). The [early estimate](A_STRICT_SECOND_EARLY.md)
\(a\ge C-p\) gives
\[
       G(\epsilon^\beta X)=\lambda+O(\epsilon^\tau),\qquad
                   \tau=\beta-p>0 ,
\]
by regrading, since \(\tau\le q<1\).
In particular \(s>0\). The derivative identity
\(\partial_{u_i}P_\epsilon=\epsilon^{\beta-C_i}D_iP_\epsilon\)
and Jacobian symmetry on \(K\) give
\[
                P_s=F(x)+Q(x,y)b,\qquad F(x)\in U .
\]
No estimate \(s>q\) is required. If \(s<1\) then
\(F=0\) and \(Q=0\) on the motion, by variation of \(x_*\)
and (1). For all \(s\), \(Q_y=0\) on that curve.

## 2. The drift estimates for this range

One has \(s\le3\tau,\ \deg\Delta Q\le1,\ \deg F\le3\).
Indeed differentiate the full radial equation to obtain
\[
   \Delta_X P_\epsilon=\epsilon^{2\beta}
      \big(\kappa\pi G-\pi(Dd)G-\pi(DG)d\big)(\epsilon^\beta X)
\]
with the unscaled Weyl drift \(d\). The terms involving
\(\pi G,\pi DG\) have orders strictly above \(s\) by
\(\beta>p\), and the part of the middle term involving
\(\pi G\) does as well. Thus only
\[
              -\epsilon^{2\tau} u(X)
               \pi\big[\epsilon^{2p}(Dd)(\epsilon^\beta X)
                                     \lambda\big],\qquad
                u=1+O(\epsilon^\tau)
\]
can contribute. The constant term after projection inside
the brackets has order at least \(s-2\tau\) by evaluation
at the origin. Hence multiplying this term by \(u-1\)
does not matter at the order in question.

The degree-one term in the brackets divided by
\(\epsilon^\tau\) reduces, up to nonzero constant, to
the Hessian of the maximal pin sum \(D\) in
[the partial Legendre argument](A_STRICT_CHANGE_LEGENDRE.md),
§1. Its projection to \(K\) is nonzero. Otherwise the
Hessian is proportional to \(\lambda\lambda^t\) by
symmetry and common translation invariance. The nonzero
off-diagonal entries at pins force all active slots into
one cluster, and their reciprocals would have pairwise
differences proportional to the cubes of the pin-offset
differences. Summing around any three active slots gives
a contradiction. Higher spatial degrees \(m\) have order
at least \(m\tau\) in the brackets.
This proves \(s\le3\tau\) and both polynomial degree bounds.

## 3. The cubic in the \(U\)-part

We show \(\deg Q\le3\). For \(d_0=\deg Q\ge4\),
its highest homogeneous part \(Q_{d_0}\) is a real
binary harmonic form. Therefore it is squarefree and
its \(y\)-derivative has \(d_0-1\) distinct projective
zero directions, by the real and imaginary parts of
powers of \(x+\mathrm i y\). At \(s<1\), both \(Q\)
and \(Q_y\) vanish on the moving curve. Since \(x_*\)
varies, the curve's irreducible prime has positive
\(y\)-degree and would divide \(Q\) twice, impossible.
Thus consider \(s=1\). Work on the irreducible plane
curve traced by this motion, of degree
\(\delta_0\le d_0-1\) since its prime divides \(Q_y\).
It maps to the reciprocal hypersurface by
\(Y=F(x)+Q(x,y)b\) with nonconstant image, dominant over
\(\mathbb C\) by the moving general point.

Use the [logarithmic normal form](A_STRICT_ROUTE_LOG.md)
\(N\omega\), where \(\omega\) is a nonzero regular relative
differential, \(N\cdot Y=1\) and \(N\cdot dY=0\).
The vector form is regular over the affine part and at
worst logarithmic at infinity. On this curve
\[
 \begin{split}
      Q_x(N\cdot b)\omega&=-F'\cdot N\omega,\\
      (3Q-xQ_x)(N\cdot b)\omega
                    &=3\omega-(3F-xF')\cdot N\omega .
 \end{split}                                                   \tag{2}
\]
The second equality eliminates the possible degree-three
term of \(F\).

Every infinity place of the curve is a simple transverse
point since the binary form \(\partial_y Q_{d_0}\)
has distinct zeros. Thus its hyperplane order is one.
If \(x\) has a pole there, \(Q_{d_0}\) does not vanish
at the corresponding direction. Otherwise both partials
would vanish by Euler's identity. In particular
\(3Q-xQ_x\) has pole order \(d_0\), since its leading
value in this direction is \((3-d_0)Q_{d_0}\).
The second equality of (2) gives order at least
\(d_0-3\) for \((N\cdot b)\omega\) at this place.
If \(x\) is finite, \(Q_x\) has pole order \(d_0-1\)
by the nonvanishing \(x\)-partial of the top harmonic
form. The first equality gives order at least \(d_0-2\).

Consequently the logarithmic projection bound for the
scalar form \((N\cdot b)\omega\) gives numerator degree
at most \(\delta_0-2-(d_0-2)<0\). One can apply the
ordinary bound after multiplying by a general affine
projection coordinate to the power \(d_0-2\), as in
§3 of the rank-one projection test. Hence the scalar
form vanishes, contrary to \(v\notin U\) at the initial
point. This proves the degree bound for \(Q\).

## 4. Final lift

If \(Q_y\) vanishes identically, \(s<1\) contradicts
nonzero \(P_s\) and \(s=1\) gives the original forbidden
rational motion. Otherwise \(Q_y\) has degree at most
two, with positive \(y\)-degree since \(x_*\) varies.
Apply §4 of [the exact quadratic lift](A_STRICT_ROUTE_RANK_ONE.md)
verbatim. Its inputs are (1), formal inversion of
\(x_\epsilon\) using the unit derivative, the coefficient
order \(s\) for the full projection, and the degree bound
for \(Q_y\). For degree two in \(y\), its leading
coefficient is constant. The product-of-distances
estimate and the second-order replacement in that proof
still apply without a comparison of \(s\) and \(q\).
Thus the marked motion is either rational or integral
over a line in a field of degree at most two. Its
quadratic unit argument excludes both. This proves
the theorem.
