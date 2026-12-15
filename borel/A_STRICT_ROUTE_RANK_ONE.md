# A transverse test for rank one at the maximal pin

Continue [the adjusted rank comparison](A_STRICT_ROUTE_RANK.md)
for strict \(\mathrm{SL}_n\) with the actual trace-normalized
map and real moving conormal. This is a project deduction.
Assume
\[
  c=1+\rho>1,\quad j=0,\quad \lambda(w)=0,\quad
  p=\rho<C,\quad a=\alpha=C-\rho,\quad
                 q>\alpha,\quad \beta=\rho+q,\quad q<1 .
\]
Use \(U\) for the span of the normalized fixed-radial angular
residues, \(K=\lambda^\perp\), and \(E_0=U^\perp=
\langle\lambda,b\rangle\) in the sum-zero space, with
\(b\in K\) a unit vector.

**Theorem.** If the initial Hessian has rank one then the
marked normal \(v\) belongs to \(U\). This strengthens the
rank comparison in the case \(q>\alpha\).
The proof uses a displacement-scale projection of the full
gradient, including a logarithmic form on a plane curve. It
makes no assumption on the scalar order \(\gamma\).

## 1. Projecting out the large Hessian

Suppose to the contrary that \(v\notin U\). Write
\(\pi\) for orthogonal projection to \(K\). Work at general
angular parameters, with real algebraic coefficients and
a common Puiseux parameter. As in the rank comparison use
the adjusted flow at scale \(\epsilon^\beta\) corrected
to stay in the frozen \(E_0\) by angular derivatives with
coefficients of orders at least \(\beta-C_i>0\).
Write its actual log displacement as \(\epsilon^\beta X_\epsilon\).
On \(E_0\) write \(X=x\lambda/\|\lambda\|+y b\) and use
\(X=(x,y)\) for the reduction of \(X_\epsilon\) along the
motion when there is no ambiguity. Here \(x\) varies by
\(\lambda(\bar e)\ne0\), and the projected first output
\(\bar Y'\) has rank one by the nonzero induced angular
velocity. It is dominant over \(\mathbb C\) on the reciprocal
sheet of the [primary comparison](A_STRICT_ALTERNATE.md),
since the family passes through its original generic point.

Use **all** spatial variables in
\[
                P_\epsilon(X)=\pi G(\epsilon^\beta X).
\]
Along the motion
\[
                P_\epsilon(X_\epsilon)=
                             \epsilon(\bar Y'+o(1)),\qquad
                (D_XP_\epsilon)(X_\epsilon)b=o(\epsilon).
                                                               \tag{1}
\]
For the second equality consider the actual Hessian \(J\)
at any moved point. The parameter ratio there is
\(1+O(\epsilon^q)\). Dropping the moved-point notation, use
\[
 Je=\epsilon^{-\rho}(-A\lambda+O(\epsilon^{1-q})),\quad
 Ju_i=O(\epsilon^{1-C_i}),\qquad Jv_\epsilon=0.
\]
The stated error on \(e\) follows by differentiating the
leading normalized output with \(D_*\) of the adjusted
chart. Pair the first identity with \(u_i\) and use the
second by symmetry. Since \(C_i\le C<\rho+q\), this gives
\(\lambda\cdot u_i=O(\epsilon^{1-q})\).
Also \(\lambda\cdot v_\epsilon=O(\epsilon)\).
The \(u_i,v_\epsilon,e\) form a basis with independent
residues by the contrary assumption and \(\lambda(\bar e)\ne0\).
Independence persists along the formal motion since it holds
at its initial point. The fixed vector \(b\) therefore has
integral coefficients, with \(e\)-coefficient of order
at least \(1-q\), by pairing with \(\lambda\).
Multiplying the three displayed Hessian estimates by
\(\epsilon^\beta\) and projecting to \(K\) gives the
second assertion of (1) since \(\beta>C_i\) and \(1-q>0\).

Let \(s\le1\) be the least coefficient order of
\(P_\epsilon\), using \(s=1\) if there is no earlier term.
Write \(P_s\) for its coefficient at that order. We have
\(s>q\) by regrading the rank-one variation at \(C\), since
the linear gradient term at order \(q\) is radial and all
nonlinear terms have order at least \(2q-\alpha>q\).
For the angular frame,
\[
        \partial_{u_i}P_\epsilon
                       =\epsilon^{\beta-C_i}D_i P_\epsilon
\]
with the derivation on the right fixing the spatial variables.
Thus \(P_s\) is independent of \(U\). Its derivative along
\(b\) is perpendicular to \(U\) by symmetry of the Jacobian
on \(K\). Consequently
\[
                   P_s(X)=F(x)+Q(x,y)b,\qquad F(x)\in U .       \tag{2}
\]
For \(s<1\), (1) and varying \(x\) force \(F=0\).
In every case \(Q_y(x,y)=0\) on the moved curve by (1).

## 2. Two derivatives of the pin drift

We show
\[
                 s\le3q,\qquad \deg F\le2,\qquad
                            \deg\Delta Q\le1.                  \tag{3}
\]
The last estimate allows a nonharmonic cubic \(Q\).

Let \(d\) be the Weyl drift, with derivatives in the unscaled
letter variables. The differentiated radial identity gives
\[
  \Delta_X P_\epsilon
    =\epsilon^{2\beta}
       \big(\kappa\pi G-\pi(Dd)G-\pi(DG)d\big)
                                             \Big|_{\epsilon^\beta X}.
\]
The first and third terms have orders strictly greater than
\(s\). For the third, use \(\pi DG=O(\epsilon^{s-\beta})\)
and \(d=O(\epsilon^{-p})\). The \(K\)-component of \(G\)
in the middle term contributes strictly later too. The
remaining part is a scalar unit \(1+O(\epsilon^q)\) times
\[
                 -\epsilon^{2q}\pi
                    \big[\epsilon^{2p}(Dd)(\epsilon^\beta X)\lambda
                    \big] .                                   \tag{4}
\]
In particular the projected constant term inside the brackets
has order at least \(s-2q\), by evaluation at \(X=0\).

The maximal pins form disjoint cliques, including singleton
vertices. Choose a real vector \(r\) whose differences on
each clique are the residues of
\(\epsilon^{-p}\log(s_i/s_j)\) for that clique, where here
\(s_i/s_j\) denotes a letter ratio. These differences are
nonzero on every pair in each nonsingleton clique.
For each such pair put \(\alpha_{ij}=e_i-e_j\), and define
symmetric matrices
\[
   L=\sum_{i<j}
            \frac{\alpha_{ij}\alpha_{ij}^{t}}{(r_i-r_j)^2},
   \qquad
   B=\sum_{i<j}
       \frac{(\lambda_i-\lambda_j)\alpha_{ij}\alpha_{ij}^{t}}
                                      {(r_i-r_j)^3} ,
\]
summing only within the cliques. Then \(Br=L\lambda\).
The constant part inside the brackets in (4) reduces
to \(-2L\lambda\), the linear part divided by
\(\epsilon^q\) reduces to \(4BX\), and each spatial degree
\(j\ge2\) has order at least \(jq\). These follow from
the leading drift term \(2\alpha_{ij}/z\) in a near-unit
log ratio \(z\), because the scale strictly exceeds the
maximal pin order.

The projection \(\pi B\) is nonzero. Otherwise \(B\) is a
nonzero scalar multiple of \(\lambda\lambda^t\), by symmetry
and the nonzero off-diagonal entries within nonsingleton
cliques. This forces every active letter into one clique.
On that clique, for active letters,
\[
                (r_i-r_j)^3=c_0(1/\lambda_j-1/\lambda_i)
\]
with fixed \(c_0\ne0\). On any three such letters this
would make the cubes of the differences additive, impossible
for three distinct \(r_i\). Thus if \(s>3q\), the linear
coefficient of (4) at order \(3q\) is nonzero, a contradiction.
This proves the first and third claims of (3), since no
degree above one can contribute through this order. The
scalar unit multiplying (4) creates no extra linear term,
by the bound on the projected constant coefficient when
\(s\ge3q\).

If \(s<3q\), (4) contributes at most a constant and
\(\deg F\le2\) follows at once. At \(s=3q\) the projected
constant-term bound gives \(L\lambda=\kappa_0\lambda\)
with \(\kappa_0>0\) by pairing with \(\lambda\). The
rank-one matrix has nonzero trace. Its trace by the
undifferentiated radial equation is
\[
            -2\sum_{i<j}\frac{\lambda_i-\lambda_j}{r_i-r_j}
                =-2\lambda^t Lr=-2\kappa_0\lambda\cdot r .
\]
Thus \(\lambda\cdot r\ne0\). The form (2) now implies
\(\pi B U=0\), as \(\Delta P_s\) is independent of \(U\).
For \(u\in U\), \(Bu\) is therefore parallel to \(\lambda\)
and \(r\cdot Bu=u\cdot L\lambda=0\). This forces \(Bu=0\).
In particular the linear term of (4) has zero \(U\)-projection
by symmetry. This proves \(\deg F\le2\) and finishes (3).

## 3. Only a low-degree equation in the free coordinate

We may use \(x\) as the formal parameter, and even insist
that the actual \(\lambda\)-coordinate \(x_\epsilon=x\)
exactly, by formal inversion since its derivative is a unit.
In this section use \(y\) for the second coordinate in
the polynomial ring. Let \(d=\deg Q\). The case \(Q_y=0\)
as a polynomial is already impossible. For \(s<1\) a
nonzero polynomial of \(x\) alone cannot vanish along the
motion, and for \(s=1\) the resulting output would be a
moving rational parametrization of the reciprocal sheet,
excluded by the [top differential](A_STRICT_ALTERNATE.md).

If \(d\ge4\), (3) implies that the top binary form \(Q_d\)
is harmonic, hence squarefree over the algebraic closure.
In fact it is a nonzero real part of a constant times
\((x+\mathrm i y)^d\), so its two partials have no common
projective zero and its \(y\)-partial is nonzero.
A real polynomial with that top form has no repeated
nonconstant factor even after complexification.

For \(s<1\) this excludes \(d\ge4\) at once. The irreducible
curve traced in the plane divides both \(Q\) and \(Q_y\),
and projects dominantly to \(x\). Thus its prime, having
positive \(y\)-degree, must occur at least twice in \(Q\).

For \(s=1\) suppose \(d\ge4\). The plane curve traced by
the motion has irreducible prime \(S\) dividing \(Q_y\)
and degree \(\delta_0\le d-1\). It maps to the reciprocal
sheet by \(F(x)+Q(x,y)b\), with rank one over the angular
coefficient field and dominance over \(\mathbb C\).
Use \(N\omega\) on this curve from the
[logarithmic projection proof](A_STRICT_ROUTE_LOG.md),
so \(N\) is the normalized conormal and \(\omega\) a
nonzero relative one-form. All components of this vector
form are regular on the affine part and have order at least
\(-1\) at infinity. The first output is tangent to the
reciprocal sheet under variation, so
\[
             Q_x\, (N\cdot b)\omega=-F'(x)\cdot N\omega
                                                        \tag{5}
\]
on the curve, since \(Q_y=0\) there and \(dx\ne0\).

At any infinity place let \(e_\infty\) be the order of
the hyperplane at infinity. Its projective direction kills
\(\partial_y Q_d\), hence does not kill \(\partial_x Q_d\).
Thus \(Q_x\) has pole order exactly \((d-1)e_\infty\).
On the right of (5), \(F'\) has degree at most one.
Therefore \((N\cdot b)\omega\) has order at least
\[
                         (d-2)e_\infty-1 .
\]
Use a general finite plane projection as in (1) of the
logarithmic proof, with the base infinity hyperplane
agreeing with the original one up to units. The stronger
order improves its numerator bound to
\(\delta_0-2-(d-2)=\delta_0-d<0\). Indeed the trace
estimate there applies with the integer \(b\) in that
lemma equal to \(-(d-2)\), since only its stated order
inequality is used. Equivalently multiply the form by the
base coordinate of that projection to the power \(d-2\),
apply the logarithmic bound and use uniqueness of the
numerator of degree less than \(\delta_0\) in the eliminated
variable. Hence
\((N\cdot b)\omega=0\), impossible by \(v\notin U\)
at the origin. This proves \(d\le3\) in both ranges.

## 4. Exact replacement and the quadratic extension

Work over the angular coefficient field \(L_0\) after
algebraic closure. Put
\[
      R_\epsilon(x,y)=
           \epsilon^{-s}\partial_y\big(b\cdot P_\epsilon(x,y)\big).
\]
This is an integral series in the Puiseux parameter
with polynomial coefficients in \(x,y\), with reduction
\(Q_y\ne0\) of degree at most two. Its value at
\((x,y_\epsilon)\) has order strictly greater than \(1-s\)
by (1). The polynomial \(Q_y\) cannot have \(y\)-degree
zero, since \(x\) varies.

If \(Q_y\) has degree one in \(y\), solve \(R_\epsilon=0\)
to obtain \(y_0\) with rational coefficients over \(L_0(x)\)
and \(y_0-y_\epsilon=o(\epsilon^{1-s})\). Substitution in
\(P_\epsilon\) preserves the actual values through order
one by the order \(s\) derivative bound. Thus the first
output is rational in \(x\), impossible.

If \(Q_y\) has \(y\)-degree two, its leading coefficient
in \(y\) is a nonzero constant. Up to a unit the full
series is a monic quadratic in \(y\), with coefficients
integral series having polynomial coefficients in \(x\).
For precision, take a common uniformizer \(\theta\),
divide by the constant leading coefficient, and at each
successive \(\theta\)-order divide the polynomial error
by the monic residual quadratic. The quotient corrects
the unit and the remainder corrects the monic quadratic.
This gives the factorization without denominators in \(x\).
The unit stays a unit at integral arguments.

In a common valued extension one quadratic root \(y_0\)
satisfies
\[
                  \nu(y_0-y_\epsilon)>(1-s)/2 ,
\]
since the product of the two differences has order
strictly greater than \(1-s\). The replacement by \(y_0\)
changes \(P_\epsilon\) by \(o(\epsilon)\). In fact the
linear Taylor term uses the second bound of (1), and every
higher derivative has order at least \(s\). This second-order
estimate is important if the residual root is double.

Thus the output is the coefficient at order one of the
substitution at \(y_0\), which has no terms of lower order.
It is rational if \(y_0\in L_0(x)((\theta))\).
Otherwise take the quadratic extension of this complete
discrete valuation field generated by \(y_0\). The residue
field has degree at most two over \(L_0(x)\).
All output coordinates in this residue field are integral
over \(L_0[x]\). Indeed reduce the series \(P_\epsilon\)
modulo the prepared monic quadratic at each order. The
remainder has degree at most one in \(y\), with coefficients
in \(L_0[x][[\theta]]\). Thus its evaluated entries have
trace and norm in that same ring. By uniqueness of the
extended valuation both conjugates have order at least one
in \(\epsilon\). Dividing each entry by \(\epsilon\)
and reducing its quadratic equation gives a monic equation
over \(L_0[x]\), as claimed.

The [quadratic unit argument](A_STRICT_ALTERNATE_RADIAL.md)
applies. Each reciprocal letter belongs to this field by
normal recovery and is an integral unit by the fixed product.
Over the projective \(x\)-line there are at most two points
over infinity. Thus these units have multiplicative rank
at most one modulo constants. Their rank cannot be zero
by the nonconstant angular output. Rank one yields a
moving rational parametrization of that output, again
excluded by the primary top form. This finishes the proof.
