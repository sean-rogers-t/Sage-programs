# A transverse scale and two rates at the marked vertex

Work in the [strict type A setup](A_STRICT_SESSION.md), \(n\ge5\).
This note develops an obstruction to a competing critical lift.
The scale bound itself holds for arbitrary inverse lifts with
the indicated expansion, without a critical point assumption.
It removes the radial-only first variation from the
[isotropic test](A_STRICT_PARITY.md). These are project deductions.

## Two rates

Write \(\lambda=\sum a_k\alpha_k\), \(A=\sum a_k\), \(r=n-1\)
and use the real Euclidean space \(V\) of sum-zero coordinates.
We identify covectors by the metric. Thus \(K=\ker\lambda\) is
the transverse space. All entries of \(\lambda\) are distinct.
Write \(\pi\) for projection to \(K\).

Fix two different simple indices \(i,j\). Use the ordered value
group of two successive expansions, first in \(\epsilon\), then
in \(\delta\) in the coefficient field. Write \(e=(1,0)\),
\(f=(0,1)\), and \(\tau^{(u,v)}=\epsilon^u\delta^v\), allowing
rational orders. In the usual vertex chart take
\[
 x_i,x_j\asymp\epsilon\delta,\qquad
 x_k\asymp\epsilon\quad(k\ne i,j),\qquad
 x_l=t^{-\alpha_l}.
\]
Here each comparison means equality of orders. This makes the
pole order of the highest monomial \(a=Ae+(a_i+a_j)f\).
The explanation for this choice is that the limiting branch has
a scalar equation involving a product of negative powers.

Use the coordinates of the simple roots for the output. At the
vertex, after removal of the fixed scalar, it has expansion
\[
        t^\lambda \left(\lambda+
                  \sum_l x_l(\lambda-\alpha_l)+O(x^2)\right).
\]
The Jacobian determinant in log coordinates after removing the scalar
power and the monomial power has lowest terms a nonzero common
multiple of \(\sum_l a_l^2\prod_{k\ne l}x_k\), by the rank-one
determinant expansion. The terms realizing the least two-rate
order are those omitting \(i\) or \(j\). This follows also by
first expanding in \(\epsilon\). Therefore the branch has
\(a_i^2 X_j+a_j^2 X_i=0\) at leading order for
\(X_l=x_l/\tau^{\nu x_l}\). The remaining variables are free.
The regular part of the determinant gives the same fold as the
[usual vertex](REGULAR_REAL_ODDNESS.md), with a simple root in
\(X_j\). Indeed at fixed small nonzero \(\delta\) these are
general points of the first-order critical chart.

Normalize the leading radial output to \(\lambda\), with the
choice of signs and scalar kept fixed. Project the output modulo
\(\lambda\) and use the coordinates \(Y_k\) of
\(-\alpha_k\) for \(k\ne i,j\) in the quotient by the line
of the two remaining roots. These \(r-2\) coordinates have been
divided by \(\epsilon\) after radial normalization. They have leading
values \(X_k\). The remaining normal coordinate is evaluation on a
fixed nonzero \(v\in K\) killing all \(\alpha_k\), \(k\ne i,j\).
After division by \(\epsilon\delta\) its leading value is
\(-\alpha_i(v)X_i-\alpha_j(v)X_j\), a nonzero multiple of
\(X_i\). The radial equation fixes the product of powers of all
the \(X_l\), by raising to the central order to clear denominators.
Consequently the remaining coordinate is
\[
              h(Y)=c\prod_{k\ne i,j}|Y_k|^{-a_k/(a_i+a_j)}
                        \qquad (c\ne0)
\]
on a fixed real chamber. The ratios and product give nonsingular
implicit equations in the two missing variables, since the sum
of the two positive exponents is nonzero. Thus these calculations
give a branch equation on the scaled target, with leading equation
\(Z=h(Y)\) at radial one, including after bounded variations
near general nonzero \(Y\). A real effective lift is needed for
a real parity argument. Choose signs so that \(X_iX_j<0\) and
the product of all signs with exponents \(q a_l\) is positive,
where \(q\) is the central order. For example one can always
choose a pair allowing this in rank at least four. If some
exponent is even, use it as the sole negative sign within the
pair. If all are odd, negate one other letter too.

## The scale bound

Consider a real competing lift \(s\) of primary height greater
than \(A\). Allow a different nonzero irreducible character and
constant scalar. Set
\[
   g(X)=\tau^a c'\chi_\mu(s\exp X),\qquad G= D_Xg .
\]
Include any common output normalization as a unit independent
of \(X\). Suppose \(G(0)=\lambda+O(\epsilon)\), in the above
ordered group, and assume \(g\) is real. The primary order vector
\(w=-\operatorname{res}(\epsilon\partial_\epsilon\log s)\ne0\)
uses only the first orders, and
\[
          D^2g(0)(w+o(1))=A\lambda+o(1).
          \tag{1}
\]
Indeed differentiate the gradient identity. The log derivative
of a normalizing unit has zero residue. The same differentiation
of the scalar character shows \(g(0)\) is bounded since any
negative order term would have first coordinate different from \(A\).

Write \(\nu\) for minimum coefficient order and set
\[
 b=\max_{m\ge1}\frac{e-\nu D^m(\pi G)(0)}m,\qquad
 p=\max\big(\{0\}\cup\{\nu(s^\alpha-1):\alpha>0\}\big).
\]
The maximum defining \(b\) exists and has positive first coordinate.
After removal of the primary top monomial the nonzero primary face
has vanishing value and gradient at the limit, by its positive height
and the higher pole. Hence some term has weight outside the
\(\lambda\)-line. Indeed a positive-height affine hyperplane
meets this line at most once. The exponential sum therefore has
nonconstant transverse derivative. The uniform lower bound on
orders of all Taylor coefficients follows from the finite weight
list. The gradient target is regular, so no root is identically one.

**Proposition.** We have
\[
 b\ge p+e/3,\qquad
 G(\tau^b X)=\lambda+o(1),\qquad
 B(X)=\operatorname{res}\, \epsilon^{-1}\pi
                     (G(\tau^b X)-G(0))\ne0 .
 \tag{2}
\]
The polynomial vector \(\Delta B\) has degree at most one.
It is constant when \(b>p+e/3\) and zero when \(b>p+e/2\).
Here the Laplacian is taken on **all** the source variables.

### Proof

First \(b>p\). Otherwise scale by \(\tau^p\). The transverse
variation has order at least \(e\). Symmetry of derivatives makes
the lowest coefficient of the full gradient a multiple of
\(\lambda\) depending on \(\lambda(X)\) alone. This applies also
if the radial part temporarily has a pole. On a root wall realizing
\(p\) one has \(\alpha\cdot G=0\) identically, by reflection
symmetry. After the scaling the wall is an affine hyperplane,
with nontrivial reduction, on which \(\lambda(X)\) varies freely.
Indeed \(\lambda\) is regular and not proportional to a root.
This contradicts the nonzero polynomial just obtained.

At scale \(\tau^b\) use the radial equation
\[
  \Delta g=\kappa g-d\cdot G,\qquad
  d(X)=\sum_{\alpha>0}
          \frac{s^\alpha e^{\alpha(X)}+1}
               {s^\alpha e^{\alpha(X)}-1}\,\alpha.
          \tag{3}
\]
It follows by applying the Euclidean Laplacian to both Weyl
alternants. Now \(d(\tau^b X)\) has order at least \(-p\).
If \(G(\tau^b X)\) had a negative leading order, its coefficient
would again be radial depending on \(\lambda(X)\) alone. Its
divergence in \(X\) vanishes by (3) multiplied by \(\tau^b\).
Here \(g(\tau^b X)-g(0)\) has order at least \(b\) plus that of
the scaled gradient, by integration in \(X\). This would give
a constant leading coefficient, impossible at zero. The same
argument at order zero gives the middle assertion of (2).
The last follows by definition.

In (3) differentiate and project to \(K\). With
\(T=\pi(Dd)\lambda\), the scaled equation gives
\[
       \Delta B=-\operatorname{res}\,\tau^{2b-e} T(\tau^b X),
       \qquad \nu T(\tau^b X)\ge e-2b .
       \tag{4}
\]
Here are the details regarding the radial coordinate. The
projected derivative of \(G\) has order at least \(e-b\).
Thus the term with \(d\) times this derivative disappears after
scaling. The transverse component of \(G\) times \(Dd\) also
disappears because \(2b-2p>0\). Its radial coefficient is a
unit of residue one. This proves the order bound on \(T\)
before taking residues. The degree-\(j\) term of \(T(\tau^b X)\)
has order at least \(jb-(j+2)p\), since the drift has only simple
poles. It remains to prove the scale inequality.

If \(p>0\), the linear term of \(T(\tau^b X)\) has order
**exactly** \(b-3p\). Up to a nonzero scalar its candidate
coefficient is \(\pi C\) with
\[
 C=\sum_{\nu(s^\alpha-1)=p}
              \frac{\alpha(\lambda)}{c_\alpha^3}\,
                         \alpha\alpha^t,\qquad
 c_\alpha=\operatorname{res}\,\tau^{-p}(s^\alpha-1).
\]
If \(\pi C=0\), symmetry and zero row sums give
\(C=c\lambda\lambda^t\) also as \(n\)-by-\(n\) matrices.
An active off-diagonal entry forces \(c\ne0\). Thus every pair
of nonzero entries of \(\lambda\) occurs. For these indices
\(c_{ij}=c_i-c_j\) by multiplication of the root letters.
The off-diagonal identities imply
\[
       (c_i-c_j)^3=\text{constant}\,(1/\lambda_j-1/\lambda_i).
\]
On three distinct indices this contradicts
\((x+y)^3-x^3-y^3=3xy(x+y)\), since all three differences
are nonzero. Hence (4) gives \(b\ge p+e/3\).

If \(p=0\), suppose \(b<e/3\). The full Hessian at zero
is bounded by (3) and its transverse part tends to zero,
so (1) gives \(\lambda(w)\ne0\). Both the constant and the
unscaled linear term of \(T\) must have zero residue by (4).
The unprojected quantities are \((Dd)\lambda\) and
\(D^2(d\cdot\lambda)\). Their reductions annihilate \(w\)
by the drift formula since every surviving root kills \(w\).
Thus these reductions already vanish before projection. In the
second, the off-diagonal for a surviving ratio \(z\) is a
nonzero constant times
\[
             (\lambda_i-\lambda_j)\, z(z+1)/(z-1)^3 .
\]
All tied letters in the joint valuation must therefore occur
only in opposite pairs. The first reduction cannot vanish on
any such pair since the corresponding derivative coefficient
\(-2z/(z-1)^2\) is nonzero. Thus there is no tie. The joint
face is a vertex, contrary to cancellation of the leading
gradient. Indeed a primary pole greater than \(A\) cannot be
cancelled at all if its secondary leading term is unique.
This proves (2) and the degree claims by (4).

## Where this takes the comparison

Here is a consequence under the clean scale inequality
\(b_1>p_1+1/2\) on the **first** coordinates.
Suppose the critical competitor maps to the marked branch dominantly.
Then at the first visible transverse scale in (2),

* \(v\cdot B=0\), so \(B\) is tangent to the leading hyperplane.
* The normal variation divided by \(\epsilon\delta\) is bounded.
* The limiting vector of \(Y\) coordinates and the last scalar
  \(Z\) are both independent of the source direction \(v\).
  The \(Y\) vector is nonconstant.

These constraints do not give an unconditional exclusion. In
particular the last independence is a genuine residual case.

To see this, the fixed branch equation pulled back by the actual
map has a repeated component through the moving origin. This is
the conormal condition, using separability over the common image
sheet. We use the [specialization of repeated factors](SINGLE_FOLD_POLYNOMIAL_CURVE_SESSION.md).
Take graph coordinates over the target by evaluating
on \(v\), using independent linear coordinates on its kernel
including the radial one. After scaling the tangential outputs as
above and the normal by \(\epsilon\delta\), the chosen branch is
the implicit graph just computed. Its coefficients are integral
in the ordered valuation by the unit implicit determinant.
Specialize repeated factors in succession in \(\epsilon\)
and \(\delta\), normalizing the scalar equation by its minimum
order when necessary. Prepare at each stage along a general line
where the corresponding residue is nonzero. Boundedness of
the series being composed follows coefficientwise from bounded
coefficients and zero constant term after centering the arguments.
Work first over the coefficient field of \(\delta\)-series,
then in the first residue over the valuation ring of that
field. One can use a common ramification for the data.

At scale \(\tau^b\) the changing radial coordinate has zero
residual variation and all \(Y\) coordinates stay bounded.
If the normal variation has order less than \(e+f\), its
nonzero leading term alone must have a repeated factor through
zero. But this polynomial is harmonic. Indeed (4) before
taking residue has positive first-coordinate margin, as do all
other terms in the projected Laplace equation. The same
holds after division by any further power of \(\delta\).
Squarefreeness follows from the [harmonic argument](A_STRICT_HARMONIC_CONE.md).
So the normal is bounded in the stated scale. This proves the
first two assertions. By symmetry of the gradient the leading
\(Y\) vector \(P\) is independent of the direction \(v\).
It is nonconstant because \(B\ne0\).

After flipping the signs of individual \(Y\) coordinates if
necessary, the final pullback has the form
\[
                         Q(X,t)-h(P(X)),
\]
where \(t\) is the unit direction of \(v\), \(X\) belongs to its
orthogonal complement and \(Q\) is harmonic. Suppose \(Q\)
depends on \(t\). Then the pullback is nonzero and has a
repeated factor. A vertical repeated factor would divide
\(Q_t\) twice, since it is independent of \(t\).
This is impossible by harmonic squarefreeness. Squarefreeness
of a polynomial persists in the local formal ring in characteristic
zero, by the codimension of its singular locus and invariance of
local dimension under completion. A prime factor through zero
either is vertical or has zero contraction to
\(\mathbb C[[X]]\). A nonzero contraction forces a divisor of a
power series independent of \(t\), hence a vertical factor by
unique factorization. In the zero-contraction case the resultant
of the pullback with \(Q_t\) vanishes identically, as it is in
the contraction. This is the forbidden critical-value identity
of the reciprocal theorem. Therefore \(Q\) too is independent of
\(t\). This proves the last assertion.
