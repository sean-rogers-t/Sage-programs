# The first reciprocal scale for a possible real critical competitor

This note gives a necessary condition for the [type A project](A_STRICT_SESSION.md).
It is a research deduction in characteristic zero. It does not assume that
a real competitor is a transverse fold at the special point. It treats
all ranks at once and keeps all the root hyperplanes in the radial
Laplacian. It does **not** by itself establish an odd meridian.

## Setting and real parity

Use \(G=\mathrm{SL}_n(\mathbb C)\), \(r=n-1\ge3\), real Cartan space
\(V=\{\sum t_i=0\}\) with its usual Euclidean metric, and the effective
torus of each strictly dominant irreducible with character lattice
\(Q+\mathbb Z\lambda\). Here \(Q\) is the root lattice. The potential
is the character times a fixed real nonzero scalar, including the
inverse trace scalar in [Rogers's formula](https://arxiv.org/abs/1701.01538).
Use log derivatives \(D\) throughout.

Take the [real marked fold](REGULAR_REAL_ODDNESS.md), writing
\(\lambda=\sum a_i\alpha_i\), \(a_i>0\), \(A=\sum a_i\).
In type A, \(A\in\tfrac12\mathbb Z\) since
\(2A=\sum_i i(n-i)d_i\) for Dynkin labels \(d_i\).
Use a real general projective normal
\(v\in\mathbb P(\lambda^\perp)\), all \(b_i=\alpha_i(v)\ne0\),
in a chamber admitting a real marked lift. Let \(z\) denote the
\(r-2\) angular parameters of this chart. After a positive rescaling
of the radial parameter depending on \(z\), and a common sign
if necessary, the marked target and its normal satisfy
\[
 \epsilon^A y=\lambda+\epsilon Y+O(\epsilon^2),\qquad
 v_\epsilon=v+O(\epsilon),\qquad
 \operatorname{rank}[\lambda,\partial_zY]=r-1 .
 \tag{1}
\]
The scaling normalizes the leading coefficient of the marked monomial.
Modulo \(\lambda\), the first output \(Y\) has coefficients a common
nonzero constant times \(a_i P(v)/b_i\), where
\(P(v)=\prod_i|b_i|^{a_i/A}\). Indeed this follows by scaling the
first-letter formula \(x_i=\epsilon a_i/((A-1)b_i)+O(\epsilon^2)\)
and the leading lift \(U^q=\prod x_i^{-qa_i}\), with \(q\) the
central order. In particular, up to a scalar the first output in the
quotient is the differential of \(P\) on \(\lambda^\perp\).
The Hessian of \(P\) divided by \(P\) in a direction with increments
\(h_i\) is minus the weighted variance of \(h_i/b_i\), for weights
\(a_i/A\). Only radial directions are null. This gives (1).

Compare any real Puiseux family \(s=s(\epsilon,z)\) of critical
competitors, possibly for a different irreducible with potential
\(\Phi\), over this same marked branch. Require the actual target
and conormal equations
\[
               D\Phi(s)=y,\qquad D^2\Phi(s)v_\epsilon=0.
 \tag{2}
\]
The limiting weight \(\lambda\) is regular. Thus every root
\(\alpha\) has \((\alpha,\lambda)\ne0\).
We require **odd denominators for the orders of root letters and
their expansions in \(\epsilon\)**. More precisely their series
belong to a common \(\mathbb R'((\epsilon^{1/e}))\), \(e\) odd, for
a formally real coefficient field containing the varying angular
parameters. Algebraic branches and derivatives can equivalently be
read on a general open real parameter patch.

Here is why this last hypothesis applies to a parity obstruction for
an individual weight. Follow the finite generic set of critical packets
away from the marked one. If it has odd degree, base change to the
Laurent field of the marked chart over a real closure of its angular
function field. There is an odd-degree field factor. The general
branch chart is dominant since the projective normals vary in full
dimension before taking the radial limit. The conormal equality holds
on dominating components by separability and symmetry of the
Hessian. These are the [real-vertex](REGULAR_REAL_ODDNESS.md)
and [finite-field-specialization](WEYL_PARITY_AUDIT.md) arguments.
A packet fixed under conjugation has a real representative. Indeed
for a central-minus inversion pair the alternate possibility would
give \(|s^\mu|^2=-1\), with \(\mu\) the competing highest weight.
The representative can be taken over the odd field itself in this
chart. If a quadratic lift of a packet is nontrivial, the nontrivial
automorphism inverts all root letters. Uniqueness of the extended
valuation then forces all their orders to vanish. This contradicts
the pole of \(y\). A real closed residue field and odd degree give
odd ramification and trivial residue extension. A uniformizer can
be chosen with its odd power the base parameter by extracting a unit
root (the real odd root on the residue field and Hensel lifting).

If \(A\) is integral the base parameter is \(\epsilon\). Otherwise
use \(\epsilon=\tau^2\). Then the normalized target has integral
powers of \(\epsilon\), and \(y(-\tau)=-y(\tau)\).
The order of the marked weight modulo \(Q\) is even because
\(A\notin\mathbb Z\). Its effective central minus element identifies
the two charts over the involution of \(\tau\), including the marked
packet. Whenever the competing central order is even as well, combine
\(\tau\mapsto-\tau\) with the competing central minus translation.
It commutes with any packet pairing. On an odd-degree family stable
under this action some odd-degree field factor is invariant, by
counting the exchanged factors in pairs. In that field write
\(\tau=\sigma^e\) with \(e\) odd. The involution fixes the real closed
coefficient field and sends \(\sigma\) to \(-\sigma\). On choosing a
representative it fixes the root letters or inverts them simultaneously.
Inversion is again impossible by the nonzero order vector. Thus the
root letters use only even powers of \(\sigma\), as required. This
also works for an odd-degree comparison across two weights with the
indicated central orders, using the entire competing family. No
similar conclusion about a cross comparison to an odd central order
is needed or asserted here in the half-integral case.

## A common scale forced by the angular variation

For spatial log increments \(X\) set
\[
      g(X)=\epsilon^A\Phi(s\exp X),\qquad
      g_j(X)=\frac{D^j g(0)[X^j]}{j!}.
\]
Use \(\nu\) for Puiseux order, the minimum over coefficients for
polynomials. All \(g_j\) have odd-denominator orders. Indeed all
weights differ by roots, so the scaled vertex monomial is a component
of \(\epsilon^A y\) divided by a nonzero polynomial in root letters.
Every \(g_j\) is this same scaled monomial times a polynomial in root
letters. Their orders have a uniform lower bound by the finite weight
set. Define
\[
   q_*=\max_{j\ge2}\frac{1-\nu g_j}{j-1},\qquad
   H(X)=\operatorname{res}\,
        \epsilon^{-1-q_*}\sum_{j\ge2}g_j(\epsilon^{q_*}X),
       \qquad B=\nabla H .
 \tag{3}
\]
Here the residue is taken after allowing rational exponents. We first
justify the positive maximum, then prove the following conclusions.

There are two alternatives.

1. In the first case \(q_*=1-\nu g_2\ge1\). Thus \(q_*\) itself has odd denominator.
   In this case \(B\) is a nonzero **ordinary harmonic polynomial vector** even in
   the presence of moving root walls. Equivalently \(\Delta H\) is
   constant, possibly nonzero. The linear part \(B_1\) is nonzero.
2. In the second case there is a moving pin, with largest order
   \(b_0=q_*-1/2>0\). Then \(B\) is a pure quadratic gradient in
   **one** variable as described below.

In both cases let \(p=-\operatorname{res}\dot{\log s}\), where a dot means
   \(\epsilon\partial_\epsilon\). If \(q_*>1\), \(B\) is independent
   of the direction \(p\). Always \(B_1v=0\).
   Let \(k\) be the number of elementary divisors of order \(q_*\) in the
   parameter-velocity matrix (4) below, counted with multiplicity.
   Then \(0\le k\le r-1\), with \(k\ge1\) in the first case. The gradient \(B\) is independent of an
   \((r-1-k)\)-dimensional linear space, and \(B_1\) has rank at
   least \(k\).

Indeed \(p\ne0\), since unit root letters cannot give an unbounded
target. Write \(P_c=-\dot{\log s}\). Differentiating the gradient in
the radial parameter gives
\[
         D^2 g(0)P_c=(A-\dot{\ })Dg(0)=A\lambda+O(\epsilon).
\]
It follows that \(\nu g_2\le0\). The maximum in (3) exists and is at
least one since the displayed ratios have limsup at most zero.
In particular \(H\) is a nonzero polynomial with no constant or linear
terms. Temporarily write \(q'=q_*\), with no restriction yet on its
denominator.

Let
\[
    U=[\,\epsilon P_c,\partial_{z_1}\log s,\ldots,
                         \partial_{z_{r-2}}\log s\,] .
 \tag{4}
\]
Work in the valuation ring after a common ramification. These columns
are integral since their orders as torus points are fixed in the
angular parameters. By (1),
\(D^2g(0)\,U=\epsilon[A\lambda,\partial_z Y]+O(\epsilon^2)\),
with independent leading columns. Use Smith reduction on \(U\),
changing its columns by an integral invertible matrix so the new
columns are \(\epsilon^{\beta_i}u_i\) with \(\beta_i\ge0\) and
linearly independent residues \(\bar u_i\). The order of the Hessian
is at least \(1-q'\). Therefore \(\beta_i\le q'\). If equality holds,
\(B_1\bar u_i\) are independent for those columns. If \(\beta_i<q'\),
then \(B_1\bar u_i=0\). In fact **all** terms of \(B\) are independent
of that direction. To see this, contracting \(D^{j+1}g\) with a column
of (4) for \(j\ge2\) gives either an angular derivative of \(D^jg\)
or \(\epsilon(A-\dot{\ })D^jg\). Neither lowers order. Hence
\[
 \nu\big(D^{j+1}g(0)[u_i,-,\ldots,-]\big)
                \ge 1-(j-1)q'-\beta_i > 1-jq'
\]
whenever \(\beta_i<q'\), which proves the claim. For \(P_c\) itself
use \((A-\dot{\ })D^jg\) with no prefactor and the earlier radial
identity. This kills \(p\) in all degrees when \(q'>1\).
Equation (2) gives \(B_1v=0\).

## Root walls and the denominator issue

The Euclidean Weyl radial equation for \(g\) is
\[
     \Delta g+b\cdot Dg=\kappa g,\qquad
     b(X)=\sum_{\alpha>0}
       \frac{s^\alpha e^{\alpha(X)}+1}
            {s^\alpha e^{\alpha(X)}-1}\,\alpha .
 \tag{5}
\]
It follows by applying the ordinary Laplacian to the Weyl alternants
and dividing by the denominator, with \(\kappa\) the character
eigenvalue. We identify covectors with vectors by the invariant metric.
No root is identically one at \(s\), by regularity of the target and
Weyl equivariance. Let \(b_0\) be the largest positive order of
\(s^\alpha-1\), or zero if there is none. First \(b_0<q'\). Indeed
\(Dg(\epsilon^{q'}X)=\lambda+O(\epsilon)\) for any integral \(X\),
where every nonconstant term has order at least one and orders
tend to infinity with degree. A root letter of distance
\(O(\epsilon^{q'})\) from one could be shifted to exactly one by
such a displacement, contradicting regularity of \(\lambda\).

Differentiate (5) spatially and pair with \(\lambda\) at zero.
The respective terms \(\Delta Dg,\ D^2g\,b,\ \kappa Dg\)
have orders at least \(1-2q',1-q'-b_0,0\).
If \(b_0>0\), the remaining term \((Db)^t Dg\) paired with
\(\lambda\) has order **exactly** \(-2b_0\). For
\(s^\alpha=1+\epsilon^{b_0}c_\alpha+\cdots\) its leading sum is
\[
                 -2\sum_\alpha
                   (\alpha,\lambda)^2/c_\alpha^2\ne0 .
\]
This uses the real field and all roots attaining the bound.
Consequently \(b_0\le q'-\tfrac12\). Substituting the scaled
increment and dividing the differentiated equation by
\(\epsilon^{1-2q'}\) gives \(\Delta B=0\) if the inequality is
strict. In the equality case it gives a **nonzero constant**
\(\Delta B\), since the scaled increment is of strictly smaller
magnitude than every pin distance.

There is a point of logic here. The maximum \(q'\) could a priori
have even denominator, so odd denominators for the original letters
alone do not yet imply strict inequality. If the maximum is attained
at \(j=2\) it has odd denominator and we are done. Otherwise \(B_1=0\)
and the column argument shows that \(B\) depends on just one direction.
If the pin bound is strict this is impossible for a harmonic polynomial
gradient with zero linear and constant parts. In the equality case
\(q'=b_0+\tfrac12\), the same argument shows that \(B\) is precisely
quadratic in one real linear form and parallel to its gradient.

More explicitly in that second alternative, putting
\(L=2\sum(\alpha,\lambda)\alpha/c_\alpha^2\) over the maximal
pins gives
\[
      B(X)=\frac{L}{2(L,L)}(L,X)^2,\qquad (L,\lambda)>0 .
\]
Indeed \(\Delta B=L\) by (5). The one-variable direction must
therefore be \(L\) and the formula follows.

## Limits of the reduction

The real radial equation kills the possible harmonic degeneration
in a single variable, but the derivative of a moving pole in its
drift can replace it by the displayed quadratic. Assuming that the
first scale has odd denominator without proving a nonzero leading
Hessian would incorrectly discard precisely this alternative.
A second remaining issue is that a harmonic gradient involving
several variables can have ordinary folds. The conditions above
alone do not exclude a critical image agreeing with the whole
reciprocal sheet of (1).
