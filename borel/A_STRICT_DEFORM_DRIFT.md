# A pure cubic at a pin in the isolated growth pattern

This is a project deduction for the real [strict type A comparison](A_STRICT_SECOND_SESSION.md).
It uses the Weyl alternants, their actual logarithmic derivatives
and the marked first target. A potentially very large pin order
is allowed. The key point for a small scalar is a **real**
discriminant inequality summed over the two signs in a pin cluster.

## Statement and notation

Work in the [real marked chart](A_STRICT_PARITY.md), \(n\ge7\).
Use the competing potential \(g(X)=\epsilon^A\Phi(s\exp X)\),
where \(\Phi\) is the character times its fixed normalization.
Write \(G=\nabla g\), with
\[
    G(0)=\lambda+\epsilon Y+O(\epsilon^2),\qquad
             \gamma=\nu g(0)>0
\]
allowing \(\gamma=\infty\). Logarithmic coordinates extend to
independent variables by common translation. The distinct
entries of the marked weight have one zero, say \(\lambda_o=0\).
All other slots are active. Suppose all active letters have
one growth, different from that of \(o\). Equivalently,
for \(d=\dot{\log s}\), with \(\dot{\ }=\epsilon\partial_\epsilon\),
we have \(\bar d_i=d_A\) on active slots and
\(\Delta=\bar d_o-d_A\ne0\).

Let \(p>0\) be the maximal pin order, \(h=-\nu D^2 g(0)\),
and use the tensors
\[
       J=\epsilon^p D^2g(0),\qquad
       T=\epsilon^{2p}D^3g(0),\qquad
       R=\epsilon^{3p}D^4g(0).
\]
Suppose for some \(\tau>0\) that
\[
       p-h>\tau,\qquad \bar T=c\lambda^{\otimes3},
       \qquad \nu R\ge-\tau,                               \tag{1}
\]
where \(T\) is integral. Then **no such family exists**.

For instance at scale \(\beta=p+\tau\) where the nonconstant
gradient terms have order at least \(2\tau\) and the actual
linear variation order \(\ell=\beta-h\) satisfies
\(\ell>2\tau\), the bounds on \(J,T,R\) follow by changing
scales. Purity of the cubic and the isolated growth assumption
are separate inputs. For \(\gamma\ge p\) it suffices to know
\(\bar J=0,\ \bar T=c\lambda^{\otimes3}\).

## 1. Root coefficients

Use the maximal pin clusters with offsets \(z_i\) satisfying
\(z_i-z_j=\operatorname{res}\epsilon^{-p}\log(s_i/s_j)\)
in each cluster. Set
\[
  D_{ij}=
  \begin{cases}
    (z_i-z_j)^{-2}& i\ne j\text{ in the same pin cluster},\\
    0 & i\ne j\text{ in different clusters},
  \end{cases}
   \qquad D_{ii}=-\sum_{j\ne i}D_{ij}.
\]
This is the Hessian of the reduced log denominator at the
center in displacement \(\epsilon^p X\), by Vandermonde.
The corresponding gradient has entries
\(d_i^0=\sum_{j\ne i}(z_i-z_j)^{-1}\) within each cluster.
The scaled radial equation and its first derivative give
\[
   d^0\cdot\lambda=0,\qquad
   -D\lambda=\kappa\lambda,\qquad
   c=2\kappa/S,\qquad S=\|\lambda\|^2,\quad \kappa>0 .          \tag{2}
\]
Indeed the radial drift is twice the log denominator gradient.
Tracing \(J\) and then the first two slots of \(T\) gives
these equations since \(\bar J=0\) and the scalar eigenvalue
term disappears. The pin Laplacian has strictly positive
energy on \(\lambda\) by distinctness, giving the strict sign.
In particular every pin cluster has coefficient sum zero,
and the only singleton is \(o\). Also
\(0=d^0\cdot\lambda=\kappa\,z\cdot\lambda\).

There are at least two active pin clusters. In fact **some
two active letters have different limiting residues up to common
scaling**. Otherwise the lowest-order character terms all have
the same phase. They are the terms on the exposed face of the
weight polytope, and any two such weights differ by a sum of
active roots since their isolated coordinates agree. Thus the
leading value cannot cancel. It attains the minimum order among
the monomials, contrary to \(\gamma>0\) and the nonzero
leading gradient. This proof needs no numerical height gap.

The first target coordinate \(Y_o\) is nonzero and nonconstant
in the marked angular parameters. Indeed \(\pi Y\) in
\(K=\lambda^\perp\) in the sum-zero space varies with rank
one less than \(\dim K\), with normal varying over a dense
open of \(\mathbb P(K)\) by the marked chart.
The nonzero fixed vector \(e_o-\mathbf1/n\) belongs to \(K\).
A constant \(Y_o\) would make this vector normal everywhere.

## 2. The triangle discriminant when \(\gamma>p\)

Set \(u=\epsilon^p/g(0)\) when the value is nonzero. Use
the numerator evaluation matrix \(B\) at displacement
\(\epsilon^p X\), with powers of the centered exponents
as in [the weighted computation](A_STRICT_DEFORM_PIN.md).
For three distinct slots let
\[
 P_{ij}=B_{ij}B_{ji},\qquad V_{ijk}=B_{ij}B_{jk}B_{ki},
        \qquad S_{ijk}=V_{ijk}+V_{ikj}.
\]
The reference pair is \(P^0_{ij}\) of residue \(-D_{ij}\).
Put \(g_i=G_i(0)\). Exact mixed log derivatives give
\[
 \begin{split}
  P_{ij}&=u^2 g_i g_j-uJ_{ij}+P^0_{ij},\\
  S_{ijk}&=2u^3g_i g_j g_k
       -u^2(g_iJ_{jk}+g_jJ_{ik}+g_kJ_{ij})+uT_{ijk}.
 \end{split}                                                \tag{3}
\]
The mixed squarefree third derivative of the log denominator
is zero by its product over pairs. Cycle products are real,
including when powers in the individual columns require an
extension, since their phase factors cancel. Thus
\[
      S_{ijk}^2-4P_{ij}P_{jk}P_{ki}=(V_{ijk}-V_{ikj})^2\ge0.
                                                               \tag{4}
\]
For \(\gamma=\infty\) first displace the center by
\(\epsilon^b X_*\) with \(b\) arbitrarily large and \(X_*\)
fixed real with \(\lambda X_*\ne0\). The new scalar has
order \(b>p\) and the initial jets and pin residues are
unchanged. This follows from the uniform lower order bound
on all spatial derivatives of the finite exponential sum.
No moving-family identities are needed for this displacement.

Now \(u^{-1}\) has positive order. Divide (4) on three active
slots by \(4u^4(g_i g_j g_k)^2\). The terms in \(u^6\)
and \(u^5\) of the undivided expression cancel **exactly**.
In order \(u^4\) the terms quadratic in \(J\) have zero
residue. The remaining terms give
\[
       c+\frac{D_{ij}}{\lambda_i\lambda_j}
        +\frac{D_{jk}}{\lambda_j\lambda_k}
        +\frac{D_{ki}}{\lambda_k\lambda_i}\ \ge0 .           \tag{5}
\]
Take any active pin cluster \(I\), letters \(i,j\in I\)
of opposite signs and an active \(k\) outside it. Then
\(D_{ij}\le c|\lambda_i\lambda_j|\).

Write \(S_I=\sum_{i\in I}\lambda_i^2\),
\(P_I=\sum_{i\in I,\lambda_i>0}\lambda_i
=\sum_{j\in I,\lambda_j<0}|\lambda_j|>0\).
Sum the eigenvalue equation (2) over positive entries of \(I\).
Internal positive-positive edges cancel, giving
\[
    \kappa P_I
      =\sum_{i+,j-}D_{ij}(\lambda_i+|\lambda_j|)
      \le c P_I S_I .
\]
Thus \(S_I\ge S/2\). There are at least two such clusters,
so there must be exactly two and all these inequalities are
equalities. In particular \(D_{ij}=c|\lambda_i\lambda_j|\)
on every opposite pair in \(I\).

For the largest positive \(\lambda_i\) in this cluster, its
same-sign contribution to the eigenvalue equation is now
\[
    \sum_{j+,\ j\ne i}D_{ij}(\lambda_i-\lambda_j)
         =c\lambda_i\left(\sum_{j+}\lambda_j^2-\lambda_i P_I\right)
         \le0 .
\]
The left side is strictly positive if there is another positive
entry. Thus there is only one. Negating \(\lambda\) gives the
same assertion for negative entries. This leaves just four
active slots, impossible.

## 3. Velocity bounds when \(0<\gamma\le p\)

Put \(D_*=p-\gamma=\nu u\ge0\). The first three scaled
scalar jets have the form used by the
[weighted identities](A_STRICT_DEFORM_PIN.md), with quadratic
coefficient zero and cubic vector \(c\lambda/3\).
The identities through (6) there use only these jets,
the denominator, \(0\le\nu u<p\) and the evaluation matrix
equation. They do not need the old bound \(p<1\).

First, **active radial velocity differences have order at least
\(\gamma\)**. If a first difference occurs at \(0<r<\gamma\),
subtract a common active series \(d_{\rm ref}\) through
all earlier orders, and let \(U_i\) be the residues of
\((d_i-d_{\rm ref})/\epsilon^r\) on active slots. Use the
weight matrix
\[
      \epsilon^{-r}(\operatorname{diag}d-d_o I)
                          (\operatorname{diag}d-d_{\rm ref} I).
\]
The weighted trace-gradient estimate is still of order
at least \(p-r>D_*\), being a linear combination of the
weights \(1,d,d^2\) divided by \(\epsilon^r\).
The residue weight \(f\) has entries \(-\Delta U_i\)
on active slots and zero at \(o\), constant in each cluster.
The conclusion (6) of the weighted identities gives
\[
             (f_i-m_f)(D\lambda)_i=b_f\lambda_i,\qquad
             m_f=\sum f_i\lambda_i^2/S .
\]
By (2) this forces \(f_i\) constant on **every** active
slot, a contradiction.

Likewise, for each fixed-radial angular coordinate derivative
\(\partial\), **active differences of \(\partial\log s\) have
order at least \(\gamma\)**. Subtract a valuation-ring
multiple of \(\dot{\ }\) to make the velocity difference of
\(o\) and one fixed active slot exactly zero. This is possible
because the corresponding radial difference is a unit.
By the radial bound this has no effect on active differences
below \(\gamma\). If any such difference remains, the
modified derivation has velocity of order \(r<\gamma\)
modulo common translation. Divide that velocity by
\(\epsilon^r\). For any valuation-preserving derivation
\(\partial'\) the evaluation equation with
\(W=-\operatorname{diag}(\partial'\log s)/\epsilon^r\)
takes the form
\[
      B^2 W-B W B
       =\epsilon^{p-r}
           (p\,\partial'\log\epsilon\ B-\partial'B).
\]
Thus the same weighted argument applies. The normalized
velocity is constant in residue on every pin cluster, and
the preceding eigenvalue argument again forces active
constancy, impossible. Common translations of logarithmic
velocities are harmless by using sum-zero representatives.

Use the exact radial scalar and tensor identities
\[
 \begin{split}
  G\cdot d&=(\dot{\ }-A)g(0),\\
  Jd&=\epsilon^p(\dot{\ }-A)G(0),\\
  T[d,\cdot,\cdot]&=\epsilon^p(\dot{\ }-A-p)J .
 \end{split}                                                  \tag{6}
\]
The first already excludes \(\gamma>1\) in this range,
because the left side has the nonzero order-one contribution
\(\Delta Y_o\) and no other contribution at that order.

## 4. The tie \(\gamma=p\)

Write \(\Gamma=\operatorname{res}\epsilon^{-\gamma}g(0)\)
and subtract from \(d\) its entry at a fixed active slot.
The active residues after division by \(\epsilon^p\)
are \(U_i\) with \(U_i-U_j=p(z_i-z_j)\) in each pin cluster,
by differentiating the series of the ratio. Therefore
\(\lambda\cdot U=0\) by (2) and the zero sum per cluster.
If \(p<1\), the first identity of (6) would require
\((p-A)\Gamma=0\), impossible as \(A>1\). Thus \(p=1\)
and
\[
                        \Delta Y_o=(1-A)\Gamma.
\]
The other identities of (6), with \(\bar J=0\) and the
pure cubic, give
\[
     J_{io}=-\epsilon^p A\lambda_i/\Delta+o(\epsilon^p),
        \qquad T_{ijo}=o(\epsilon^p).
\]
Take opposite active letters \(i,j\) in a single pin cluster.
The reference pair involving \(o\) has order strictly
above \(2p\) by its different growth. Write \(u_0=1/\Gamma\).
Formula (3) now gives
\[
 \begin{split}
    P_{io}/\epsilon^p &\longrightarrow (u_0/\Delta)\lambda_i,\\
    S_{ijo}/\epsilon^p &\longrightarrow
                       (2u_0^2/\Delta)\lambda_i\lambda_j,\\
    P_{ij} &\longrightarrow u_0^2\lambda_i\lambda_j-D_{ij}.
 \end{split}
\]
For example the two contributions to the first limit are
\(u_0^2Y_o\) and \(u_0 A/\Delta\), times \(\lambda_i\).
Consequently the residue of (4) on \(i,j,o\) after dividing
by \(\epsilon^{2p}\) is
\(4u_0^2\lambda_i\lambda_j D_{ij}/\Delta^2<0\).
This contradicts reality.

## 5. The large scalar \(0<\gamma<p\)

Let \(D_*=p-\gamma>0\). We first show
\[
                              D_*\le\tau .                    \tag{7}
\]
If \(D_*>\tau\), choose two active slots \(i,j\) with
different limiting residues as in §1. Then the reference
pair has order at least \(2p\), also after differentiation
in the pin displacement. Formula (3) gives
\(\nu P_{ij}>D_*+\tau\) using (1). Its derivatives at
the center in the displacement variables satisfy
\[
 \nu\partial_i P_{ij}=\nu\partial_j P_{ij}=D_*,
              \qquad \nu\partial_{ij}P_{ij}\ge D_*-\tau .
\]
Indeed differentiating \(u\) gives \(-u^2g_i\) in slot \(i\),
and differentiating \(J\) and \(T\) gives \(T\) and \(R\).
Thus the first derivatives are led by \(-uT_{iij}\)
and \(-uT_{ijj}\), with nonzero residues after dividing
by \(u\). These orders contradict
\[
         P_{ij}\partial_{ij}P_{ij}
             -(\partial_i P_{ij})(\partial_j P_{ij})=2P_{ij}^3
\]
from the [pair identity](A_STRICT_CHANGE_PAIR.md). This
proves (7), in particular \(h<\gamma\).

As in §4 subtract a common active component of \(d\) and
now let \(U_i\) be the active residues at order \(\gamma\).
Put \(L_*=\sum_{i\ne o}\lambda_i U_i\). We claim \(L_*\ne0\).
It is immediate from (6) for \(\gamma<1\), and \(\gamma>1\)
was excluded in §3. For \(\gamma=1\) use any fixed-radial
angular coordinate derivative \(\partial\) and let
\(v=\partial\log s\). Subtract \(\eta d\) from \(v\)
to annul the difference of \(o\) and one active slot.
By §3, \(v-\eta d=O(\epsilon^\gamma)\) in sum-zero coordinates.
Applying the **unscaled** Hessian gives a vector of positive
order since \(h<\gamma\). But its exact value is
\(\partial G-\eta(\dot G-A G)\), forcing
\(\bar\eta=0\). Hence \(\bar v=0\).

Symmetry of the Hessian gives
\[
                 A\partial g(0)=(\dot G)\cdot v-(\partial G)\cdot d .
\]
At order one this reads \(A\partial\Gamma=-\Delta\partial Y_o\).
If \(L_*=0\), (6) gives \((1-A)\Gamma=\Delta Y_o\).
Since \(\Delta\) is an order difference, it is constant
under the angular derivatives. The two equations would
make \(Y_o\) constant, impossible. This proves the claim.

By (6), after the common active subtraction,
\[
 J_{io}=o(\epsilon^\gamma),\qquad
 T_{ijo}=-\epsilon^\gamma
         (c L_*/\Delta)\lambda_i\lambda_j+o(\epsilon^\gamma).
\]
This includes zero leading coefficient if a second slot is \(o\).
As \(G_o=O(\epsilon)\) and \(\gamma\le1\), (3) yields for
all distinct active \(i,j\)
\[
 P_{io}=o(\epsilon^p),\qquad
 S_{ijo}/\epsilon^p\longrightarrow
           -\frac{c L_*}{\Gamma\Delta}\lambda_i\lambda_j\ne0 .
                                                               \tag{8}
\]
The two orientations of each triangle through \(o\)
therefore have product of order strictly above \(2p\)
and sum of order exactly \(p\). Exactly one has order \(p\).
Draw \(i\to j\) if it is \(V_{oij}\).

There is no directed triangle in this tournament, since
\[
         V_{oij}V_{ojk}V_{oki}=P_{oi}P_{oj}P_{ok}V_{ijk}.
\]
The last triangle is integral by its sum and product
in (3). The right side thus has order strictly above \(3p\).
On the other hand every row of the arrow weights
\(\operatorname{res}(\epsilon^{-p}V_{oij})\) sums to zero.
Indeed
\[
        \partial_o P_{oi}=(B_{ii}-B_{oo})P_{oi}
                                    +\sum_{j\ne i,o} V_{oij}.
\]
All diagonal entries are integral, and differentiating (3)
shows the left side is \(o(\epsilon^p)\) by
\(T_{ooi}=o(\epsilon^\gamma)\) and the estimates just used
in (8). A finite tournament without directed triangles is
transitive. Its penultimate vertex has one outgoing arrow,
contradicting the zero row sum. This finishes the proof.

The [independent controls](tools/check_a_strict_deform_drift.py)
expand the triangle discriminant before passing to residues,
test the cluster inequalities and tie, and verify the
tournament obstruction. The geometric and order arguments
above are project deductions, not published assertions.
