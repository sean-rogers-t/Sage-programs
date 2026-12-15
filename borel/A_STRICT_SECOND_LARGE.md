# The first active velocity for an isolated letter

These are local deductions for the
[second strict type A comparison](A_STRICT_SECOND_SESSION.md).
Use the marked real family with \(n\ge7\), normalized
scalar \(g\), \(G=\nabla g\), \(G(0)=\lambda+\epsilon Y+
O(\epsilon^2)\). Suppose \(o\) is the unique letter with
\(\lambda_o=0\) and all other letters have the same growth,
different from its growth. Call these other letters active.
Let \(d=\dot{\log s}\), with \(\dot{\ }=\epsilon\partial_\epsilon\),
and write \(\Delta\ne0\) for the residue of \(d_o-d_i\)
on any active \(i\). Let \(p>0\) be the maximal pin order.
Use the general pin jet
\[
 \begin{split}
   J&=\epsilon^p D^2g(0),\qquad
   T=\epsilon^{2p}D^3g(0),\\
   \bar J_{ij}&=k\lambda_i\lambda_j,\qquad
   \bar T_{ijl}=\lambda_i\lambda_j b_l+
                  \lambda_i b_j\lambda_l+b_i\lambda_j\lambda_l.
 \end{split}                                                   \tag{1}
\]
Bars indicate residue and assume both tensors integral.
Here the scalar has order \(0<\gamma<p\), with leading
coefficient \(\Gamma\). Set \(r=\min(1,\gamma)\).

**Conclusions.** All active differences of \(d\) have
order at least \(r\). Write \(z_i\) for the active residues
at that order after subtracting a common active series,
and \(L_*=\sum_{i\ne o}\lambda_i z_i\).

* If \(k\ne0\), then \(L_*=0\), which requires
  \(\gamma=1<p\) and \(\Delta Y_o=(1-A)\Gamma\).
* If \(k=0\) and \(L_*\ne0\), then \(r=\gamma\)
  and not all the internal maximal-pin numerator matrix
  entries at scale \(p\) can have order zero.

Later arguments can use the stronger intermediate statement
that \(L_*\ne0\) is impossible whenever \(z_i\) is the
same on all nonsingleton maximal pin clusters.

## 1. The pin matrices

Use the notation of the [pure cubic calculation](A_STRICT_DEFORM_DRIFT.md),
writing \(D\) for the negative Laplacian with
\(D_{ij}=(y_i-y_j)^{-2}>0\) on distinct indices within a
maximal pin cluster, and zero between clusters, with offsets
\(y_i\) from the leading log differences. Write \(d^0\)
for the pin denominator gradient, with entries
\(\sum_{j\ne i}1/(y_i-y_j)\) in each cluster, and
\(S=\|\lambda\|^2\). The order-zero scalar trace and
its first derivative give
\[
 kS+2 d^0\cdot\lambda=0,\quad
 b=a\lambda-2D\lambda/S,\qquad
 3a=k^2+4\lambda^tD\lambda/S^2 .                             \tag{2}
\]
Indeed trace the first two tensor slots of (1) in the
scaled radial equation, including the drift derivative
\(2D\lambda\). In particular \(b_o=0\),
\(\sum b_i=0,\ D\lambda\ne0\), and \(a<0\) if \(k=0\).
On active slots write \(g_i^*=b_i/\lambda_i\).

Use the scaled numerator matrix \(B\) at scale \(p\),
its reference \(B^0\), and
\(u=\epsilon^p/g(0)\) of order \(D_*=p-\gamma>0\).
For \(i,j,l\) distinct write
\[
  P_{ij}=B_{ij}B_{ji},\quad V_{ijl}=B_{ij}B_{jl}B_{li}.
\]

The diagonal entries are integral with residues \(d^0_i\).
Using \(G=G(0)\), the exact mixed log identities are
\[
 P_{ij}=P^0_{ij}+u^2 G_iG_j-u J_{ij},\quad
 V_{ijl}+V_{ilj}=u T_{ijl}
     -u^2(G_iJ_{jl}+G_jJ_{il}+G_lJ_{ij})+2u^3 G_iG_jG_l .
                                                               \tag{3}
\]
All pairs and oriented triangles are integral by the
product rule \(V_{ijl}V_{ilj}=P_{ij}P_{jl}P_{li}\).
Pair residues are \(-D_{ij}\). A reference pair through
\(o\) has order strictly greater than \(2p\).

## 2. An active block version of the weighted calculation

Suppose the first difference of active velocities occurs
at \(0<t\le r\). We can also take \(t=r\) if all
differences have at least this order. Subtract a common
active reference from \(d\) and write
\(d_i=\epsilon^t Z_i\) on active slots, with
\(Z_i\) integral and \(\bar Z_i=z_i\) constant on every
pin cluster since \(t<p\). Here \(z\) refers temporarily
to this chosen order. The radial identities of the pure
cubic calculation give
\[
  G\cdot d=(\dot{\ }-A)g(0),\quad Jd=\epsilon^p(\dot{\ }-A)G,\quad
        T[d,\cdot,\cdot]=\epsilon^p(\dot{\ }-A-p)J .
\]
Common translation has no effect. Put \(L_*=\lambda\cdot z\)
on the active set. By (2), \(b\cdot z=a L_*\).
Thus for active \(i,j\)
\[
 \frac{J_{io}}{\epsilon^t}\to -\frac{kL_*}{\Delta}\lambda_i,
 \qquad
 \frac{T_{ijo}}{\epsilon^t}\to
       -\frac{L_*}{\Delta}\lambda_i\lambda_j
                       (g_i^*+g_j^*+a),\qquad
 T_{ioo}=o(\epsilon^t).
\]
The second formula includes \(i=j\).
With \(c_*=-L_*/\Delta\), (3) now gives
\[
 \begin{split}
 P_{io}/(u\epsilon^t)&\longrightarrow -k c_*\lambda_i,\\
 (V_{oij}+V_{oji})/(u\epsilon^t)&\longrightarrow
                   c_*\lambda_i\lambda_j(g_i^*+g_j^*+a).
 \end{split}                                                   \tag{4}
\]
Here \(G_o=O(\epsilon)\) and \(t\le1\). In particular both
orientations have order at least \(D_*+t\), strictly greater
if \(L_*=0\).

We claim the first weighted identity below whenever
\(t<\gamma\) or all entries \(B_{ij}\) on nonsingleton
maximal pin clusters have order zero. Under the same
condition, if \(L_*=0\) the second also holds:
\[
 \begin{array}{ll}
 (z_i-m_z)(D\lambda)_i=\eta_z\lambda_i,
      &m_z=\sum_i z_i\lambda_i^2/S,\\
 (z_i^2-m_{z^2})(D\lambda)_i=\eta_{z^2}\lambda_i,
      &m_{z^2}=\sum_i z_i^2\lambda_i^2/S .
 \end{array}                                                   \tag{5}
\]

For the first use the
[weighted trace-gradient identities](A_STRICT_DEFORM_PIN.md)
with weight \(F=\epsilon^{-t}(d-d_o I)d\) on diagonal
matrices. Its residue is \(-\Delta z_i\) on active slots,
zero at \(o\). For \(t<\gamma\) the order bound \(p-t>D_*\)
makes the numerator and reference trace gradients vanish
after division by \(u\). For \(t=\gamma\) we must compare
the two at equality. In that proof the diagonal expressions
for weights \(d,d^2\) are given by (2)–(3) there with
\(R=B^2d-BdB=\epsilon^p(\dot B-pB)\).
After removing \(\epsilon^p\), each term uses only a
diagonal square or pair product, multiplied by velocity
entries and the logarithmic derivative of a matrix entry
minus \(p\). A zero product contributes zero. The residue
of such a logarithmic derivative is the order of the
entry. Thus under the order-zero hypothesis on internal
entries, these residues agree for numerator and reference,
since their diagonal and pair residues agree and the
reference internal entries have order zero. Subtraction
now gives the first identity of (5), exactly as in (6)
of the weighted proof.

For the second identity assume \(L_*=0\). Work with the
active matrix \(A_0=B_{\rm act,act}\) and diagonal \(Z\)
on the active slots. In the trace-gradient calculation
for weight \(Z^2\), extended by zero at \(o\), any omitted
term uses a pair or triangle through \(o\), of order
strictly above \(D_*+t\) by (4). For the active matrix
\[
  (A_0^2Z-A_0 Z A_0)_{ij}
   =\epsilon^{p-t}(\dot B_{ij}-p B_{ij})
       +\epsilon^{-t}(d_o-d_j)B_{io}B_{oj}.
\]
In the diagonal of (3) of the weighted proof, each
added term is multiplied by a reverse entry and bounded
weights, hence is strictly above order \(D_*\) by (4).
The first term works as before, including equality.
The reference has the same estimates, proving (5).

Both \(\eta\)'s when defined are zero. Indeed on each
cluster sum after multiplication by \(\lambda_i\).
The sum of \(\lambda_i(D\lambda)_i\) on that cluster
is nonpositive, strictly negative on nonsingletons.
Using clusters on either side of the weighted average
gives the assertion, including equality if all weights
are the same. Thus the first identity forces \(z_i=m_z\)
on every nonsingleton, and the two together force
constancy on the active set by real variance.

If \(t<r\), the radial scalar identity forces \(L_*=0\),
so variance contradicts this first difference. This proves
the initial order bound. We now take \(t=r\) throughout.
Then
\[
 L_*=(\gamma-A)\Gamma\,\mathbf1_{\gamma\le1}
                       -\Delta Y_o\,\mathbf1_{\gamma\ge1}.   \tag{6}
\]
Thus \(L_*=0\) requires the stated tie since \(A>1\)
and \(Y_o\ne0\) by angular curvature.

## 3. Crossing with a nonzero quadratic

Assume \(k L_*\ne0\). Gauge the full \(B\) by diagonal
conjugation to make \(B_{io}=1\) for every active \(i\).
This makes all entries integral. In fact in this gauge
\(B_{oi}=P_{io}\), and \(V_{oij}=P_{io} B_{ij}\).
Use (4) and the nonzero leading pair coefficient.
The reduction is nilpotent by the original eigenvalues.

On a maximal pin cluster the gauge multipliers all have
the same order. Indeed in the original evaluation basis
\[
          \exp(\epsilon^{-p}\log(s_j/s_i)B)e_i=e_j
\]
by the exponential-column formula, choosing the local
powers consistently. After conjugation this exponential
and its inverse are integral, since its matrix reduces to
a nilpotent before exponentiating. It sends the coordinate
vector to a scalar times the other, the scalar being a
ratio of the multipliers, so the ratio is a unit. In
particular the original entries \(B_{ij}\) within each
cluster have order zero by their unit pair products.

Apply (5) and subtract the common value on nonsingletons
from \(z\). Call an index with \(z_i\ne0\) shifted.
All shifted slots are singletons, and there is at least
one by \(L_*\ne0\). Let \(A_0\) henceforth denote the
**reduced** active matrix in this gauge. Then
\[
 A_0\mathbf1=0,\qquad A_0[A_0,Z]=0,\qquad
 \frac{(A_0)_{ij}}{\lambda_j}+
 \frac{(A_0)_{ji}}{\lambda_i}
             =-\frac{g_i^*+g_j^*+a}{k}\quad(i\ne j).        \tag{7}
\]
Here \(Z=\operatorname{diag} z_i\). For the first identity
take the active-to-\(o\) column of \(B[B,d]\) in residue.
For the second take the active block divided by
\(\epsilon^r\), since the terms through \(o\) have order
\(D_*+r\) and \(p>r\). The gauge is applied after using
the radial matrix equation. Log derivatives in the original
basis preserve order, sufficient for both bounds.
The last equation is (4).

Choose a shifted \(i\) with no incoming arrow from other
shifted slots, drawing \(j\to i\) when \((A_0)_{ji}\ne0\).
Indeed on shifted slots \(g_i^*=a\), and by (7) and
the zero pair residues there are no arrows if \(a=0\).
Otherwise this is a tournament without a directed triangle
by (3), so is transitive.

In fact there is no incoming arrow at \(i\). If \(j\to i\)
then \(z_j=0\), so \(P^0_{ij}=O(\epsilon^{2(p-r)})=o(u)\).
The same holds for its derivative in the pin displacement
\(X_i\). Thus by (3) and (1)
\[
        \frac{\partial_i P_{ij}}{P_{ij}}
           \ \longrightarrow\ (2a+g_j^*)\lambda_i/k .
\]
The right side is nonzero by (7) since the reverse arrow
is absent. But
\(\partial_i P_{ij}=B_{ij}(B^2)_{ji}-2B_{ii}P_{ij}\).
Here \(\bar B_{ii}=0\), while \(A_0[A_0,Z]=0\) gives
\((A_0^2)_{ji} z_i=0\) since no shifted slot points
into \(i\). Terms through \(o\) in the square vanish
in residue, a contradiction.

Apply this same derivative identity to \(P_{io}\).
After division by \(u\epsilon^r\) its right side has
zero residue since column \(i\) of \(A_0\) is zero
and \(B_{oo}\) reduces to zero. Direct differentiation
of (3) gives instead \(-3c_*a\lambda_i^2\), using
\(T_{iio}\) from §2. Hence \(a=0\), and the argument
applies to **every** shifted slot.

Since \(z\) on each nonsingleton was its weighted mean,
the shifted singletons satisfy \(\sum\lambda_i^2 z_i=0\).
Thus there are at least two, say \(i,j\). Choose a
nonsingleton slot \(l\) with \(b_l\ne0\), possible by
(2) since \(a=0\). Then \((A_0)_{il},(A_0)_{jl}\)
are nonzero by (7), and the reverse entries have order
\(D_*\) by the pair products across the shift.
Both directions between \(i,j\) have positive order.
Therefore both orientations on \(i,j,l\) have order
strictly above \(D_*\). This contradicts (3) since
\(\bar T_{ijl}=\lambda_i\lambda_j b_l\ne0\).
This settles \(k\ne0\).

## 4. A tournament when the quadratic vanishes

Suppose now \(k=0,\ L_*\ne0\) and \(z\) is constant
on the nonsingletons. Subtract that constant, again calling
the slots with \(z_i\ne0\) shifted. These slots are
singletons and \(g_i^*=a\ne0\) there. Put
\[
      Q_{ij}=\operatorname{res}\frac{V_{oij}}{u\epsilon^r}.
\]
By (4), \(P_{io}=o(u\epsilon^r)\), so
\[
       Q_{ij} Q_{ji}=0,\qquad
       Q_{ij}+Q_{ji}=c_*\lambda_i\lambda_j(g_i^*+g_j^*+a).
\]
Every row sum of \(Q\) vanishes. Indeed the identity
\(\partial_o P_{oi}=(B_{ii}-B_{oo})P_{oi}
+\sum_{j\ne i,o}V_{oij}\) and (3) give the assertion
using \(T_{ioo}=o(\epsilon^r)\).

Draw \(i\to j\) when \(Q_{ij}\ne0\). No directed
triangle exists, since
\[
        V_{oij}V_{ojl}V_{oli}=P_{oi}P_{oj}P_{ol} V_{ijl}
\]
and \(V_{ijl}\) is integral. The shifted slots therefore
form a transitive tournament. Take its first slot \(i\).
Suppose \(j\to i\), so \(z_j=0\) and \(2a+g_j^*\ne0\).
Then \(j\to l\) for every other shifted \(l\), since
\(i\to l\) and the sum on \(j,l\) is nonzero.
The identity
\[
       V_{jil}=\frac{V_{oji}V_{oil}}{P_{oi}V_{ojl}} P_{jl}
\]
gives the orientation precisely. In fact \(V_{jil}=V_{ilj}\).
The reverse triangle has order strictly above \(D_*\)
by taking the product of the two orientations and using
\(P_{ij}=o(u)\), \(P_{il}=O(1)\), and the strictly
negative order of the fraction. If \(P_{oi}=0\) or
\(P_{jl}=0\), use instead the cleared identity for the
reverse
\[
         V_{ijl}=\frac{P_{oi}V_{ojl}}{V_{oji}V_{oil}}
                            P_{ij}P_{il}.
\]
Thus \(V_{ilj}/u\to\lambda_i\lambda_l\lambda_j(2a+g_j^*)\)
by (3).

Multiply the \(i,j\) entry of \(B[B,d]\) by \(B_{ji}\)
and divide by \(u\epsilon^r\). Its derivative expression
has zero residue since \(P_{ij}=o(u)\) and \(p>r\).
For unshifted active \(l\ne j\) the two pairs on \(i\)
are \(o(u)\), so both triangle orientations are \(O(u)\)
by (3), and the velocity difference contributes zero.
The diagonal products likewise vanish in residue. Thus
\[
  \Delta Q_{ji}
        =-\sum_{l\ne i\ {\rm shifted}}
                  z_l\lambda_i\lambda_l\lambda_j(2a+g_j^*).
\]
By (4) the left side is
\(-L_*\lambda_i\lambda_j(2a+g_j^*)\).
This would give \(z_i\lambda_i=0\), impossible.

Hence \(i\) has no incoming arrows. Its row sum is
\(c_*\lambda_i\sum_{j\ne i}\lambda_j(2a+g_j^*)
=-3c_*a\lambda_i^2\ne0\) by (2), the final contradiction.

The first weighted identity in (5) supplies the common
value on nonsingletons for \(r<\gamma\), or for internal
entries of order zero. This proves all the stated
conclusions.
