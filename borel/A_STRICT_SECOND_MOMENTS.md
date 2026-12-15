# Two velocity moments force the isolated scalar tie

This is a project deduction for the
[strict type A comparison](A_STRICT_SECOND_SESSION.md).
It replaces the case divisions after (4) in
[the first active velocity proof](A_STRICT_SECOND_LARGE.md)
and the use of the [four-cycle bound](A_STRICT_DEFORM_BLOCK.md)
in this step. The main point is to keep the diagonal contribution
of the isolated letter when differentiating the active block.

## 1. Statement

The marked weight \(\lambda\) has pairwise distinct entries
in sum-zero letter coordinates, with \(\lambda_o=0\).
Call all other entries active. The active letters have common
growth, and for \(d=\dot{\log s}\) the residue of \(d_o-d_i\)
is the same \(\Delta\ne0\) for all active \(i\).
The dot denotes \(\epsilon\partial_\epsilon\) with the
independent angular variables fixed. We have
\[
   g(X)=\epsilon^A\Phi(s\exp X),\qquad
   G=\nabla g(0)=\lambda+\epsilon Y+O(\epsilon^2),
   \quad A>1,\quad Y_o\ne0,\qquad
   g(0)=\epsilon^\gamma(\Gamma+o(1)),\quad 0<\gamma<p ,
\]
where \(p\) is the largest positive pin order and \(\Gamma\ne0\).
Use the integral three-jet hypothesis (1) of the first active
velocity proof. In particular, for \(J=\epsilon^p D^2g(0)\)
and \(T=\epsilon^{2p}D^3g(0)\),
\[
 \bar J=k\lambda\lambda^t,\qquad
 \bar T_{ijk}=\lambda_i\lambda_j b_k+
              \lambda_j\lambda_k b_i+\lambda_k\lambda_i b_j .
\]
Here and below \(k\) as a scalar may vanish. On active slots
write \(m_i=b_i/\lambda_i\), and put \(S=\|\lambda\|^2\).

The negative pin Laplacian \(D\) on the maximal pin clusters
satisfies
\[
      b=a\lambda-2D\lambda/S,\qquad
           3a=k^2+4\lambda^tD\lambda/S^2,\qquad D\lambda\ne0 .
\]
These are the Weyl trace identities (2) of the first active
velocity proof.

**Theorem.** All active radial log velocity differences have
order at least one, and necessarily
\[
       \gamma=1<p,\qquad (1-A)\Gamma=\Delta Y_o,\qquad
                \lambda\cdot d=o(\epsilon).
\]
No restriction is imposed on individual entry orders of
the matrix of the Weyl numerator.

## 2. Rescaling at the first active velocity

Take \(t\) to be the minimum of \(1,\gamma\) and the orders
of all active differences of \(d\). Thus \(0<t<p\).
Subtract a common series from \(d\) to write
\(d_i=\epsilon^t F_i\) on active slots, with integral \(F_i\)
and residues \(f_i\) satisfying \(\sum\lambda_i^2 f_i=0\).
This translation changes no relevant identity.
The \(f_i\) are constant on each maximal pin cluster.
Let
\[
       L=\sum\lambda_i f_i,\qquad
       \sigma^2=\sum\lambda_i^2 f_i^2/S,\qquad
       c=-L/\Delta,\qquad u=\epsilon^p/g(0).
\]
In particular \(b\cdot f=aL\). Let \(B\) be the pin matrix
of the numerator, \(B^0\) its denominator reference.
Use the notation \(P_{ij}=B_{ij}B_{ji}\) and
\(V_{ijl}=B_{ij}B_{jl}B_{li}\) also with repeated indices.
The radial contractions with \(d\) give
\(J_{io}/\epsilon^t\to ck\lambda_i\),
\(T_{ijo}/\epsilon^t\to c\lambda_i\lambda_j(m_i+m_j+a)\)
and \(T_{ioo}=o(\epsilon^t)\).

We recall the resulting orders, to make explicit that the
case \(t=1<\gamma\) is allowed. For active \(i,j\),
\[
 \frac{P_{oi}}{u\epsilon^t}\to-ck\lambda_i,\qquad
 Q_{ij}=\operatorname{res}\frac{V_{oij}}{u\epsilon^t},
 \qquad
 Q_{ij}+Q_{ji}=c\lambda_i\lambda_j(m_i+m_j+a)\quad(i\ne j).
                                                               \tag{1}
\]
Indeed use (3) of the first active velocity proof, with
\(G_o=O(\epsilon)\) and \(\nu u=p-\gamma>0\).
The two pair products through \(o\) and integrality of
\(P_{ij}\) supply the product bound giving both individual
triangle bounds. The reference terms through \(o\)
have strictly greater order, since the reference pairs
cost more than \(2p\) and the reference triangle sum
is zero on distinct slots. On the diagonal **retain**
\[
                Q_{ii}=\operatorname{res}\frac{B_{ii}P_{oi}}
                                                     {u\epsilon^t} .
\]
This is allowed to be nonzero.

Two identities for this matrix are
\[
             \sum_j Q_{ij}=0,\qquad
             \sum_j (f_j-f_i)Q_{ji}=0.                       \tag{2}
\]
For the first, use the pin displacement derivative
\[
            \partial_oP_{oi}=\sum_{j\ {\rm active}}V_{oij}
                                           -B_{oo} P_{oi}.
\]
The derivative is \(o(u\epsilon^t)\) by direct differentiation
of \(P_{oi}=P^0_{oi}+u^2 G_oG_i-uJ_{oi}\) using
\(T_{ioo}=o(\epsilon^t)\), \(J_{oo}=O(\epsilon^t)\),
\(J_{oi}=O(\epsilon^t)\), and \(\partial_o u=-u^2G_o\).
Also \(B_{oo}=O(\epsilon^p)+O(u\epsilon)=o(\epsilon^t)\).

For the second, use the \(o,i\) entry of
\(B[B,d]=\epsilon^p(\dot B-pB)\) before gauging,
multiply by \(B_{io}\) and divide by \(u\epsilon^{2t}\).
The term with \(B_{oo}\) drops out by the strict estimate
just given. The differentiated term is \(O(\epsilon^{p-t})\)
after division by (1) and preservation of orders, hence
zero in residue. This is the incoming
[moment argument](A_STRICT_ROUTE_MOMENT.md) with diagonal
and general quadratic included.

## 3. A skew part supported on the maximal pins

Use the active block \(M=B_{\rm act,act}\), and define
\[
 R=M[M,F],\qquad
 E_{ij}=\operatorname{res}
          \frac{M_{ij}R_{ji}-M^0_{ij} R^0_{ji}}{u}.
\]
We claim
\[
                       E=E^\circ+\Delta Q,\qquad
                    (E^\circ)^t=-E^\circ,                    \tag{3}
\]
where \(E^\circ\) is supported on pairs inside maximal
pin clusters and vanishes if \(t<\gamma\). Indeed the
radial equation gives
\[
 R_{ji}=\epsilon^{p-t}(\dot B_{ji}-pB_{ji})
              +\epsilon^{-t}(d_o-d_i)B_{jo} B_{oi} .
\]
The second term contributes \(\Delta Q_{ij}\) as claimed.
In the first term the scalar \(\epsilon^{p-t}/u\)
has order \(\gamma-t\ge0\). Each differentiated product
is bounded by its pair order (or diagonal square order).
Off the pins both pair products have positive order.
For skewness add the two orientations. This differentiates
the pair discrepancy and subtracts \(2p\) times it,
which gives zero residue since actual and reference
pairs agree in residue. The same argument applies to
the diagonal squares. In particular the indicated
quotients defining \(E\) are integral even on the tie
\(t=\gamma\).

Let \(\mathcal E^{[1]},\mathcal E^{[2]}\) denote the
residues of the trace-gradient errors with weights \(F,F^2\).
Use zero at \(o\). By the
[weighted identity](A_STRICT_DEFORM_PIN.md), (1) and (5),
\[
 \begin{split}
    \mathcal E^{[1]}_i &=2 f_i(D\lambda)_i+2\xi\lambda_i,\\
    \mathcal E^{[2]}_i &=2(f_i^2-\sigma^2)(D\lambda)_i+2\eta\lambda_i
 \end{split}                                                   \tag{4}
\]
for scalars \(\xi,\eta\). For the second line subtract
the scalar weight \(\sigma^2 I\), whose error is identically
zero. The \(b\) terms cancel by the weighted means,
and \(D\) commutes in residue with the cluster-constant
diagonal weights.

The same errors can be computed on the active blocks
alone. Every omitted summand involves a loop times a
pair or a triangle through \(o\), hence is
\(O(u\epsilon^t)\) before division. Expand the
matrix identities for the first and second powers of \(F\)
as in (3) of that weighted proof. We get
\[
 \mathcal E^{[1]}_i=\sum_j E_{ij},\qquad
 \mathcal E^{[2]}_i=
       \sum_j\big((f_i+f_j)E_{ij}+(f_i-f_j)E_{ji}\big) .
                                                               \tag{5}
\]

## 4. Eliminating the extra term

Suppose \(L\ne0\). Some maximal pin cluster has nonzero
coefficient sum, since \(f\) is constant within each.
Sum the first identity of (4) on this cluster. By (2),
(3) and (5) the left side sums to zero. Since the
pin Laplacian has zero column sums there, \(\xi=0\).

At each active \(i\), (2)–(5) give
\[
 \begin{split}
   \mathcal E^{[2]}_i-2 f_i\mathcal E^{[1]}_i
     &= \Delta\sum_j (f_j-f_i)(Q_{ij}-Q_{ji})\\
     &= \Delta\sum_{j\ne i}(f_j-f_i)(Q_{ij}+Q_{ji})\\
     &=-L^2\lambda_i(m_i+2a).
 \end{split}
\]
The first equality uses the support of \(E^\circ\), the
second the incoming moment. In the last use (1),
\(\sum\lambda_j=\sum b_j=0\) and \(\sum b_j f_j=aL\).
Inserting \(m_i=a-2(D\lambda)_i/(S\lambda_i)\) now yields
\[
   2(f_i^2+\sigma^2+L^2/S)(D\lambda)_i
                                      =(2\eta+3aL^2)\lambda_i .
\]
Summation on the same cluster gives \(2\eta+3aL^2=0\).
The coefficient on the left is strictly positive, forcing
\(D\lambda=0\), a contradiction.

Thus \(L=0\). If \(t<\min(1,\gamma)\), (3) has zero
skew part and \(Q=0\) by the strict bounds from (1)
and its product estimate. Both errors vanish. The first
of (4) implies \(\xi=0\) by summing with weights
\(\lambda_i\) separately on each maximal cluster.
Indeed \(f\) has mean zero for the squared coefficients,
and each cluster energy is nonnegative. A common
nonzero \(\xi\) would require strict energies and a
single strict sign of \(f\) everywhere. Thus \(f=0\)
on every nonsingleton. The second equation similarly
gives \(\eta=0\) using the mean of \(f^2-\sigma^2\),
so \(\sigma^2=0\) on taking a nonsingleton. This
contradicts the choice of \(t\) as a first difference.

Consequently \(t=\min(1,\gamma)\). Taking that order
in \((\dot{\ }-A)g(0)=G\cdot d\) gives
\[
   0=L=(\gamma-A)\Gamma\,\mathbf1_{\gamma\le1}
                       -\Delta Y_o\,\mathbf1_{\gamma\ge1}.
\]
Since \(A>1,\ \Delta\Gamma Y_o\ne0\), the asserted tie
and order-one velocity bound follow.

The full argument uses only three spatial derivatives
at the pin center. Diagonal terms are essential. Dropping
\(Q_{ii}\) from the row sum in (2) would discard a term
with possible nonzero residue when \(k\ne0\).
