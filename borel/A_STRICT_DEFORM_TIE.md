# The isolated letter with a central scalar of order at least the pin order

This project deduction treats the general three-jet pin condition
in the real [strict type A chart](A_STRICT_PARITY.md). It includes
a nonzero pin Hessian. The angular and adjusted radial orders do
not enter the result itself. We use them elsewhere to obtain its
hypotheses.

## Statement

Mark a strictly dominant \(\lambda\) for \(\mathrm{SL}_n\),
\(n\ge7\), at height \(A=A_\lambda\ge A_\mu\), with \(\mu\)
the competing strict weight. Use the scaled scalar
\(g(X)=\epsilon^A\Phi_\mu(s\exp X)\) and gradient \(G=\nabla g\)
from the [growth-gap proof](A_STRICT_DEFORM_HEIGHT.md), with
\[
 G(0)=\lambda+\epsilon Y+O(\epsilon^2),\qquad \gamma=\nu g(0).
\]
The logarithmic coordinates extend by common translation.
Assume the only inactive letter is \(o\), with \(\lambda_o=0\),
and its growth differs from the common growth on the active
letters. Write \(p>0\) for the largest pin order. Suppose
\(\gamma\ge p\), allowing infinity, and
\[
 \epsilon^{-p}(g(\epsilon^p X)-g(0))
   =L+\tfrac12 h L^2+\tfrac12 L^2(b\cdot X)+o(1)
         \quad\text{through degree three},\qquad L=\lambda\cdot X .
                                                               \tag{1}
\]
When \(\gamma>p\) the
[balanced first-meeting proof](A_STRICT_DEFORM_MEETING.md)
deduces coefficientwise boundedness of \(G(\epsilon^p X)\)
from these same hypotheses. No higher jet bound is assumed
in either scalar range.

**Theorem.** These conditions are impossible.

The [weighted argument](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md),
§5, gives this isolated growth pattern in the application,
using the same first-meeting proof when \(\gamma>p\).
Here we prove \(p\le1\), obtain boundedness on the tie
and then exploit the omitted exponent in the original alternant.

## 1. Pin coefficients

Let \(D\) and \(d^0\) be the log denominator Hessian and
gradient in residue, as in §1 of the
[pure cubic proof](A_STRICT_DEFORM_DRIFT.md). In each
maximal pin cluster choose offsets \(z_i\) with
\(z_i-z_j=\operatorname{res}\epsilon^{-p}\log(s_i/s_j)\).
Thus \(D_{ij}=(z_i-z_j)^{-2}\) within a cluster, zero
between clusters, and the diagonal gives row sums zero.
Write
\[
 S=\lambda\cdot\lambda,\qquad V=-\lambda^t D\lambda>0.
\]
The scaled Weyl radial equation at the center and its
first derivative as in [the triangle test](A_STRICT_ALTERNATE_TRIANGLES.md)
give
\[
   hS=-2d^0\cdot\lambda,\qquad
   b=-2D\lambda/S+b_0\lambda,\qquad b_0=h^2/3-4V/(3S^2).
                                                               \tag{2}
\]
A useful consequence is that \(b\parallel\lambda\)
implies
\[
 b=b_*\lambda,\quad -D\lambda=\kappa\lambda,\qquad
           3b_*=h^2+2\kappa/S,\qquad \kappa=V/S>0 .            \tag{3}
\]
In particular \(b_o=0\) always.

At least two active letters differ in residue after common
rescaling. Indeed otherwise the exposed weight terms have
one phase and could not cancel, as in the pure cubic proof.
Thus there are at least two active clusters. Call their
singleton slots active outsiders. The coordinate \(Y_o\)
is nonzero since the marked output projected to
\(\lambda^\perp\) has varying normal and rank one less
than the dimension of that space.

Write \(d=\dot{\log s}\) with \(\dot{\ }=\epsilon\partial_\epsilon\),
and \(\Delta=\bar d_o-\bar d_i\ne0\) for active \(i\).
Use \(J=\epsilon^p D^2g(0)\) and \(T=\epsilon^{2p} D^3g(0)\).
The following identities use the full family:
\[
 \begin{split}
 G(0)\cdot d&=(\dot{\ }-A)g(0),\\
 Jd&=\epsilon^p(\dot{\ }-A)G(0),\\
 T[d,\cdot,\cdot]&=\epsilon^p(\dot{\ }-A-p)J .
 \end{split}                                                    \tag{4}
\]
Subtracting a common scalar from \(d\) does not change the left sides.

For \(g(0)\ne0\) let \(u=\epsilon^p/g(0)\) and use the
numerator evaluation matrix \(B\) at displacement scale \(p\),
as in the [weighted identities](A_STRICT_DEFORM_PIN.md).
If \(g(0)=0\), replace it and the jets for determinant
calculations alone by those at a generic displacement
\(\epsilon^N X_0\) with arbitrarily large \(N\). Its scalar
has order \(N\), since \(G(0)\) reduces to \(\lambda\), and
the jet comparisons below survive by the finite exponential
sum. In all cases put
\[
 P_{ij}=B_{ij}B_{ji},\qquad V_{ijk}=B_{ij}B_{jk}B_{ki},
       \qquad S_{ijk}=V_{ijk}+V_{ikj}.
\]
With \(g_i=G_i(0)\), the exact mixed log derivatives give
\[
 P_{ij}=u^2g_i g_j-uJ_{ij}+P^0_{ij},\qquad
 S_{ijk}=2u^3g_i g_jg_k-u^2\sum_{\rm cyc}g_i J_{jk}+uT_{ijk},
                                                               \tag{5}
\]
on distinct slots. The reference has
\(\bar P^0_{ij}=-D_{ij}\), and pairs meeting \(o\)
have reference order greater than \(2p\). The triangle
products are real since the fractional column phases cancel.

## 2. How an early active radial difference can occur

Suppose \(0<r<p\) is the first order of a difference of
active entries of \(d\). Subtract a common active series
through all earlier orders and let \(U_i\) be the active
residues at order \(r\). Then after a further common
subtraction at order \(r\),
\[
       U_i=0\text{ on nonsingleton clusters},\qquad
                \sum_{i\ne o}\lambda_i^2 U_i=0.              \tag{6}
\]

Indeed use the weight
\[
     \epsilon^{-r}(\operatorname{diag}d-d_o I)
                        (\operatorname{diag}d-d_{\rm ref} I)
\]
where \(d_{\rm ref}\) is the common active series.
For \(\gamma=p\), formulae (1)–(6) of the weighted identities
apply with error of order at least \(p-r>0\) since
\(u\) is a unit. For \(\gamma>p\) use §5 of the
[recentered weighted argument](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md)
with \(0<\eta<\min(1,p-r,\gamma-p)\) and recenter at
scale \(p+\eta\). The divided gradient estimate there
now has order at least \(p+\eta-r>2\eta\). The new
logarithmic velocity differs only at order \(p+\eta\)
and the residue of the weight is unchanged. The remaining
comparisons use only that the weight is integral and
constant in residue on each pin cluster. Both methods give
\[
        (f_i-m_f)(D\lambda)_i=b_f\lambda_i,\qquad
           m_f=\sum_i f_i\lambda_i^2/S
\]
for a scalar \(b_f\), with \(f_i=-\Delta U_i\) on
active slots. Multiplying by \(\lambda_i\) and summing
over each cluster gives \(b_f=0\) by the opposite
weak signs on either side of the weighted mean. Every
nonsingleton cluster has strictly negative Laplacian
pairing on \(\lambda\). Subtracting the common mean
therefore gives (6).

We will show that \(r<1\) and \(r=1<p\) are both
impossible. By (4) and (6), for \(r\le1,\ r<p\),
\[
 \lambda\cdot U=-\mathbf1_{r=1}\Delta Y_o,\qquad
                  b\cdot U=b_0\,\lambda\cdot U,              \tag{7}
\]
using only active entries in these pairings. In particular
for \(r=1\) two or more active outsiders are required.
Here (4) also gives the following useful rule. In the cases
where \(r=1<p\), **adjoin \(o\) to the outsider list**,
using its actual small value \(g_o=\epsilon Y_o+O(\epsilon^2)\)
to normalize mixed products. Without this case use only
the active slots in the normalized list. On distinct
slots in the list,
\[
 \frac{J_{ij}}{g_i g_j}\to h,\qquad
 \frac{T_{ijk}}{g_i g_jg_k}\to b'_i+b'_j+b'_k,\qquad
 b'_i=b_i/\lambda_i\ (i\ne o),\quad b'_o=b_0.                 \tag{8}
\]
In fact \(J_{io}/\epsilon\to h\lambda_iY_o\) by (4),(7).
The third tensor contracted with \(U\) similarly gives
\(T_{ijo}/\epsilon\to Y_o\lambda_i\lambda_j(b'_i+b'_j+b_0)\).
This last calculation allows \(i=j\) active. Moreover
\(J_{oo},T_{ooi}=o(\epsilon)\) by the same contraction
since the residue tensors vanish on \(o\). All reference
pairs involving \(o\) still vanish in residue after division
by the small letter. If \(r<1\), without adjoining \(o\),
the same calculations give
\(J_{io},T_{ijo}=o(\epsilon^r)\), since both pairings in
(7) vanish.

## 3. At most two outsiders when \(\gamma>p\)

Here we count outsiders in the normalized list just
defined. For distinct slots in distinct pin clusters put
\[
 A_{ijk}=\frac{V_{ijk}}{u^3g_i g_jg_k}.
\]
Both orientations are integral with residue one by their
sum and product in (5), since \(u^{-1}\) has positive
order and (8) holds. By expanding the discriminant
\(S_{ijk}^2-4P_{ij}P_{jk}P_{ki}\) as in §2 of the
[pure cubic proof](A_STRICT_DEFORM_DRIFT.md), the following
residue exists and satisfies
\[
 R_{ijk}=\operatorname{res}\tfrac u2(A_{ijk}-A_{ikj}),\qquad
 R_{ijk}^2=e_i+e_j+e_k,\quad e_i=b'_i-h^2/4 .                \tag{9}
\]
For clarity, after normalizing by \(u^6(g_i g_jg_k)^2\),
the terms of degrees zero and one in \(u^{-1}\) cancel
identically. At degree two the three normalized \(J\)
entries tend to \(h\), giving \(9h^2-12h^2\). The
normalized reference pairs have zero residue and the
\(T\) contribution is \(4\sum b'_i\). This proves (9),
also for the adjoined letter.

For four slots in distinct clusters the exact multiplicative
identity
\[
            V_{aij}V_{ajk}V_{aki}=P_{ai}P_{aj}P_{ak}V_{ijk}
\]
divided by its reverse and taken through order \(u^{-1}\)
gives
\[
                    R_{aij}+R_{ajk}+R_{aki}=R_{ijk}.         \tag{10}
\]
Indeed each normalized triangle has residue one and the
first difference from its reverse is exactly what (9)
measures.

Suppose \(i,j,k\) are three outsiders. Their \(e\)'s
are equal to \(e_0=b_0-h^2/4\), with \(3e_0\ge0\).
There is an active \(a\) with \(e_a>e_0\), since
\(\sum_{i\ne o}\lambda_i^2(e_i-e_0)=2V/S>0\).
The three terms on the left in (10) have the same absolute
value strictly greater than that of the right side.
A sum of three real numbers of the same absolute value
cannot have smaller absolute value. This contradiction
proves the bound.

## 4. Outsiders on the tie \(\gamma=p\)

Put \(u_0=\bar u=1/\Gamma\), where
\(\Gamma=\operatorname{res}\epsilon^{-p}g(0)\), and \(k=u_0-h\).
Write
\[
 m_i=b'_i-u_0h+2u_0^2/3,\qquad m_0=b_0-u_0h+2u_0^2/3.
\]
For the normalized list, (5) gives mixed products
\[
 \frac{P_{ij}}{u g_i g_j}\to k
              \quad\text{in different pin clusters},\qquad
 \frac{S_{ijk}}{u g_i g_j g_k}\to m_i+m_j+m_k.                \tag{11}
\]
For all active slots the loops and pairs are integral, as
are all triangle products by their sums and products.
A triangle through \(o\) has zero residue if \(o\)
has not been adjoined, since all its mixed jets involving
\(o\) have zero residue. For triples in distinct clusters
in the list define
\(y_{ijk}=\operatorname{res}(V_{ijk}/(u g_i g_j g_k))\).
These exist since opposite terms have bounded sum and
product. For two outsiders \(i,j\) of the list,
\[
  -3m_0\lambda_i
       =u_0 k(\lambda_j-\lambda_i)
                  +\sum_{l\ne i,j}y_{ijl}\lambda_l.           \tag{12}
\]
Here terms with \(l\) outside the list are omitted.
This follows from
\(\partial_i P_{ij}=(B_{jj}-B_{ii})P_{ij}+\sum_l V_{ijl}\)
in the pin displacement, divided by \(u g_i g_j\).
The normalized derivative follows by differentiating (5).
If \(o\) occurs, the formulas with repeated indices after (8)
supply exactly this derivative, including zero when \(i=o\).
The reference derivatives vanish after normalization since
both slots are outsiders and any pair involving \(o\)
has order above \(2p\). The loops on these slots reduce to
\(u_0\lambda_i\).

### Nonzero \(k\)

The [three-outsider proof](A_STRICT_ALTERNATE_TRIANGLES.md),
§§2–4, gives at most two outsiders here as well. We detail
the transfer. On triples in three different clusters,
the normalized products have opposite product \(R=u_0k^3\ne0\)
and sums (11). The multiplicative identity used in (10)
now reads \(y_{aij}y_{ajk}y_{aki}=R y_{ijk}\).
For three outsiders \(i,j,l\) and an exceptional slot
\(a\) with \(m_a\ne m_0\), this gives three equal factors
\(x\) with \(x^3=R y_{ijl}\), exactly as in that proof.
If another slot \(b\) has \(m_b=m_0\), the three ratios
of entries \(B_{as}/B_{bs}\) for \(s=i,j,l\) have
distinct residues after common scaling, by the same
opposite products.
Choose the initial triple to include \(o\)
if adjoined, so \(a,b\) are both active. In the three
equations involving \(a,b,s\), divide the triangle sum
and the two pair products by \(g_s\) before reducing.
All resulting coefficients are the same as in §3 there.
Two distinct squared ratios give a unit determinant for
the entries on \(a,b\). The three distinct ratios then
force \(m_a+2m_0=0\), contradicting \(x^3=R y_{ijl}\)
as there. Thus all remaining slots in the list are exceptional.
Finally the three cyclic equations (12) apply with their
actual limiting coefficients. These are a nonconstant real
triple even when one is zero, and all coefficients in the
list sum to zero. The cyclic comparison in §4 there forces
\(3m_0=2y_{ijl}\), the same contradiction as in that proof.

### Zero \(k\)

Here \(m_0=-4V/(3S^2)\ne0\). We will show (6) cannot
have a nonzero \(U\), without bounding the number of
outsiders. When there is at most one active outsider,
this follows from (6) alone.

For any triple of outsiders exactly one orientation has
\(y_{ijl}=3m_0\) and the other is zero, by (11) and
the vanishing normalized pair products. These orientations
define a cyclic order on the outsider list. Indeed for
any fixed outsider \(i\), declare \(j<l\) on the others
if \(y_{ijl}\ne0\). This gives a tournament without
directed triangles, by the multiplicative identity in
(10) after normalization, whose right side now vanishes.
Thus the tournament is transitive. For \(j<l<s\)
the orientation \(j,s,l\) is impossible, as the
tournament at \(l\) would have the directed triangle
\(i\to j\to s\to i\). Thus the cyclic order starting
with \(i\) agrees with all the triples.

For active outsiders \(i,j\), the radial evaluation
equation gives
\[
    \sum_s B_{is}B_{sj}B_{ji}(d_j-d_s)
       =\epsilon^p(\dot B_{ij}-pB_{ij})B_{ji}.
\]
The right side has order above \(r\) since the pair
is integral and \(r<p\). The terms for \(s=i,j\)
do not contribute at order \(r\) since the pair has
zero residue. Taking coefficients at \(r\) gives
\[
       U_j\sum_{s\ne i,j,o}\bar V_{isj}
          =\sum_{s\ne i,j,o}\bar V_{isj} U_s
                     +\Delta\operatorname{res}
                                      (\epsilon^{-r}V_{ioj}).
                                                               \tag{13}
\]
For \(r<1\) the last term is zero. Indeed by (5),(7)
the pair products through \(o\) and the triangle sum
are \(o(\epsilon^r)\), so each orientation is too.
For \(r=1\) the last term uses the adjoined slot and
is zero whenever \(y_{ioj}=0\).

Take \(i\) to be the immediate predecessor of \(j\)
in the cyclic order, when that predecessor is active.
This also applies to a two-element list using the other
slot. There is no outsider \(s\) between them, so the
right side of (13) is zero by (6). The coefficient of
\(U_j\) on the left is \(-3m_0 u_0\lambda_i\lambda_j^2\ne0\)
by (12) in the reverse order. Thus \(U_j=0\) for all but
at most the single active outsider preceded by \(o\).
Equation (6) kills this last possibility too.

### Consequence in every case

In the at-most-two cases of §§3–4, for \(r<1\), (6)
and (7) give two independent equations on two distinct
nonzero entries, hence \(U=0\). For \(r=1<p\),
there are at least two active outsiders and \(o\) is
adjoined, violating the bound. Together with the
zero-\(k\) argument, this excludes every first active
difference with \(r<p,\ r\le1\). If \(p>1\), the
order-one term \(\Delta Y_o\) in (4) would stand
alone, impossible. Therefore
\[
              p\le1,\qquad d_i-d_j=O(\epsilon^p)
                              \quad(i,j\text{ active}).        \tag{14}
\]

## 5. Boundedness at the tie

We prove that \(G(\epsilon^p X)\) is bounded even when
\(\gamma=p\). From now on \(U_i\) denotes the active
residue offsets of \(d\) at order **\(p\)** after common
subtraction. Put
\[
    L_*=\lambda\cdot U,\quad Y_*=\mathbf1_{p=1}Y_o,\qquad
    X_* = A+hL_*+u_0\Delta Y_* .
\]
By (4) and (14),
\[
       L_*+\Delta Y_*=(p-A)\Gamma,\qquad
                   X_*=p-k L_* .                              \tag{15}
\]
For active \(i,j\) the remaining identities in (4) give
\[
 \begin{split}
   J_{io}/\epsilon^p&\to -(A+hL_*)\lambda_i/\Delta,\\
   T_{ijo}/\epsilon^p&\to
      -((A+p)h\lambda_i\lambda_j+\bar T[U,i,j])/\Delta .
 \end{split}                                                   \tag{16}
\]
Here \(U_o\) can be set to zero. Also \(J_{oo},T_{ooi}\)
are \(o(\epsilon^p)\). Consequently
\[
      P_{io}/\epsilon^p\to u_0 X_*\lambda_i/\Delta,\qquad
      V_{oij}=O(\epsilon^p)
\]
by (5) and the product of opposite orientations.

If \(X_*\ne0\), use the diagonal gauge with entries \(B_{io}\)
on active slots and one at \(o\), conjugating by the inverse
on the left. The new active off-diagonal entries are
\(V_{oij}/P_{oi}\), integral by the displayed orders.
The last column off the diagonal is all ones and the
last row off the diagonal consists of \(P_{oi}\).
Thus the whole matrix is integral in this gauge.

### Vanishing \(X_*\)

Here \(k\ne0\), \(L_*=p/k\), and the pair products
meeting \(o\) have order strictly above \(p\). Set
\[
             C_{ij}=\operatorname{res}
                    (\epsilon^{-p}V_{oji}),\qquad C_{ii}=0 .
\]
Substituting (16) and \(X_*=0\) into (5) gives
\[
 \begin{split}
 W_{ij}&=-\frac{u_0}{\Delta}\big\{
          h(2p-u_0 L_*)\lambda_i\lambda_j+\bar T[U,i,j]\big\},\\
 C_{ij}+C_{ji}&=W_{ij}\quad (i\ne j),\qquad
     \sum_i C_{ij}=0,\qquad \sum_j C_{ij}=-W_{ii}.              \tag{17}
 \end{split}
\]
Indeed the row and column equations use respectively
\(\partial_iP_{io},\partial_oP_{oi}\) at order \(p\).
These give \(-W_{ii}\) and zero by differentiating (5),
including when \(p=1\). The reference derivatives have
strictly greater order. The matrix \(W\) has the form
\(\lambda t^t+t\lambda^t\) by (1).

We use the directed graph in §3 of the
[translated Euler calculation](A_STRICT_DEFORM_OMITTED.md).
Here are the checks allowing that argument for either
sign of \(c_*=u_0 k\). Write an arrow \(i\to j\) for
\(C_{ij}\ne0\). No reverse pair or directed triangle
occurs, since the corresponding products of \(V\)'s
contain the same number of pairs through \(o\), each of
order above \(p\), times an integral pair or triangle.
For a path \(i\to j\to l\) with distinct vertices one has
\[
 V_{oji}V_{olj}P_{il}=P_{oj}V_{oli} V_{jil}.
\]
The right side has order above \(2p\), so
\[
                   0=\bar P_{il}=c_*\lambda_i\lambda_l-D_{il}.
\]
Thus the endpoints are in the same cluster and
\(|z_i-z_l|=1/\sqrt{|c_*\lambda_i\lambda_l|}\).
All predecessors of a vertex with a successor have one
sign of \(\lambda\) because their products with that
successor have the fixed sign of \(c_*\). This is the
only sign information needed in that graph proof.

For completeness put \(t_i'=t_i/\lambda_i\).
Adjacency is equivalent to \(t_i'+t_j'\ne0\) by (17),
sinks have \(t_i'=0\), and any vertex with predecessors
has at least two. A cycle would have alternating clusters
by the path rule. Inside one cluster its vertices would
have no neighbor in another, forcing equal \(t_i'\) there
and thus a complete orientation, impossible without a
directed triangle. For two alternating clusters choose
a cycle vertex with \(t_i'\ne0\). A second cycle vertex
in its cluster must have the opposite value since both
have all neighbors in the other cluster. No third vertex
in their cluster could be nonadjacent to both. Yet a
cycle vertex in the other cluster needs two predecessors
and a distinct successor there. This proves acyclicity.

If some \(t_i'\ne0\), any vertex of largest absolute
value is a source by the predecessor sign condition
and the zero column sum. There are exactly two sources:
they are nonadjacent, so at most two with opposite
nonzero values, and the first nonsource in a topological
order needs two predecessors. Both sources \(a,b\)
therefore point to every other vertex, which has
strictly smaller absolute value. At most two vertices
can receive an arrow from a nonsource, since each must
have the prescribed distances from both \(a,b\), whose
ratio is \(\sqrt{|\lambda_b/\lambda_a|}\). All other
nonsources receive just from \(a,b\) and hence have
the same nonzero value by
\[
       (\lambda_a+\lambda_b)t'_i=-(\lambda_a-\lambda_b)t'_a .
\]
There can be at most one of these since they cannot be
adjacent. This accounts for at most five active slots,
a contradiction. Thus \(W=0\).

As \(L_*\ne0\), (17) gives \(b=b_*\lambda\) and
\(3b_*=(u_0-2k)h=h(h-k)\). Comparing with (3),
\[
                          \kappa=-khS/2>0.                    \tag{18}
\]

### A bounded gauge even on this locus

Every pair between active clusters has nonzero product
in residue. Within a cluster put an undirected edge when
\(\bar P_{ij}=c_*\lambda_i\lambda_j-D_{ij}\ne0\).
At least one active cluster is connected in this graph.
In fact every cluster has both signs since its coefficient
sum vanishes by (3). For \(c_*>0\) all opposite pairs
are edges. For \(c_*<0\) all same-sign pairs are edges.
A disconnected cluster \(I\) in the latter case would
therefore have \(D_{ij}=|c_*||\lambda_i\lambda_j|\)
on all opposite pairs. Summing the eigenvalue equation
over positive slots, as in §2 of the
[pure cubic proof](A_STRICT_DEFORM_DRIFT.md), gives
\[
         S_I=\sum_{i\in I}\lambda_i^2=\kappa/|c_*|
                 =(h/u_0)S/2>S/2 ,
\]
because \(h/u_0=1-k/u_0>1\). At most one cluster
can have this property.

Choose such a connected cluster \(I\), one base vertex
in it and one vertex outside. Gauge the active matrix
diagonally so that the base is joined by unit entries
in both directions to every outside vertex and the
chosen outside vertex similarly to every vertex of \(I\).
This is possible by the nonzero products on this tree.
All entries within \(I\) are integral by closing triangles
through the chosen outside vertex. All entries outside
\(I\) are integral by closing triangles through the base.
Every edge of the connected graph inside \(I\) now has
unit entries in both directions. Propagating from the base
along these edges shows that all cross entries are units:
the triangle products give integrality in both directions
and the pair product is a unit.

Finally \(B_{io}B_{oj}=O(\epsilon^p)\) for all active \(i,j\)
in this gauge. Indeed in the radial evaluation identity
\[
               \sum_s B_{is}B_{sj}(d_j-d_s)
                      =\epsilon^p(\dot B_{ij}-p B_{ij})
\]
before gauging, multiply by the same diagonal ratio
on both sides. The right side is now of order at least
\(p\) since differentiation preserves the old entry order.
All active contributions are of this order or later by
(14), while \(d_j-d_o\) is a unit. This proves the bound.
The gauge on \(o\) can therefore make its row and column
integral simultaneously by comparing their minimum orders.

In either case the normalized numerator determinant
\(\det[\exp(X_i B)e_i]_i\) is unchanged by diagonal gauge
and has integral coefficients. The normalized denominator
at scale \(p\) is integral with constant one by Vandermonde.
Thus the quotient is integral as a Taylor series at zero.
Since \(\gamma=p\), this proves the required boundedness
of the full pin-scale gradient.

## 6. The height contradiction

In both scalar ranges let \(F\) be the initial polynomial of
\(\epsilon^{-p}g(\epsilon^p X)\). Its coefficients through
degree three are (1) plus constant \(\Gamma\) on the tie
and zero otherwise. This follows by integrating the bounded
gradient. There are finitely many terms in residue since
the scaled character is a finite exponential sum.

Let \(\mu_*\) be the competing highest or lowest coordinate
according as \(o\) has higher or lower growth. The maximal
individual character pole order is \(H=-\Delta\mu_*\ge A\),
and in fact \(H>A\). Otherwise every scaled spatial derivative
would be integral at zero by the weight expansion. At a
positive pin the limiting gradient would then be unchanged
on moving onto its root wall, impossible by
\(\lambda_i\ne\lambda_j\).

By marking at greater height \(|\Delta|\ge n/2\) as in
§3 of the [growth-gap proof](A_STRICT_DEFORM_HEIGHT.md).
The ordered cut required there holds at scale \(p\le1\)
by strictness. Its generic ratio (2), in the complementary
orientation if \(o\) has lower growth, gives
\[
          \operatorname{res}\epsilon^{-p} G_o(\epsilon^p X)
                                  =\mu_* F(X).                \tag{19}
\]
This is an identity of polynomials because \(F\ne0\).
In particular evaluation and differentiation at zero are
legitimate, including when \(F(0)=0\). With \(U_i\) the
order-\(p\) active offsets of \(d\) as above and
\(L_*=\lambda\cdot U\), (4) gives
\[
 J_{io}/\epsilon^p\to\mu_*\lambda_i,\qquad
                  hL_*=H-A>0 .                               \tag{20}
\]
For \(\gamma>p\) the first identity of (4) and (19) at
zero force \(L_*=0\), impossible.

Now \(\gamma=p\). The same two equations yield
\(L_*=(H-A+p)\Gamma\). Differentiating (19) twice and
using the last identity of (4) gives
\[
                \bar T[U,\cdot,\cdot]=(H-A-p)h\lambda\lambda^t.
\]
Thus \(b=b_*\lambda\), since \(L_*\ne0\). But then
\[
      3b_*=\frac{(H-A-p)h}{L_*}
            =h^2\frac{H-A-p}{H-A}<h^2,
\]
contrary to (3). This completes the proof.

The [independent algebra checks](tools/check_a_strict_deform_tie.py)
verify the discriminant expansion with nonzero Hessian,
the two orientation tests, the mixed coefficients in (17)
and the final scalar contradiction. They do not replace
the valuation or graph arguments. See also the
[review of the proof interface](A_STRICT_DEFORM_TIE_REVIEW.md).
