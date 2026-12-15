# Full-matrix check of the two moments and the weak threshold

This independent project calculation checks the
[radial moments](A_STRICT_SECOND_MOMENTS.md) and their
[fixed-ratio continuation](A_STRICT_SECOND_CLOSE.md).
It uses full evaluation matrices throughout. The diagonal
residues of the isolated-slot triangles are essential even
though no cut between the two orders of the pin Hessian
is needed for the radial moments.

## 1. The two radial moments

Use exactly the hypotheses and notation of the radial moments.
In particular \(o\) is isolated, \(\lambda_o=0\),
\(0<\gamma<p\), \(u=\epsilon^p/g(0)\), and
\(t\) is the minimum of \(1,\gamma\) and all active radial
velocity difference orders. In particular \(0<t<p\).
After common subtraction write
\[
   d=\epsilon^t F+d_o E_{oo},\quad F_o=0,\quad
   \bar d_o=\Delta,\qquad \bar F_i=f_i,\quad
   \sum_i\lambda_i^2 f_i=0,\quad L=\sum_i\lambda_i f_i.
\]
We use diagonal notation for velocities and \(E_{oo}\)
for the coordinate projector. For \(B\) and its reference
\(B^0\), use \(P_{ij}=B_{ij}B_{ji}\) and
\(V_{ijl}=B_{ij}B_{jl}B_{li}\), **allowing repeated indices**.

By radial contraction of the pin jets and the mixed log
identities (3) in [the first velocity argument](A_STRICT_SECOND_LARGE.md),
\(P_{oi}=O(u\epsilon^t)\) and each \(V_{oij}=O(u\epsilon^t)\)
for active \(i,j\). Indeed the limits of
\(J_{io}/\epsilon^t,T_{ijo}/\epsilon^t\) are respectively
\(-kL\lambda_i/\Delta\) and
\(-L\lambda_i\lambda_j(m_i+m_j+a)/\Delta\), using
\(b\cdot f=aL\) by pin constancy of \(f\).
The two off-diagonal orientations have sum of the indicated
order and product \(P_{oi}P_{ij}P_{jo}\).
The reference terms are strictly later by the gap of \(o\)
and \(t\le\gamma\). Also
\(B_{oo}=O(\epsilon^p)+uG_o=O(u\epsilon^t)=o(\epsilon^t)\).
Define
\[
       Q_{ij}=\operatorname{res}\frac{V_{oij}}{u\epsilon^t},
       \qquad Q_{ii}=\operatorname{res}
                          \frac{B_{ii}P_{oi}}{u\epsilon^t}.
\]
For distinct active \(i,j\),
\[
      \Delta(Q_{ij}+Q_{ji})=-L\lambda_i\lambda_j(m_i+m_j+a).
                                                               \tag{1}
\]

Both required sums follow from **opposite entries of one
matrix equation**. Use
\(B[B,d]=\epsilon^p(\dot B-pB)\) before gauging.

* Multiply entry \(i,o\) by \(B_{oi}\). This gives
  \(\sum_{j\ne o}(d_o-d_j)V_{oij}=O(\epsilon^p P_{oi})\).
  Divide by \(u\epsilon^t\) to obtain \(Q\mathbf1=0\),
  including the \(j=i\) summand.
* Multiply entry \(o,i\) by \(B_{io}\). Divide by
  \(u\epsilon^{2t}\). The differentiated term is
  \(O(\epsilon^{p-t})\), and
  \((d_i-d_o)B_{oo}P_{oi}\) disappears by the strict
  \(B_{oo}\) bound. Thus \(\sum_j(f_i-f_j)Q_{ji}=0\).

Here the order estimate for a differentiated entry times
its reverse uses only that the radial derivative preserves
orders, also for a zero entry.

## 2. The skew part

Form the full \(R=B[B,F]\), with \(R^0\) similarly,
and put
\[
       E_{ij}=\operatorname{res}
                \frac{B_{ij}R_{ji}-B^0_{ij}R^0_{ji}}u .
\]
Entries involving \(o\) vanish by the previous triangle
orders, directly on expanding the commutator. On active
indices, including equal ones, the exact full-matrix
identity is
\[
    R_{ji}=\epsilon^{p-t}(\dot B_{ji}-pB_{ji})
                       +\epsilon^{-t}d_o B_{jo}B_{oi}.
\]
This differs from the active-submatrix version by the use
of \(d_o\) in place of \(d_o-d_i\), immaterial after taking
residue. Hence on the active slots
\[
                         E=K+\Delta Q
\]
where \(K\) is skew and supported within maximal pin clusters.
Indeed \(\epsilon^{p-t}/u\) has order \(\gamma-t\ge0\).
The differentiated pair products are bounded by the original
pair orders. Adding opposite directions differentiates the
pair discrepancy and subtracts \(2p\) times it, which vanishes
in residue including on diagonal squares. Off the maximal
clusters the pair orders are positive. Thus all entries defining
\(E\) are integral before reduction. When \(t<\gamma\) one
has \(K=0\).

For the two trace-gradient residues \(e^{[1]},e^{[2]}\) of the
[weighted calculation](A_STRICT_DEFORM_PIN.md) with \(F,F^2\),
respectively, the matrix identities there give
\[
 \begin{split}
   e^{[1]}_i&=\sum_j E_{ij}=(K\mathbf1)_i,\\
   e^{[2]}_i&=\sum_j((f_i+f_j)E_{ij}+(f_i-f_j)E_{ji})
                        =2 f_i e^{[1]}_i+\Delta(Q f)_i .
 \end{split}
\]
The last equality follows by pin constancy and both directed
sums. By those same sums and (1),
\[
        \Delta(Q f)_i
          =\Delta\sum_{j\ne i}(f_j-f_i)(Q_{ij}+Q_{ji})
          =-L^2\lambda_i(m_i+2a).
\]
The sign uses \(d=\dot{\log s}\), and the second \(a\) uses
\(\sum_j b_j f_j=aL\).

Equations (4) of the radial moments therefore give
\[
 \begin{split}
  (K\mathbf1)_i &=2 f_i(D\lambda)_i+2\xi\lambda_i,\\
  (f_i^2+\sigma^2+L^2/S)(D\lambda)_i
              &=(\eta+3aL^2/2-2\xi f_i)\lambda_i .
 \end{split}                                                   \tag{2}
\]
If any maximal cluster has nonzero \(\lambda\)-sum, sum
the first equation there to get \(\xi=0\), then the second
to obtain \(\eta+3aL^2/2=0\). Since \(D\lambda\ne0\) and
the field is real, \(\sigma^2=0\), hence \(f=0\).
Otherwise pin constancy alone gives \(L=0\). This proves
\(L=0\) in general, including both values of \(k\).
At \(t<\gamma\), \(K=0\) and the two directed sums imply
both trace-gradient errors vanish. Applying the weighted
mean sign argument first to \(f\), then to \(f^2\), gives
\(f=0\) also in this case. Thus \(t=\min(1,\gamma)\)
and the scalar identity gives precisely
\[
    \gamma=1<p,\qquad (1-A)\Gamma=\Delta Y_o,\qquad
                          \lambda\cdot d=o(\epsilon).
\]
There is no inference that \(f\) must vanish on this last
tie if all clusters are centered.

## 3. The fixed-ratio continuation

I checked the hypotheses where the radial moments enter
[the closing argument](A_STRICT_SECOND_CLOSE.md).
For the angular derivative chosen there, the velocity
before any order division is bounded, and its residues are
constant on each pin cluster. Its first two weighted errors
vanish by the commutator gain \(p>p-1\) and integrality of
diagonal entries and pair products. This gives its constant
residue on all active slots. The mixed scalar identity has
the sign \(A\partial\Gamma=Y_o v_*-\Delta\partial Y_o\);
thus \(Y_o v_*=\partial\Gamma\ne0\) by the tie.
In particular the adjustment coefficient is a unit.

For \(k\ne0\), [the singleton proof](A_STRICT_SECOND_SINGLETON.md)
applies to this fixed-ratio velocity and gives order at
least \(p\). The derivative identities in §1 of the
[pin transfer](A_STRICT_SECOND_FINAL_PIN.md) therefore
apply. Its §4 explicitly permits earlier radial shifts.
In the two-slot transfer the reverse matrix has the same
rank by the reciprocal formula in size two, so one obtains
the same \(\tau a=-2d\) test on **both** clusters chosen
from distinct groups. This matches the
[interpolation check](A_STRICT_ROUTE_PIN_REVIEW.md).

For \(k=0\), a fixed-ratio velocity of order at least \(p\)
would give \(VG-A(V\log\epsilon)G=o(1)\), contradicting the
unit adjustment. Suppose it has order \(r<p\). The
[velocity moments](A_STRICT_CHANGE_MEANS.md) give both
\(\lambda\)-sums and both \(b\)-sums on each strict clique,
hence on unions of them. It is important to enlarge the
cliques in this case by including the threshold
\(2d_{ij}=D_*=p-1\). At equality \(P_{ij}=P^0_{ij}+o(u)\)
has the exact reference order \(D_*\), since \(k=0\).
Across the larger cliques \(P_{ih}=o(u)\). Thus opposite
orientations at \(l,l'\) in any third-vertex clique give
\[
 V_{ihl} V_{il'h}P_{ll'}=P_{ih}V_{hll'}V_{il'l}.
\]
The right costs strictly more than \(2D_*+2d_{ll'}\):
one triangle costs at least \(D_*\) and the other at least
\(2d_{ll'}\), including when the third-vertex clique
contains \(i\) or \(h\). The latter internal bound follows
from the triangle sum and the product bound \(4d_{ll'}\).
This proves the required common orientation and excludes
two-step paths inside a clique as seen from any exterior
anchor. No directed cycle test involving four distinct
cliques is needed.

In the [sink calculation](A_STRICT_DEFORM_SINK.md), §3,
the conclusion for an unequal pair of velocities now holds
on these enlarged cliques. Indeed a nonzero
\(t_i=m_i+m_h/2\) at such a pair forces \(i\) to receive
an arrow, since \(W_{ihl}=W_{hli}\). In the only possible
partition \(2+1+1\) with at least three velocities, both
singletons have equal nonzero \(t_i\), so lie on opposite
sides. Both paired slots must have the opposite value,
forcing their coefficient sum zero by the nonzero pin
Laplacian on a pair. The two singleton velocities then
coincide by the two sums, excluding that partition.
Thus an unequal pair forces identically zero \(m\) on
both cliques. Since \(\lambda\cdot b>0\), there is a
clique with some nonzero \(m\) and at least one other
clique by the distinct limiting groups. All velocities
must agree, a contradiction. I found no gap at the
threshold or in this transfer from the radial tie.
