# Independent audit of the vanishing pin quadratic

This project deduction uses
[the isolated-letter block comparison](A_STRICT_DEFORM_BLOCK.md)
and [the clique moment calculation](A_STRICT_CHANGE_MEANS.md).
We give a direct proof using a fixed-ratio angular derivative.
The hypotheses on the fourth derivative enter only for
acyclicity. We do not require the actual leading Hessian
to have rank one. In particular a zero projected cubic
coefficient causes no loss in the argument.

## 1. Angular velocity

Assume the three-jet condition of
[the first velocity proof](A_STRICT_SECOND_LARGE.md) with
\(k=0,\ \gamma=1<p\), and \(\Delta Y_o=(1-A)\Gamma\).
Let \(D_*=p-1,\ u=\epsilon^p/g(0)\) and use \(P,V\)
for the pin matrix products. With \(J=\epsilon^pD^2g(0)\)
assume some \(\eta>0,\ \eta<D_*\) satisfies
\[
    \nu J\ge\eta,\qquad
    \nu(\epsilon^{3p}D^4g(0))\ge-\delta,\qquad
                           D_*+4\eta>\delta .                \tag{1}
\]
The [anchor proof](A_STRICT_DEFORM_ANCHOR.md) treats
several stronger estimates. Only the original first
velocity result is used below for the isolated slot.

Take any valuation-preserving derivation \(\partial\)
with \(\partial\log\epsilon\) integral and fixing the
isolated-to-active ratio for one chosen active letter.
We prove every active difference has order at least
\(p\) in this velocity. Suppose the minimum order \(r\)
is less. Use the centered velocity residues \(f_i\)
of the clique moment calculation. A **group** means
a class of active letters with the same limiting residue
after common rescaling. A **clique** means a class obtained
by \(2d_{ij}<D_*\) including the diagonal, with \(d_{ij}\)
the reference edge cost. A **cluster** is a maximal pin
cluster, including singletons. Clusters refine cliques,
and cliques refine groups. There are at least two groups
by noncancellation of the exposed character terms if all
active ratios reduce to one.

Write \(m_i=b_i/\lambda_i\) on active slots, so
\[
      m_i=a-\frac{2(D\lambda)_i}{S\lambda_i},\qquad
      a=\frac{4\lambda^tD\lambda}{3S^2}<0,\quad
      S=\|\lambda\|^2 .
\]
Here \(D\) is the negative pin Laplacian.
The clique calculation gives
\[
    \sum_{l\in C}\lambda_l=\sum_{l\in C}\lambda_l f_l
     =\sum_{l\in C}\lambda_l m_l
     =\sum_{l\in C}\lambda_l m_l f_l=0                       \tag{2}
\]
on each clique \(C\). Its skew matrix proof works with
\(k=0\). In particular the individual entries before
division by \(u\) agree with the reference modulo order
\(D_*\) by the comparison of triangles, pairs and loops.
Skewness follows by differentiating pair products with
the extra factor of order \(p-r>0\). In (1) of that proof
the second weighted expression reduces to twice \(Ef\)
since the coefficient of \(E_{ij}\) after skewness
is \(f_i+f_j-(f_i-f_j)=2f_j\). The constancy of this
matrix between distinct clusters uses that a triangle
with two entries in one cluster has order \(2d_{ij}\)
when the third entry is elsewhere in the same clique.
Thus the strict logarithmic derivative gain survives
for every \(r<p\). These checks justify using (2)
and the centered coefficient formula there.

## 2. Exterior sources

Fix a slot \(j\) in group \(J_0\). Draw \(i\to l\)
on the active slots outside \(J_0\) if \(V_{jil}/u\)
has nonzero residue. Pairs between distinct groups
have order at least \(D_*+\eta\) by (1), the mixed
log formula and \(2p>D_*+\eta\). For every triple
meeting two or more groups put
\(W_{ijl}=\operatorname{res}(V_{ijl}/u)\). The triangle
sum and product give
\[
     W_{ijl}+W_{ilj}=\lambda_i\lambda_j\lambda_l(m_i+m_j+m_l),
                  \qquad W_{ijl}W_{ilj}=0 .
\]
The graph is acyclic by the four-cycle calculation of
the block proof. Indeed a directed cycle of length three
would give a triangle of negative cost by multiplying
the three products through \(j\). A four-cycle would
give cost at most \(-4\eta\), below the bound
\(\min(0,D_*-\delta)\) by (1). A longer shortest cycle
would require \(m_i+m_j/2\) to change sign across
every chord, impossible by the connected, nonbipartite
chord graph and the existence of the arrows.

No two-step path \(i\to l\to i'\) can have endpoints
in the same clique. In the identity
\[
     V_{jil}V_{jli'}P_{ii'}=P_{jl}V_{jii'}V_{ili'}
\]
the left side costs \(2D_*+2d_{ii'}\) for such a path.
The right side costs at least
\(2D_*+\eta+2d_{ii'}\). In fact the active triangle
\(V_{ili'}\) costs at least \(2d_{ii'}\) by the sum
bound \(D_*\) and the product bound \(4d_{ii'}\).
For the latter, at least one of \(d_{il},d_{li'}\)
is at least \(d_{ii'}\), and each pair cost is at
least \(\min(2d_{ab},D_*)\).

Assume some slot outside \(J_0\) has \(f_i\ne f_j\).
Take a source \(i\) of the induced graph on these slots.
For this pair the repeated derivative and the commutator
at the \(j,i\) entry give
\[
  \sum_{l\ne i,j} W_{ijl}=-\lambda_i^2\lambda_j(2m_i+m_j),
                 \qquad \sum_{l\ne i,j}(f_i-f_l)W_{ijl}=0 .    \tag{3}
\]
These are (7) of [the shift proof](A_STRICT_ROUTE_SHIFT.md)
with indices interchanged and active sums. Their derivation
needs only that the crossing pair cost exceed \(D_*\).
In the commutator the isolated entry has bounded normalized
velocity by the fixed ratio, and its triangle is \(o(u)\)
by the first velocity proof.

For \(l\notin J_0\), every nonzero term has \(f_l=f_j\)
by the source choice. Within \(J_0\) consider one clique
\(C\) at a time. In the graph at \(i\), all its members
adjacent to \(j\), excluding \(j\) itself, lie on the
same side of \(j\). Otherwise there is a forbidden
two-step path. Thus either all \(W_{ijl}\) there are zero,
or all equal
\(\lambda_i\lambda_j\lambda_l(m_i+m_j+m_l)\),
including zero values. In both cases
\(\sum_{l\in C\setminus\{j\}} (f_l-f_j)W_{ijl}=0\)
by (2), since the missing \(j\) term in this weighted sum
vanishes. Consequently (3) forces \(2m_i+m_j=0\).

## 3. Exceptional velocities

If this construction applies at every \(j\), the finite
set of values \(m_j\) is closed under multiplication by
\(-1/2\). This would make every value zero, whereas
\(\sum_i\lambda_i^2m_i=-2\lambda^tD\lambda/(3S)>0\).

Otherwise all velocities outside some group \(I\)
equal \(f_0\) for one slot of \(I\) of velocity \(f_0\).
There also exist slots in \(I\) of other velocities by
the definition of \(r\). The set of slots outside \(I\)
together with those in \(I\) of velocity different from
\(f_0\) is closed under the source construction.
Consequently \(m=0\) on this set.

By (3) of the clique moment proof, each nonsingleton
cluster \(N\) has
\[
             m_i=M_N-\frac{(M_N-a)v_N}{\lambda_i},
       \quad v_N=\sum_{i\in N}\lambda_i/|N|,\quad M_N>a
\]
where \(M_N\) depends only on the velocity on the cluster.
Every exterior cluster is nonsingleton since \(a<0\).
There \(m_i=0\) identically, so \(M_N=0\) by distinctness.
This holds for every nonsingleton cluster of velocity
\(f_0\). Some \(m_i>0\) by the positive weighted sum.
Its cluster \(N\) must then be a nonsingleton in \(I\)
with velocity \(f_0\) and \(v_N\ne0\).

By §3 of the clique moment proof its clique contains at
least two other clusters. For slots \(j,l\) in any two
of them, §4 gives that
\(\lambda_i(m_i+m_j+m_l)\) is constant for \(i\in N\).
For this step the ratio of the two triangles based at
different \(i\)'s agrees with reference to relative order
at least \(D_*-2\max(d_{ij},d_{il})\). The triangle
order is strictly larger than this subtracted maximum
\(2\max(d_{ij},d_{il})\), because the three distances
are positive, the largest occurs twice and its double
is below \(D_*\). Hence the conclusion holds for arbitrary
distinct clusters within the clique. Since \(M_N=0\),
it gives \(m_j+m_l=0\) for all such choices. Every other
cluster thus has constant \(m\), so every other nonsingleton
has zero coefficient sum. By (2) there must be a singleton
among the other clusters. Taking \(j\) there gives
\(m_l=-a>0\) throughout a different cluster with constant
\(m\). This is impossible, since constant \(m\) on
nonsingletons here is zero and singletons have value \(a\).

This contradicts the assumption \(r<p\). The corrected
angular derivative fixing one isolated ratio has order
at least \(p\). Choose the original derivative moving
\(Y_o\). The correction has unit coefficient by §1 of
[the last pin proof](A_STRICT_SECOND_FINAL_PIN.md).
Its differentiated gradient equation requires \(J\)
to have nonzero residue, contradicting \(k=0\).

## 4. Applicability

I also checked the separate
[sink proof](A_STRICT_DEFORM_SINK.md).
The orientation \(V_{ihl}=V_{hli}\) in its (3)
gives a sink when the two velocities differ and
\(2m_i+m_h\ne0\). In the partition \(2+1+1\),
the two singleton values of \(t\) are equal and nonzero,
so the singletons are on opposite sides. Each remaining
vertex must be nonadjacent to at least one of them,
hence the two remaining \(t\)'s coincide.

Write \(h=-\nu D^2g(0)\). By the exchange bound
\(C>2\), so \(p>h\ge\rho>C-1>1\) under \(k=0\).
In the [augmented case](A_STRICT_SECOND_AUGMENT.md)
write \(a_{\rm ang}\) for the angular order.
At \(a_{\rm ang}<\alpha\),
\(\eta=a_{\rm ang}-\delta>0\) works by §4 of the block
proof. At equality use \(\eta=p-h\). Then \(2\delta<1\)
gives \(D_*>1-\delta>\delta\). The potential at
\(2\delta\) has no quartic term since its gradient
is purely radial and its Laplacian affine.
This supplies (1) in the pure cubic case too.

In the [tangent-normal comparison](A_STRICT_CHANGE_TANGENT.md)
\(2\delta\le m<1\), and the degree-three gradient estimate
gives (1) with \(\eta=p-h\). In the
[radial-order case](A_STRICT_ROUTE_GENERAL.md) with
\(h=\rho,\ q>\alpha,\ \alpha>2\delta\), §5 supplies
the pure pin cubic and fourth derivative estimate
with \(2\delta<1\). The other radial-order subcases
there already yield contradictions. For the
[transverse cubic](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md)
the remaining \(\ell>2\tau\) gives
\(p-h=\ell-\tau>\tau\) and the fourth derivative order
at least \(-\tau\), by regrading degree three of the
gradient. This is directly the
[pure cubic test](A_STRICT_DEFORM_DRIFT.md).
Thus the case split needs no further pin Hessian
hypothesis.
