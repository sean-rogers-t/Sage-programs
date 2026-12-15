# The incoming velocity moment at the isolated slot

This is a project deduction for the
[first active velocity proof](A_STRICT_SECOND_LARGE.md).
Use its hypotheses and notation. Assume \(k=0,\ L_*\ne0\)
and \(0<\gamma=r\le1,\ \gamma<p\). The common growth on
active slots and the marked precision \(G_o=O(\epsilon)\)
are used below. We impose no order conditions on individual
entries inside a maximal pin cluster.

Let \(t_i=g_i^*+a/2\) on active slots and set \(c=-3a/2>0\).
By (2) there,
\[
 t_i=-c-\frac{2(D\lambda)_i}{S\lambda_i},
 \qquad
 \sum_{i\in I}\lambda_i t_i=-c\sum_{i\in I}\lambda_i
                                                               \tag{1}
\]
on each maximal pin cluster \(I\), including singletons.
The common velocities \(z_I\) on these clusters satisfy
\(\sum_i\lambda_i z_i=L_*\). Here and below sums over
unrestricted indices are on the active set.

Use the oriented triangles
\[
   Q_{ij}=\operatorname{res}\frac{V_{oij}}{u\epsilon^\gamma},
                   \qquad i\ne j.
\]
By (4) of the linked proof, \(P_{oj}=o(\epsilon^p)\),
\(V_{oij}=O(\epsilon^p)\), and
\[
      Q_{ij}+Q_{ji}=c_*\lambda_i\lambda_j(t_i+t_j),
       \quad Q_{ij}Q_{ji}=0,\qquad c_*=-L_*/\Delta\ne0 .
                                                               \tag{2}
\]
An arrow \(i\to j\) means \(Q_{ij}\ne0\).
Every row sum of \(Q\) is zero, as in §4 of that proof.
Indeed the pin derivative \(\partial_o P_{oi}\)
is \(o(\epsilon^p)\) by the pair formula there and
\(T_{ioo}=o(\epsilon^\gamma)\). The same holds for
\((B_{ii}-B_{oo})P_{oi}\), and their difference is
\(\sum_{j\ne i}V_{oij}\).

**Lemma.** Every vertex \(j\) satisfies
\[
  \sum_{i\to j}\lambda_i(t_i+t_j)(z_i-z_j)=0,\qquad
  \sum_{j\to i}\lambda_i(t_i+t_j)(z_i-z_j)=(t_j-c)L_* .
                                                               \tag{3}
\]
Consequently the arrow graph must contain a directed cycle.

For the first equation take the \(o,j\) entry of
\(B[B,d]=\epsilon^p(\dot B-pB)\) in the original
evaluation basis and multiply by \(B_{jo}\). This gives
\[
 \sum_{i\ne j}(d_j-d_i)V_{oij}
    +(d_j-d_o)B_{oo}P_{oj}
     =\epsilon^p(\dot B_{oj}-pB_{oj}) B_{jo}.
\]
The right hand side is \(o(\epsilon^{2p})\) since the
radial derivative preserves the order filtration, including
when an entry is zero. Also \(B_{oo}=O(\epsilon^p)\).
Indeed the reference diagonal has this bound by the
Vandermonde formula and growth separation, and the change
is \(uG_o=O(\epsilon^{p-\gamma+1})\). Hence the displayed
diagonal term is \(o(\epsilon^{2p})\). Divide by
\(u\epsilon^{2\gamma}\), of order \(p+\gamma<2p\).
This proves the first equation by (2).

In the sum over all \(i\), (1) and \(\sum_i\lambda_i=0\)
give
\[
 \sum_i \lambda_i(t_i+t_j)(z_i-z_j)=(t_j-c)L_* .
\]
The incoming terms sum to zero and every nonedge has
\(t_i+t_j=0\). This proves the second equation.

If the graph were acyclic, take its last two vertices
in a topological order. Both are sinks, since one
outgoing arrow by itself would contradict the zero
row sum. Both must have \(t_j=c\) by (3), yet (2)
requires an arrow between them since \(2c\ne0\).
This proves the lemma.
