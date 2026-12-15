# Moving an active ratio when the first pin Hessian vanishes

This is a project deduction for the
[isolated-letter block proof](A_STRICT_DEFORM_BLOCK.md).
Use its notation and the conclusion
\(C\ge2n/(n-2)>2,\ \gamma=1<p,\ L_*=0\).
We work here with the vanishing pin quadratic \(k=0\)
and the following additional hypothesis on the actual
Hessian, with \(J=\epsilon^p D^2 g(0)\):
\[
   \epsilon^{-\eta} J\longrightarrow k'\lambda\lambda^t,\qquad
         \eta=p-h>0,\quad k'\ne0,\qquad h\ge\rho>1 .          \tag{1}
\]
We use the fourth derivative estimate (6) of that proof
with this \(\eta\). It also suffices to have (6) with a
smaller positive parameter. Put \(D_*=p-1\),
\(u=\epsilon^p/g(0)\) and \(m_i=b_i/\lambda_i\) on
the active letters. By (2) of the
[first velocity calculation](A_STRICT_SECOND_LARGE.md)
\[
 m_i=a-\frac{2(D\lambda)_i}{S\lambda_i},
   \quad S=\|\lambda\|^2,\quad
 a=-\frac{4E}{3S^2}<0,\qquad E=-\lambda^tD\lambda>0,
                                                               \tag{2}
\]
where \(D\) is the negative pin Laplacian.
Use \(P_{ij},V_{ijl}\) for the pair and triangle products
of the pin numerator matrix \(B\).

Let \(\partial\) be any valuation-preserving derivation
of the moving coefficient field with \(\partial\log\epsilon\)
integral, fixing the ratio between the isolated slot and
one active letter. Set
\[
       r=\min_{i,j\ {\rm active}}\nu\partial\log(s_i/s_j).
\]

**Theorem.** Under (1), \(r>(p+1)/2\).

## 1. A graph seen from an outside letter

Group active slots by equality of limiting active letters
after common rescaling. There are at least two groups,
since otherwise the exposed terms have a common phase.
The term “cluster” will refer to a maximal pin cluster,
allowing singletons. Every cluster lies in one group.
For \(i,j\) in distinct groups the reference pair has
order at least \(2p\). Consequently
\[
              P_{ij}/(u\epsilon^\eta)
                            \longrightarrow -k'\lambda_i\lambda_j
                                                               \tag{3}
\]
by (1) and \(0<\eta<D_*\).
For any distinct active slots \(i,j,l\) meeting at least
two groups let \(W_{ijl}=\operatorname{res}(V_{ijl}/u)\).
This is defined and
\[
 W_{ijl}+W_{ilj}=\lambda_i\lambda_j\lambda_l(m_i+m_j+m_l),
           \qquad W_{ijl}W_{ilj}=0 .                         \tag{4}
\]
Indeed the sum before taking residue is integral by the pin
cubic, and the product vanishes in residue by the two
crossing pairs of order \(D_*+\eta\) in (3).

For a fixed active slot \(j\) use the graph on slots outside
its group, with arrow \(i\to l\) when \(W_{jil}\ne0\).
In the diagonal gauge \(B_{ij}=1\) there, the entries
on these slots satisfy
\[
           V_{jil}=P_{ij}B_{il},\qquad
                \nu B_{il}\ge-\eta
\]
with equality precisely for the arrows. Hence there are
no directed triangles by triangle integrality, and no
four-cycles by the bound (8) of the isolated-letter block
proof, since \(\min(0,D_*-\delta)>-4\eta\).
A longer shortest directed cycle would have
\(m_i+m_l+m_j=0\) on all its chords. The chord graph is
connected with an odd cycle. Thus \(m_i=-m_j/2\) around
the cycle, contradicting adjacency. This proves acyclicity.

Two vertices \(i,i'\) of one maximal pin cluster cannot be
endpoints of a two-step directed path. Indeed \(P_{ii'}\)
is a unit, so the return edge costs at most \(\eta\),
giving a negative triangle. In particular if the \(m_i\)
are constant on a cluster, then every other vertex of the
graph is either adjacent to none of its members, or adjacent
to all and on the same side of all.

## 2. The weighted errors

Assume \(r\le(p+1)/2\).
Subtract a common series from \(\partial\log s\) and divide
by \(\epsilon^r\) to get an integral diagonal matrix \(F\)
with residues \(f_i\) of \(\lambda_i^2\)-weighted mean zero.
The isolated entry is integral by the fixed ratio.
The \(f_i\) are constant on each cluster. Write
\(\sigma^2=\sum_i f_i^2\lambda_i^2/S>0\).

By the calculation through (3) of the
[weighted error argument](A_STRICT_CHANGE_VELOCITY.md)
and the first two paragraphs of the
[threshold extension](A_STRICT_CHANGE_THRESHOLD.md),
there are constants \(\zeta,\xi\) with
\[
        (f_i^2+\sigma^2)(D\lambda)_i
                     =(\zeta-2f_i\xi)\lambda_i .             \tag{5}
\]
For clarity this part works without the nonzero pin
quadratic assumed later in those proofs. The jet gives
the two trace-gradient residues by the same subtraction
of the mean. On subtracting twice \(F_i\) times the first
from the second error, the summands before dividing by
\(u\) have order at least
\(p-r+\nu P_{ij}+\nu(F_i-F_j)\), likewise for the reference.
We need only the pair lower bound
\(\min(2d_{ij},D_*)\) with \(d_{ij}\) the reference
edge cost. Thus when \(2d_{ij}<D_*\), the order is at
least \(2(p-r)+d_{ij}\). Equality at \(D_*\) requires
\(r=(p+1)/2,\ d_{ij}=0\).

In that case on each cluster the residues of the
logarithmic derivatives
\(\partial\log(B_{ij}/B^0_{ij})\) on distinct slots
are differences of potentials, by agreement in residue of
pair products and agreement up to sign of triangles.
These statements follow from the sums and products in
the pin jet. The first weighted error is integral, and
its diagonal matrix expression has the factor
\(\epsilon^{p-r}/u\) of negative order \(1-r\).
Therefore the potential differences have zero weighted
divergence with weights \(\bar P^0_{ij}\). Indeed the
diagonal entries agree in residue and every external
pair vanishes there. The internal weights are strictly
negative, so all potential differences vanish. This gives
the strict improvement after reference subtraction even at
equality, proving (5).

Thus \(m_i\) is constant on each class of equal \(f_i\).
Every nonsingleton cluster \(I\) satisfies
\[
       D\lambda=-\kappa_I\lambda,\quad \kappa_I>0
       \quad\text{on }I,\qquad \sum_{i\in I}\lambda_i=0 ,
                                                               \tag{6}
\]
since the energy on that cluster is positive.
On singletons the eigenvalue is zero, so no singleton
has the same velocity as a nonsingleton. If there are
singletons they all have one velocity. In fact if
\(\xi=0\), then a singleton gives \(\zeta=0\) by (5),
contradicting positive energy on some cluster.
Hence \(\xi\ne0\) in that case, giving the assertion.

## 3. Cancellation of complete clusters

For any \(i,j\) in distinct groups,
\[
 \sum_{l\ne i,j} W_{ilj}
       =-\lambda_i\lambda_j^2(m_i+2m_j),\qquad
 \sum_{l\ne i,j}(f_l-f_j) W_{ilj}=0                         \tag{7}
\]
with active sums. The first equation follows from the
\(j\)-derivative of \(P_{ij}\) at pin scale. The
reference derivative, diagonal terms and triangles through
\(o\) are all \(o(u)\) by the pair bounds and (4) of
the first velocity calculation. For the second, take the
\(i,j\) entry of
\(B[B,F]=\epsilon^{p-r}(\partial B-p(\partial\log\epsilon)B)\)
and multiply by \(B_{ji}\), before any gauge is made.
The right side is \(o(u)\) by (3), as are the same
diagonal and isolated terms. This proves (7).

Any nonsingleton cluster disjoint from the clusters
of \(i,j\) contributes zero to both sums. If outside
the group of \(j\), use the graph at \(j\) and the last
observation of §1, so that all its terms either vanish
or have the coefficients in (4), proportional to
\(\lambda_l\) by (5). If inside that group use the
graph at \(i\) instead. In either case (6) gives the
cancellation.

Take \(i\) on a nonsingleton cluster \(I\), and first
take \(j\) a singleton in another group. In the second
equation of (7) every singleton contribution vanishes
by their common velocity, leaving only \(l\in I\).
Writing \(M=m_i\), if \(2M+a\ne0\) then the graph at
\(j\) on \(I\) is a transitive tournament by §1. Choose
\(i\) penultimate. Its unique successor contributes a
nonzero term since the velocities on \(I\) and at \(j\)
differ. Therefore \(M=-a/2\), equivalently
\(\kappa_I=E/S\) by (2).

If singletons occur in at least two groups, every
nonsingleton cluster has this eigenvalue. This contradicts
\(E=\sum_I\kappa_I\sum_{i\in I}\lambda_i^2\)
since singletons have positive squared coefficients.
If all singletons are in one group, take \(i\) in
another. Again \(M=-a/2\). In the graph at \(i\)
choose \(j\) with no incoming arrow from another
singleton. In the first equation of (7) the terms
from singletons vanish by this choice, and those
from \(I\) vanish by \(2M+a=0\). Yet \(M+2a\ne0\),
a contradiction.

There remain only nonsingleton clusters. Whenever
\(i,j\) are in distinct groups with different velocities,
the same penultimate-vertex argument in the second
equation forces \(2m_i+m_j=0\), since now the cluster
of \(j\) contributes zero by its velocity. Reversing
\(i,j\) gives \(m_i+2m_j=0\), so both values vanish.
Some slot has \(m_i\ne0\), because
\(\sum_i\lambda_i^2 m_i=2E/(3S)>0\) by (2).
All slots outside its group therefore have its velocity
and hence its same nonzero value by (5). Apply the same
argument from one of those slots to get a single velocity
everywhere, contradicting \(\sigma^2>0\).
This proves the theorem.
