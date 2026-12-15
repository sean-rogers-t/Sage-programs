# Centered pin coefficients and the two velocity moments

These project deductions apply with **either** value of the
pin quadratic, including \(k=0\). Use the jet from the
[first active velocity proof](A_STRICT_SECOND_LARGE.md),
with \(\gamma=1<p\), \(D_*=p-1\), \(u=\epsilon^p/g(0)\),
\(S=\|\lambda\|^2\), and on active slots
\[
      m_i=b_i/\lambda_i=a-\frac{2(D\lambda)_i}{S\lambda_i}.
\]
Here \(D\) is the negative pin Laplacian.
Use a valuation-preserving derivation \(V\) with
\(V\log\epsilon\) integral, fixing the ratio of the
isolated letter to a fixed active letter.
Assume the first order \(r\) of active velocity differences
is strictly below \(p\), and let \(t=p-r\).
Only that case needs to be considered.

Subtract a common log velocity and divide by \(\epsilon^r\)
to obtain a bounded diagonal matrix \(F\) with residues
\(f_i\), centered by \(\sum_i\lambda_i^2 f_i=0\).
The isolated entry is bounded by the fixed-ratio condition.
Write \(\sigma^2=\sum_i\lambda_i^2 f_i^2/S>0\).
The \(f_i\) are constant on each maximal pin cluster \(C\).
For active pairs put
\[
 d_{ij}=p-\max(0,\nu(s_i/s_j-1)).
\]
Group slots in cliques by \(2d_{ij}<D_*\).
These are unions of maximal pin clusters by the ultrametric
rule and refine the groups of equal limiting residues.
The two moment conclusions apply also to any union of
cliques, but the three-cluster restriction below is
stated inside individual cliques.

## 1. The skew matrix

Use the scaled numerator and reference matrices \(B,B^0\).
For diagonal \(W\) define
\[
   {\cal E}(W)=\frac1u\operatorname{diag}\left(
      B^3W-B^2 WB-(B^0)^3W+(B^0)^2 WB^0\right).
\]
Here the diagonal on the right is a vector.
The [weighted gradient calculation](A_STRICT_DEFORM_PIN.md),
equation (5) before setting its left side to zero,
gives for constants \(\xi,\eta\)
\[
 \overline{\cal E}_i(F)=2f_i(D\lambda)_i+2\xi\lambda_i,\qquad
 \overline{\cal E}_i(F^2)=2(f_i^2-\sigma^2)(D\lambda)_i
                                                    +2\eta\lambda_i .
\]
Indeed the weights are constant in residue on each
maximal pin cluster. For either weight subtract its
\(\lambda^2\)-weighted mean times the identity, which
does not change the matrix expression. The projected
term involving \(b\) then vanishes, leaving twice the
centered weight times \(D\lambda\) and a multiple of
\(\lambda\). This step only needs the given pin jet,
not an order bound on the error.
Put
\(R=B[B,F]=\epsilon^t(VB-p(V\log\epsilon) B)\),
likewise \(R^0\). Define
\[
         E_{ij}=\operatorname{res}
             \frac{B_{ij}R_{ji}-B^0_{ij}R^0_{ji}}{u}.
\]
Each individual quotient is integral. Indeed expand via
the commutator into loops, pairs and oriented triangles.
Each agrees with reference modulo order \(D_*\).
For the triangles we detail the sign test, adapting
§4 of the [pinned cycle proof](A_STRICT_PINNED_CYCLES.md).
Pairs through \(o\) and the oriented triangles through
\(o\) are \(o(u)\) by (4) of the first velocity proof.
Every triangle crossing the cliques has at least two
pairs of order at least \(D_*\), so each orientation
has order at least \(D_*\) by their product and sum.
Inside one clique the reference triangle has order
\(s=d_{ij}+d_{jl}+d_{li}\ge2d_{\max}\), using the largest
of the three edge distances. Its product with its
reverse agrees with the corresponding actual product
modulo order \(2s+D_*-2d_{\max}\), by multiplying
the three pairs. The opposite sum is \(O(u)\), and
the reference opposite sum is zero. For \(s\ge D_*\)
both actual orientations consequently cost at least
\(D_*\). Otherwise the quadratic equation for them
gives agreement with reference up to a common sign
modulo order \(D_*\), by dividing first by the reference
product of entries around one triangle.

The sum of the oriented discrepancies through each
directed edge is \(O(u)\): the repeated log derivative
gives \(\partial_i P_{ij}=(B_{jj}-B_{ii})P_{ij}
+\sum_{l\ne i,j} V_{ijl}\), and the jet gives agreement
to this order of that derivative, both diagonal entries
and the pair product. Order one clique on the real
line using its letter ratios. If a reversal occurred,
take an edge of smallest index distance in a reversed
triangle. All reversed third vertices there lie outside
the edge interval. The reference products
\[
 V^0_{ijl}=\epsilon^{3p}
      \frac{s_i s_j s_l}{(s_j-s_i)(s_l-s_j)(s_i-s_l)}
\]
then have one sign for these vertices. The earliest
discrepancies cannot cancel in the directed sum.
This proves the comparison even for \(k=0\).
No integral gauge of the whole matrix is needed.

The matrix \(E\) is skew. Adding both orientations
differentiates the pair product, whose discrepancy
is already \(O(u)\), and \(\epsilon^t\) supplies
strict gain. Diagonal squares have the same property.
Furthermore \(E_{ij}=0\) for \(2d_{ij}>D_*-t\),
and for pairs through \(o\), by the derivative formula
for \(R\) since \(V\) does not lower orders.
Thus \(E\) is supported within the cliques.
From the two matrix identities \(BR\) and
\(BRF+R(BF-FB)+BFR\) for the weighted gradients
we get on active slots
\[
  E\mathbf1=2 f(D\lambda)+2\xi\lambda,\qquad
  E f=(f^2-\sigma^2)(D\lambda)+\eta\lambda.                  \tag{1}
\]
Products of vectors on the right mean pointwise products.
For the second identity use skewness: the individual
summands of the second error reduce to
\((f_i+f_j)E_{ij}+(f_i-f_j)E_{ji}=2f_jE_{ij}\).

## 2. Constancy between two distinct maximal pin clusters

For \(i,j\) in one clique and distinct, set
\(a_{ij}=V\log(B_{ij}/B^0_{ij})\), where the log
means logarithmic differentiation. Here the pair
products are nonzero with the reference orders since
\(2d_{ij}<D_*\). Thus
\[
  E_{ij}=\operatorname{res}(\epsilon^t P^0_{ij}a_{ji}/u),
              \qquad \nu a_{ji}\ge D_*-t-2d_{ij}.            \tag{2}
\]
The pair discrepancies of order at least \(D_*\)
dropped out because \(t>0\), and the order bound is
the integrality of the individual terms. If \(i,i'\)
are in one maximal pin cluster and \(j\) in a different
one, the triangle on \(i,i',j\) has reference order
\(2d_{ij}<D_*\) and agrees modulo order \(D_*\).
Logarithmically differentiating the product comparison
and using the pair comparison gives
\[
            a_{ji}-a_{ji'}=O(\epsilon^{D_*-2d_{ij}})
                                  +O(\epsilon^{D_*-t}).
\]
For the internal edge use (2) with \(d_{ii'}=0\).
The right side is strictly later than
\(D_*-t-2d_{ij}\). Since \(P^0_{ij},P^0_{i'j}\)
have the same leading coefficient, this proves
\(E_{ij}=E_{i'j}\).
Skewness gives the same conclusion on varying \(j\)
within its maximal pin cluster. The assertion is
automatic between distinct cliques.

Consequently on each nonsingleton maximal pin cluster
\(C\) the vector \(Ef-f_C E\mathbf1\) is constant.
Here \(f_C=f_i\) on \(C\). Write
\[
 v_C=\frac{\sum_{i\in C}\lambda_i}{|C|},\qquad
 \kappa_C=\frac{2\xi f_C-\eta}{f_C^2+\sigma^2}.
\]
Subtracting the cluster mean in (1) gives
\[
  (D\lambda)_i=-\kappa_C(\lambda_i-v_C),\qquad
  m_i=M_C-\frac{(M_C-a)v_C}{\lambda_i},\qquad
  M_C=a+\frac{2\kappa_C}{S}.                               \tag{3}
\]
By distinctness and negativity of \(D\) on the
mean-zero cluster space, \(\kappa_C>0\).
Since \(p>0\) there is such a cluster, so
\((\xi,\eta)\ne(0,0)\).

## 3. The two moments

Every clique \(I\) satisfies
\[
            \sum_{i\in I}\lambda_i=
            \sum_{i\in I} f_i\lambda_i=0.                    \tag{4}
\]
Indeed restrict (1) to the clique. Each power of
\(f\) paired with \(D\lambda\) vanishes since \(f\)
is constant on maximal pin clusters. By skewness,
if \(L_j=\sum_{i\in I} f_i^j\lambda_i\), then
\[
          \xi L_0=0,\qquad \eta L_1=0,\qquad
                       2\xi L_1+\eta L_0=0.
\]
Since the two constants are not both zero this
proves (4). We also have
\(\sum_I b_i=\sum_I f_i b_i=0\) by the formula
for \(b\).

If a clique contains a nonsingleton cluster with
\(v_C\ne0\), it must contain at least three maximal
pin clusters, counting singletons. Indeed a single
one is ruled out by (4). For exactly two the two
moments force the same \(f\) throughout the clique.
Then \(Ef-f_C E\mathbf1\) vanishes there. Taking the
mean on \(C\) gives \((\eta-2 f_C\xi)v_C=0\),
contrary to \(\kappa_C>0\).

## 4. Three clusters inside a clique

For any three distinct maximal pin clusters in one
clique, with slots \(i,j,l\) respectively, we claim
\[
            \lambda_i(m_i+m_j+m_l)
          \quad\text{is independent of \(i\) in its cluster.}       \tag{5}
\]
It suffices to compare \(i,i'\) in that cluster.
Consider \(V_{ijl}/V_{i'jl}\), and the same ratio
in the reference. By the identity
\[
     \frac{V_{ijl}}{V_{i'jl}}
       =\frac{V_{i'ij}V_{ii'l}}
                  {P_{i'j}P_{i'l}P_{ii'}},
\]
the ratios agree to relative order at least
\(D_*-2\max(d_{ij},d_{il})>0\) by the triangle and
pair comparisons. The reference ratio tends to one
by the Vandermonde formula. Each oriented triangle
on the three clusters costs at least
\(\min(D_*,d_{ij}+d_{il}+d_{jl})\), strictly greater
than \(2\max(d_{ij},d_{il})\) since all three distances
are positive and the maximum is repeated. Thus the
two oriented triangle discrepancies, after dividing
by \(u\), have the same residue. Apply the argument
to the reverse orientation too. Their sum gives (5)
by the pin jet.

For a nonsingleton \(C\), (5) and (3) consequently
give \(M_C+m_j+m_l=0\) on every such triple.
In particular if \(v_C\ne0\) then every other pin
cluster in its clique is a singleton. A second
nonsingleton with a third cluster available would
force \(m_i\) constant on \(C\), contrary to (3).
Thus at least two singletons occur alongside \(C\)
and \(M_C=-2a\), forcing \(a<0\).

These are necessary conditions. The mean calculation
alone does not assert that all nonsingleton pin
clusters have zero coefficient sum, nor that the
velocity is constant on a clique.

The [exact controls](tools/check_a_strict_change_means.py)
compare arbitrary matrix commutators, actual moving
Laurent evaluation columns, orientation ratios and the
moment formulas. They also test all three relative orders
of the low triangle in (5). The uniform argument is
the order comparison here.
