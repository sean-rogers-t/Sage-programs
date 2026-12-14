# Independent checks of the E7 mixed vertex argument

Work with the notation of the [first-layer proof](E7_ALL_VERTEX.md).
In particular the simply connected complex group has type E7, the
character is irreducible, \(S\) is a mixed support and labels on \(S\)
are arbitrary positive integers. The determinant is for the
trace-projection map in logarithmic torus coordinates.

This review gives structural proofs of the factors and the pencil
claim, a second calculation of the remaining prime, and checks on
the geometric passage. The [second verifier](tools/check_e7_all_vertex_review.py)
imports no earlier calculation scripts. The two computations share
the Sage environment and the PPL library. The second obtains all
vertices from paths and checks the supporting inequalities before
using a proposed edge, so a missing facet from the library could
only leave extra potential summands.

## 1. A graph formula for both families of factors

Pass to the centered coordinates of §3 of the first-layer proof.
Write \(U=\sum_i y_i A_i\), \(i\in S\), where each \(A_i\)
is the product of the characters of the attached inactive components.
Each component has at most one edge to a given parent because the
diagram is a tree. Inactive variables are angular and the active
ones are independent. The highest weight \(\lambda\) vanishes on
angular tangent vectors and has a nonzero coefficient at each parent.

**Angular power.** Let \(B\) be an inactive component and \(b\in B\)
a node attached to the nonempty set \(I\) of active parents. Write
\(k\) for the sum of the ranks of all **other** inactive components
whose entire set of parents lies in \(I\). Let \(T_b\) be the
angular character attached at \(b\). Then the restriction of
\(D^2U\) to \(\ker\lambda\) has determinant divisible by
\[
                  T_b^{\,\max(0,\,|I|+k-2)} .
\]
Indeed write \(U=T_b Z+U'\), where \(Z\) uses those parents
and is independent of \(B\). Consider the directions at those
parents and the \(k\) indicated angles. On this subspace \(D U'\)
vanishes identically, as does \(D T_b\). For a vector \(v\)
there the Hessian column is
\[
             D^2U(v,-)=D_v Z\,D T_b+T_b D^2 Z(v,-).
\]
Intersecting the subspace with \(\ker\lambda\) leaves dimension
\(|I|+k-1\). In the expansion of the determinant at most one of
these columns can contribute its first term. This proof uses
multilinearity over the full coefficient ring and gives the stated
power without a reducedness assumption.

**Shared factor.** If all attachments of \(B\) are at \(b\),
write \(U=R T_b+U'\) with \(U'\) independent of \(B\). Apply
the same expansion using the angles of \(B\). They all lie in
\(\ker\lambda\). This gives \(R^{\operatorname{rank}B-1}\).
When there is one parent this power may overlap the angular
factors and monomial units. We use it as an additional factor
only for two or more parents and rank at least two. In E7 the
resulting powers are coprime to the angular ones. The
divisibilities descend up to normalizing monomials from the
centered cover, by the free module decomposition of the
Laurent ring into characters of each lattice coset.

These are general lower divisibility bounds for a first layer
with this product form. For E7 they give exactly the tables of
§1 of the first-layer proof. The exactness uses the separate
irreducibility calculation below. For example on support 15,
the component \(B=\{2,3,4\}\) at \(b=4\) has \(I=\{5\}\) and
the other component \(\{6,7\}\) gives \(k=2\). This explains the
single exterior-square character without an assumption that all
attachments are end nodes.

The projected image test is also immediate. For a positive
angular power, either two parent coordinates vanish or a lone
parent has private angles with zero derivative. On the shared
factor all common angles have zero derivative. In either case
some linear functional killing \(\lambda\) vanishes on the
target. These factors cannot give nonconical divisorial
branching on radial slices.

## 2. A general formula for the chain pencil

The following deduction works for every \(m\ge3\). Take independent
nonzero angular letters \(u_i\) with \(\prod_{i=1}^m u_i=1\).
The diagonal pencil of §4 of the first-layer proof is
\[
 L(H)=\sum_{i<j}(u_i-u_j)^2\prod_{k\ne i,j}u_k(H+u_k).
\]
Over the product-one torus its geometric group on the roots is
\(S_{m-2}\). In particular it is irreducible over that torus's
function field. Moreover its monic normalization has a pole
away from \(\sum u_i=0\).

**Proof.** Set \(w_i=u_i^{-1}\), \(e_j=e_j(w)\), \(z=e_1\),
and \(P(H)=\prod_i(1+H w_i)\). Then
\[
 \begin{aligned}
 H L &=m z P-(m+Hz)P',\\
 [H^j]L &=(m-j-1)z e_{j+1}-m(j+2)e_{j+2},\qquad 0\le j\le m-2.
 \end{aligned}
\]
For the first identity divide \(L\) by
\(\prod_i u_i(H+u_i)=P\). The quotient is the determinant of the
two by two weighted moments of \(1,u\) with weights
\(1/(u_i(H+u_i))\). With \(B=P'/P\), the three entries are
\((z-B)/H,B,m-HB\), giving the formula.

Take \(e_1=0,\ e_m=1\), with \(e_2,\ldots,e_{m-1}\) small.
At their common origin \(P=1+H^m\) has simple roots. Thus all
\(w_i\) can be ordered single-valuedly and holomorphically in
a small ball, by taking negative reciprocals of these roots.
But \(L=-mP'/H\) has fixed leading coefficient \(-m^2\) and
its lower coefficients are arbitrary small parameters. Prescribe
\(m-2\) distinct roots in a sufficiently small disk and move
them along braids giving the elementary exchanges. By the
coefficient formulas their whole paths stay within the ball.
They return with every \(w_i\) fixed. These are loops in the
original marked product-one torus, within the degree-preserving
simple-root open for \(L\). They realize \(S_{m-2}\) there.
The linear case is immediate.

Take \(w=(a,1,\ldots,1,a^{-1})\) with \(a+a^{-1}=2-2m\).
Then \(z=e_{m-1}=\sum u_i=-m\), and
\(e_{m-2}=1+(m-2)(2-2m)+(m-2)(m-3)/2\).
The leading coefficient \(ze_{m-1}-m^2\) vanishes while the
next one equals \(4m^2(m-2)\ne0\). Hence their ratio cannot
be regular after inverting \(\sum u_i\). This proves the pole
assertion. The calculation survives independent spectator
variables and any affine change of pencil parameter whose
slope is a nonzero spectator and translation is Laurent over
the spectator field.

This argument concerns the diagonal pencil. To apply it one
must separately show that the next character layer supplies a
nonzero exterior-square coefficient and that no other forbidden
denominators can appear.

### A check of that application in E7

At \(R=pI+qJ'=0\), put \(B=pI=-qJ'\).
For a satellite with defining letters \(u\), let
\(s=e_2(u)/(\sum u)^2\), set to zero for the empty satellite.
On the common chain the coefficient of \(E_2\), divided by
\(B^2\), gets the following contributions.

| Source | Contribution |
|---|---|
| Symmetric square for parent \(a\) at the second Adams operation | \(-1+2s_a\) |
| Mixed grade-two root orbit | \(-1\) |
| Removed Cartan square at parent \(a\) when \(d_a=1\) | \(1-s_a\) |

There are two parent contributions in the first and third rows
and only one orbit in the second. The square of the first
character through the first Adams operation gives a polynomial
in the defining trace. A satellite shared with another active
node does not alter these coefficients, since every root term
with an outside active node has at most one of the two parents.
The root verification in the
[pencil script](tools/check_e7_all_vertex_pencil.py)
checks the remaining affine dependence on the common trace.
As both \(s_a\) tend to zero the sum is at most \(-1\).
Therefore it is nonzero over the spectator field.

The leading Hessian columns on the common chain at \(R=0\)
are multiples of \(dR\), so the common kernel contains
\(\ker(1,u)\) of dimension \(m-2\). The exact power \(m-2\)
proved in the first-layer factorization gives equality. At
\(R=sh\) the next angular term on this kernel is the restriction
of the second character layer's Hessian. Coupling to the
highest-weight direction vanishes at first order on this kernel
since the gradient and Hessian of \(U\) there both kill it.
Coupling to the complementary leading minor contributes only
at second order. This recovers the pencil exactly to the required
order. A complementary factor carrying \(R\) must carry the
entire pencil by irreducibility. Its leading coefficient in
\(h\) would be invertible after inverting just the common
trace and passing to the spectator field. The pole excludes it.

## 3. Independent reconstruction of the Newton hull

The following method needs no polynomial specialization to find
the vertices. It uses the [shortest-path formula](WALL_DET_NEWTON.md).
Choose one parent \(p(i)\) adjacent to each inactive vertex \(i\).
Prescribe positive distances \(D(i)\) with
\[
 \begin{aligned}
 D(p(i))&<D(i),\\
 D(p(i))&<D(j)\quad(j\text{ adjacent to }i,\ j\ne p(i)).
 \end{aligned}
\]
This order system is feasible exactly when acyclic. The terminal
farthest choices are exactly its maximal elements, one at a time,
by taking linear extensions. These inequalities characterize
the selected forest. In one direction they are necessary for
unique shortest paths of strictly positive costs. Conversely
assign \(c_i=D(i)\) on active nodes and
\(c_i=D(i)-D(p(i))\) on inactive ones. Following the chosen
parents decreases \(D\) strictly until an active vertex and
achieves that path length. For any walk from an active vertex
the inequalities imply its length is at least the distance at
its endpoint, with equality only for the chosen path.

For each feasible choice omit the farthest endpoint from the
sum of the path deficits. In removing the factors of §1,
the angular characters have constant initial and the shared
sum contributes a power of its nearer active parent letter.
This gives the residual deficit vertex. To get all vertices
reflect under the inactive Weyl group. In root coordinates
the reflection on residual deficits is
\[
      v\longmapsto v-\big((Cv)_j+a_j-r_j\big)\alpha_j ,
\]
where \(a_j\) is the angular power at \(j\), and \(r_j\)
the shared power if \(j\) is the common first node, zero
otherwise. Indeed the full first layer is invariant, a
normalized angular character contributes a shift
\(-\alpha_j\) at its first node, and an uncentered shared
sum shifts by \(+\alpha_j\) at the common first node. These
vertices exhaust the hull because any exposing functional
can be put in the inactive chamber and then shifted by a
large multiple of the active degree. A generic perturbation
gives unique paths and a unique farthest endpoint.

## 4. The second finite certificate

The script independently enumerates positive roots from the E7
norm equation. It derives the two factors by the graph rule
and recovers their characters from the grade-one roots.
It forms the quadratic rows by exterior multiplication of six
roots, pairing the result with \(2 C^{-1}d\), then accumulating
products of the coefficients of Dynkin labels. This is the
bordered Cauchy–Binet formula in the simple basis. Exact
division by the graph factors is performed on every nonzero
row. The resulting exponents include all the vertices just
constructed.

To certify edge constraints, remove one redundant active
coordinate and obtain candidate supporting inequalities of
the six-dimensional hull. Directly check their signs at
all path vertices. If the inequalities simultaneously tight
at two vertices have exactly those vertices in common,
their segment is an edge. Use these certified edges throughout.

Choose a primitive edge in the weight lattice with maximal
sum of endpoint valences. Anchor both endpoint assignments
at zero. Continue along a spanning tree, recording the
unknown fraction of each new edge. Every edge outside the tree
forces the difference of its assigned endpoints to be parallel
to that edge. Clear a nonzero coordinate to give homogeneous
integer linear equations. Sparse elimination leaves zero free
fractions on 84 supports and one on 19 supports. In the latter
cases try the integral step grid on that free edge, substitute
and test the interval constraints and integrality on all edges.
There are 24 nonconstant assignments.

For the exposed faces of the [main proof](E7_ALL_VERTEX.md) the
script checks proportionality by the independently generated
quadratic rows. It factors the actual exposed polynomial over
\(\mathbb Q\) in all seven variables. The coordinate-width
vector of any rational factor must be a subset sum of the
width vectors of these factors, counted with multiplicity.
Each of the 24 assignments fails at least one such test. This
route uses no reduction modulo a prime or univariate specialization.

Consequently both routes give one residual simple geometric
prime for every support, using rationality of the distinguished
factor up to units and primitivity on \(P\) as in §2 of the
first-layer proof. They also agree on all 50 angular rows and
all 14 shared rows.

## 5. Scope of the geometric check

At an active wall with zero cost at \(i\), the two terminals
chosen away from \(i\) have distinct projected path vectors
modulo \(\alpha_i\). In a small neighborhood of a strict
two-terminal tie, positive-side perturbations yield only the two
corresponding minimizing vertices. Negative-side perturbations
give their reflections with identical projections. This controls
**every** summand by inclusion of projected faces and equality
of their Minkowski sums. The factor carrying the nontrivial
projected edge is therefore stable under the reflection. This
step requires the shared sums to be absorbed first. They can
otherwise expose additional edges at strictly positive costs.

At the fold obtained from the positive terminal tie, with
\(Y_p=1,\ Y_q=-(a'_q/a'_p)^2\), the leading kernel entries
are \(-a'_p\) and \((a'_p)^2/a'_q\). They have opposite signs.
The kernel derivative of the limiting critical equation is
\((a'_p)^2\) times their difference in reverse order, so
transversality holds. This verifies the geometric input on
the critical **source**. No assertion about all sheets of a
local branch loop follows from this step by itself.

Run from the borel directory with Sage.

~~~sh
sage -python tools/check_e7_all_vertex_review.py
~~~
