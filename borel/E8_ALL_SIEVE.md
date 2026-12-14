# A sevenfold width bound for mixed E8 supports

## Statement and scope

Use the [E8 conventions](E8_ALL_SESSION.md) and work over the complex
numbers. Take a nonzero dominant integral weight
\(\lambda=\sum_i d_i\omega_i\) of mixed support \(S=\{i:d_i>0\}\).
The labels on \(S\) vary independently. Write
\(x_i=t^{-\alpha_i}\), \(P=\operatorname{conv}(W\lambda)\) and
\(J=t^{-8\lambda}\det D^2\chi_\lambda\), with logarithmic derivatives.
The torus Jacobian has this form up to a scalar and a Laurent unit
by the [trace construction](https://arxiv.org/abs/math/0109066) and
[weight formula](https://arxiv.org/abs/1701.01538). We use the root
lattice, equal here to the weight lattice.

**Width implication.** Suppose \(J=K A\) in the Laurent ring and
the complementary product \(A\), with multiplicities, satisfies the
following conditions.

1. It is Weyl invariant up to Laurent units and, after multiplication
   by a unit, is a rational-coefficient polynomial in the \(x_i\)
   with constant term one.
2. For every active \(i\), the polynomial obtained by setting all
   letters except \(x_i\) to zero has no roots other than possibly
   \(-1\).

Then, for at least one of \(u=\omega_1^\vee,\omega_2^\vee,\omega_8^\vee\),
\[
                 w_u(\mathcal N(K))\ \ge\ 7 w_u(P),
\]
where \(\mathcal N\) is Newton polytope and \(w_u\) denotes width.
This is the estimate needed for [adjunction and monodromy](E8_ALL_BRANCH.md).
We use no angular multiplicity table. Verifying the hypotheses for
the actual complementary product is separate. In particular the
[curvature and shorter-string test](E8_ALL_EDGES.md) alone would
still allow nonreal roots of the longer string.

This project deduction extends the [E6 face extraction](E6_ALL_SIEVE.md)
and the [E7 width proof](E7_ALL_SIEVE.md). Its representation-theoretic
inputs are ordinary highest-weight theory and the Weyl character formula.
The [second calculation](E8_ALL_SIEVE_REVIEW.md) gives closed edge
bounds in arbitrary simply laced trees and an independent reconstruction
of the E8 exclusion.

## 1. Three necessary inequalities

Center the hull of \(A\) at the barycenter of its vertices. The
hypotheses imply that it is Weyl invariant and has a unique maximizing
point in each open Weyl chamber, since the normalized polynomial has
constant term one and all other deficits are nonnegative. Hence it
is the orbit hull of its dominant maximizing vertex. Its Dynkin labels
\(\ell_i\) are the degrees of its single-letter edges, since adjacent
chamber vertices differ by \(\ell_i\alpha_i\), possibly zero.
They are nonnegative integers.

Deleting any one end leaves a connected diagram meeting \(S\). The
retained Weyl orbit of \(\lambda\) spans the exposed hyperplane
affinely, because the reflection representation there is irreducible
and the projection of \(\lambda\) is nonzero. The hyperplane misses
the origin by positivity of the inverse Cartan matrix. Thus eight
linearly independent weights occur on the face. In Cauchy–Binet
the coefficients are sums of products of multiplicities times squared
real determinants. These weights and their opposites give
\(w_u(\mathcal N(J))=8w_u(P)\). Opposition is the identity.
Widths add under multiplication, so failure of the result requires
\[
             r\cdot(\ell-d)>0
\]
for **all** the following rows of the inverse Cartan matrix,
ordered by the three ends above.
\[
 (4,5,7,10,8,6,4,2),\qquad
 (5,8,10,15,12,9,6,3),\qquad
 (2,3,4,6,5,4,3,2).
\]

## 2. Connected faces by order of arrival

Let \(T\) be any proper connected subdiagram of size \(s\) meeting
\(S\). Give \(T\) cost zero and each omitted node positive cost.
For an omitted endpoint take the cheapest inclusive path from any
active start and retain only its omitted part. A path entering
\(T\) can start there for free. Thus the omitted route can start
at a paid active letter, or at the first paid step out of \(T\).

We can prescribe the order of the positive path distances. Start with
\(T\) at distance zero. Admit a paid active node at any step, and an
inactive one when it has a previously admitted neighbor. At step
\(a=1,2,\ldots\) give a paid active node cost \(a\), and give a
paid inactive node cost \(a\) minus the distance of its earliest
neighbor. The prescribed distances satisfy the shortest-path
equations by construction. They are realized by following
predecessors down to a paid active node or to \(T\). Every omitted
route is unique, since each outside component has one attachment,
and the positive distances are distinct. An active node directly
touching \(T\) is itself the first step, including in the tie with
a path from \(T\). The last admitted node \(j_0\) is a terminal.

Let \(A_T\) set the omitted letters in \(A\) to zero, and let \(f\)
be the highest-monomial-normalized character on \(T\) of labels
\(d|_T\). Write \(L_i\) for the normalized fundamental character
at \(i\in T\) and \(f_i^+\) for the normalized character with that
one label raised by one. For every arrival order,
\[
 A_T\ \Bigm|\ G\prod_{j\notin T,\ j\ne j_0}M_j,\qquad
 G=\det\begin{pmatrix}f&(Df)^t\\ Df&D^2 f\end{pmatrix}.               \tag{1}
\]
For the first paid node \(b\) of the route to \(j\), the factor is
\[
 M_j=
 \begin{cases}
 f & b\text{ active, unattached to }T,\\
 f L_i & b\text{ active, attached to }i\in T,\\
 f L_i-f_i^+ & b\text{ inactive, attached to }i\in T .
 \end{cases}                                                        \tag{2}
\]

Here are the rank and coefficient checks. The path columns form a
unitriangular basis in the omitted coordinates. For a deficit
\(\delta=\lambda-\mu\) the coordinate at an endpoint equals its
ordinary coefficient minus the sum at its children. Each connected
component of the support of a deficit meets an active start, by
lowering. A nonzero path coordinate therefore costs at least the
arrival distance of that endpoint. Equality forces the whole paid
part to be the indicated path with coefficients one. Indeed a
child would cost strictly more, and each extra paid letter costs
strictly more. The determinant expansion on eight weights needs
at least \(7-s\) such positions, since besides the \(s\) retained
coordinates there is only the common highest column. At the
minimum it uses every omitted position except \(j_0\) and
\(s+1\) cost-zero weights. The \(j_0\)-coordinate of the common
column is positive, being its simple coefficient by terminality.
Subtracting one cost-zero weight from the others now leaves the
affine determinant of the retained weights up to a common scalar.
They span affinely by connectedness and nontriviality. Squaring
and summing gives \(G\) and the full character layers on the other
paths, up to a nonzero scalar and a monomial.

All steps beyond \(b\) are inactive and unattached to \(T\).
Reflection at the final step removes it, preserving the multiplicity
and the retained deficits. At \(b\) the roots using \(b\) once
and other paid nodes zero give the attachment module, or the
trivial module if unattached. Indeed the root spaces of that
degree are generated from the negative simple root space at \(b\)
by the retained negative simple operators, by the bracket relations
and Jacobi. Its highest label is one at the attachment. In the
shifted Weyl numerator a term of paid degree one occurs precisely
for inactive \(b\). After grouping by the retained Weyl group
it subtracts the raised character. This proves (2). Equivalently,
in a reduced word acting on \(\lambda+\rho\) the first use of
\(b\) costs at least \(d_b+1\). To cost one all earlier retained
steps must avoid its neighbor and commute past it. A second
paid step is impossible. Every layer is nonzero by lowering along
a path. Initial forms multiply, and the initial of \(A\) is \(A_T\).
This proves (1) in the rational Laurent ring.

The checker records a route only by its type in (2). An inactive
unassigned node inherits the type of its first admitted neighbor
unless its own type was already fixed. Remembering the remaining
positions, their known types and the multiset of types already
chosen suffices for every continuation. Only the last type is
dropped.

## 3. Single-letter bounds

For active \(i\) use \(T=\{i\}\), \(a=d_i\), \(S_a=1+x+\cdots+x^a\).
The factors in (2) are \(S_a,\ S_a(1+x),\ xS_{a-1}\).
The curvature \(G=S_aD^2S_a-(DS_a)^2\) does not vanish at
\(-1\). For odd \(a\) this follows from the simple root there.
For even \(a\), \(S_a(-1)=1\), \(DS_a(-1)=a/2\) and
\(D^2S_a(-1)=a(a+1)/2\). By hypothesis the edge is
\((1+x)^{\ell_i}\). For \(p=a\bmod 2\) its degree is bounded by the
least sum, over the six selected paths, of the corresponding entries
\[
                          p,\qquad p+1,\qquad 1-p .
\]

For inactive \(b\), give it zero cost and use positive costs
elsewhere. Begin with no retained positions. Order the arrivals as
before, admitting \(b\) immediately after its first neighbor \(h\)
at the same distance. This is the only tied pair. No third vertex
has both \(b,h\) as neighbors since the diagram is a tree. Keep
orders with the pair below the farthest vertex \(j_0\). Such orders
exist because there are at least two active starts.

Use the full path basis as in the [Newton lemma](WALL_DET_NEWTON.md).
At minimum a tuple in Cauchy–Binet uses the highest weight and one
deficit per path position except \(j_0\). The only cost-zero
deficit is zero. Equality fixes the paid part of each deficit even
for the tied positions, since the only child of equal cost is
\(b\) at \(h\), with the same paid path. For each paid path count
the neighbors of \(b\) on it. The possible coefficients at \(b\)
are respectively
\[
                0\mapsto\{0\},\qquad
                1\mapsto\{0,1\},\qquad
                2\mapsto\{1\}.
\]
Indeed reflection replaces that coefficient by the neighbor count
minus itself. In the last case deleting \(b\) would disconnect a
component from the only active start in the path. All listed weights
occur with multiplicity one by path lowering and reflection.
At \(h,b\) independence forces both choices. Their difference
is \(\alpha_b\), so changing the other choices leaves the squared
determinant unchanged. Existence and independence for the original
path tuple follow from terminality of \(j_0\) and the path basis.
Consequently the initial in \(x_b\) is a scalar times a monomial
times \((1+x_b)^c\), where \(c\) counts paths to endpoints other
than \(h,b,j_0\) with exactly one neighbor of \(b\). The edge of
\(A\) divides this for every such order. It is a power of \(1+x_b\)
and the least \(c\) is an upper bound on its degree.

Write \(b_i(p)\) for the bounds just obtained. At an inactive
position use only parity zero. Put
\[
 m_i=
 \begin{cases}
 \max(b_i(1)-1,b_i(0)-2)&i\in S,\\
 b_i(0)&i\notin S.
 \end{cases}
\]
Then \(q_i=m_i+d_i-\ell_i\ge0\), and at active positions
\(q_i\ge d_i-2\). Any failure of the claimed width requires
\[
                      \sum_i r_i q_i\le r\cdot m-1                    \tag{3}
\]
for each of the three positive rows. This gives a finite search with
no preassigned bound on the original Dynkin labels.

## 4. Testing rational divisibility

In (1) split \(fL_i\) into its two factors. Assign a factor of
\(A_T\) to each term of the product on the right by successive
rational Laurent gcds, dividing out each assigned part. Every
right-hand term is invariant under the retained Weyl group up
to a Laurent unit. For \(G\) this follows from the affine change
of coordinates on the moments, of determinant \(\pm1\). For
\(fL_i-f_i^+\) the two highest weights agree before normalization.
The same invariance holds for \(A_T\), since the retained group
fixes the face cost. Thus every assigned part has this invariance
by uniqueness of gcd up to units.

Each assigned part is a summand of the orbit hull of \(A_T\) at
the level of Newton polytopes. Consequently each has one vertex
throughout each open retained chamber. After centering, its
labels \(v_i\) are nonnegative integers and add across parts.
Normalize at the dominant vertex to constant term one. Its simple
edges divide the corresponding edges of \(A_T\), hence equal
\((1+x_i)^{v_i}\). This also applies to partial products. A
fundamental \(L_i\) can supply only zero labels or its single
unit label, because the complementary labels within \(L_i\) must
again be nonnegative integers.

The normalized parts are integral. For any sufficiently generic
strictly positive cost on \(T\) the minimum term of each supplying
polynomial has coefficient one. For \(G\) take the highest weight
and all \(s\) shortest path lowerings inside \(T\) in the affine
moment determinant. They are forced, the lowerings have multiplicity
one and their paths are a unimodular basis. For the subtracted layer
in (2), its least term is the unique cheapest path to \(b\) from
a retained active start, again with multiplicity one. The other
suppliers are characters. Clear the contents of rational factors by
Gauss's lemma. Their primitive integer representatives have minimum
coefficients dividing one, which gives the claimed integrality.
The coefficient at the opposite vertex is also one. Indeed a Weyl
scalar in addition to a monomial must be one by evaluation at
identity, where the supplying polynomials are nonzero.

Let \(C_T\) be the retained Cartan matrix and star its opposition.
For the normalized part with labels \(v\), use a line \(x_i=c_i t\)
over a prime field with all \(c_i\ne0\). Put \(e=C_T^{-1}(v+v^*)\).
Its specialized degree, leading coefficient and linear coefficient
are necessarily
\[
                 \sum_i e_i,\qquad c^e,\qquad \sum_i c_i v_i.          \tag{4}
\]
The opposite vertex is the unique top term, with exponent \(e\)
in the lowering letters, so its degree cannot drop. The linear
terms come from the simple edges. In any nonzero specialization
of the supplier, drop powers of \(t\) at zero and normalize each
irreducible factor to constant one. The triple (4) must be realized
by a subproduct respecting all multiplicities. Degree and linear
coefficient add, and the leading coefficients multiply. Intersect
the necessary conditions on each part across the lines. Add its
possible label vectors to those of earlier parts, discarding sums
above the edge bounds. Finally intersect across arrival orders.
These are only exclusion tests. A surviving triple need not lift
to a characteristic-zero factor.

## 5. Finite calculation

Use every connected diagram of type A or D of rank two through six
meeting \(S\). Start each chain at its smaller-numbered end. The
orders of the forks are \(2435\) in D4, \(13425,65423\) in D5
and \(765423\) in D6. The last two tips interchange under opposition
only in D5. The connected E6 diagram is unnecessary.

The [checker](tools/check_e8_all_sieve.py) uses the [signed-permutation
alternants](tools/check_wall_end_finish.py) for values and logarithmic
derivatives through second order. It takes the needed prefix of each
of the following lines.

| Run | Prime | Constants |
|---|---:|---|
| Primary | 1009 | \(2,3,7,11,17,19\) |
| Primary | 1013 | \(5,17,37,71,83,89\) |
| Alternate | 1019 | \(11,23,53,79,109,127\) |
| Alternate | 1031 | \(19,29,43,131,31,139\) |

The code checks the retained input labels are at most 100 before
raising a label and shifting by \(\rho\). A larger input would skip
that test. In these diagrams the inverse Cartan row sums are at most
15, so shifted simple deficits are at most \(2\cdot102\cdot15\).
With at most 23040 Weyl summands and reduction between products the
signed 64-bit moment arrays have ample range. The specialized
polynomial divisions are checked exactly. A zero specialization
contributes no obstruction. Tests are also skipped permissively
above 20000 triples, 200000 vectors or 50000 pairs of vectors.
No skip rejects a candidate.

Run from the borel directory.

~~~sh
sage -python tools/check_e8_all_sieve.py
sage -python tools/check_e8_all_sieve.py --alternate
~~~

The checker generates the 225 mixed supports by the inactive
component criterion in the [research record](E8_ALL_SESSION.md).
It assigns one position at a time in the printed order, checking
(3) at each step. Faces through rank four are tested once their
positions have been assigned. Ranks five and six are tested on
complete assignments. The counts are sums over supports.

| Assigned positions | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Primary | 218 | 223 | 1446 | 4047 | 5766 | 4421 | 2136 | 4751 | 0 |
| Alternate | 218 | 223 | 1446 | 4019 | 5766 | 4421 | 2139 | 3792 | 0 |

Seven supports have no possible entries even before the face tests.
The primary run rejects \(244577,61588,8195,3808,27\) extensions at
ranks two through six respectively. Stopping at rank five would have
left 27 assignments on ten supports. For instance, on \(123678\)
with all active labels one and proposed active edge lengths two,
the inequalities are strict and the smaller tests in this run do
not suffice. The rank-six test removes it. The alternate lines
reject \(234439,53543,7853,2947,27\) extensions at these ranks.
An obstruction over one prime is sufficient, so intermediate
counts may differ. Neither run leaves a possible violation, proving
the implication.
