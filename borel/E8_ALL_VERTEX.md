# The critical prime at every mixed E8 vertex

## The result

Let \(G/\mathbb C\) be simple simply connected of type E8. Use
Bourbaki edges \(13,34,24,45,56,67,78\) and \(P=Q\), the common
weight and root lattice. Write
\(\lambda=\sum d_i\omega_i\ne0\) for a dominant integral
weight, \(S=\{i:d_i>0\}\), \(\Phi=\chi_\lambda\), and \(D\) for
logarithmic differentiation. By [Rogers, Theorems 1 and 2](https://arxiv.org/pdf/1701.01538)
the torus restriction of the [Kostant–Michor map](https://arxiv.org/pdf/math/0109066)
is \(D\Phi\) followed by an invertible constant linear map.
Its critical polynomial is
\[
                       J=\det D^2\Phi
\]
up to a nonzero scalar. We study this Jacobian on the torus.

A support is *mixed* if it has at least two nodes and fails the
[simple vertex test](WALL_FACE_SIEVE.md). That test requires
each inactive component to be a chain attached at its end to
a unique active node and at most one such chain per active node.
There are eight rays, 22 simple supports and 225 mixed supports.

**Theorem (project deduction with finite certificates).** The
following hold for every mixed support and arbitrary positive
labels there. Set \(x_i=t^{-\alpha_i}\). The minimum total active
degree in \(t^{-8\lambda}J\) is seven. Up to a nonzero constant its
part of that degree is
\[
                   F=K_0 A_S R_S^{e_S}.
\]
The factors on the right are as follows.

* \(K_0\) is a simple geometric prime of Newton dimension seven.
  The remaining factors, specified in §1, give only conical
  divisorial critical images on radial slices of the leading map.
* Exactly one full Laurent prime \(K\) of \(J\) receives \(K_0\)
  in its initial. It receives it once and also receives every
  copy of \(R_S\). This prime is stable under the full Weyl group
  up to units. Its general point is an ordinary fold with
  nonconical critical image.
* Translate the Newton hull of the complementary product \(J/K\)
  to center its vertices at zero. It is a Weyl orbit hull.
  If \(\sum l_j\omega_j\) is its dominant vertex, then at all
  inactive nodes \(0\le l_j\le a_j\) with \(a_j\) from §1.
  The corresponding edge polynomial is proportional to
  \((1+x_j)^{l_j}\) up to monomials.

The source prime alone does not count inverse sheets above its
branch divisor. Also the statement about \(K_0\) is before any
further restriction to a radial slice. The
[independent review](E8_ALL_VERTEX_REVIEW.md) reconstructs all
residual polytopes by projected column ranks, obtains the same
assignments from cycle equations, and checks the tests over
\(\mathbb Q\).

## 1. The graph factors

Let \(\ell(\gamma)=\sum_{i\in S}\gamma_i\) for a deficit in
simple-root coordinates. Insert \(x_i\mapsto s^{[i\in S]}x_i\)
after removing the highest monomial. The Weyl character formula
gives
\[
 t^{-\lambda}\Phi=1+sU+s^2 V+\cdots,\qquad
 U=\sum_{\gamma>0,\ \ell(\gamma)=1} x^\gamma
\]
with positive roots \(\gamma\). Indeed the inactive denominator
cancels and the first nonidentity numerator term modulo the
inactive Weyl group has degree at least two, as detailed in §4.
Cauchy–Binet, or the [determinant support formula](WALL_DET_NEWTON.md),
now gives
\[
 F=\det(D^2 U|_{\ker\lambda})\ \sim\
 -\det\begin{pmatrix}
   \sum_{\ell(\gamma)=1} x^\gamma\gamma\gamma^t&\lambda\\
   \lambda^t&0
 \end{pmatrix}.
\]
The right side uses simple coordinates for both roots and weights.
A fixed basis on the left only affects the nonzero scalar. Every
term uses the highest weight and seven first roots independent
modulo \(\lambda\). The path formula guarantees existence.

**Centered variables.** Use the finite torus cover assigning to
a deficit its active coordinates and the inactive Dynkin labels
of its negative. The inactive Cartan matrix is invertible, so
this is a lattice injection with finite cokernel. Highest weights
have no angular component. The active coordinates of \(\lambda\)
are strictly positive by positivity of inverse Cartan. In these
variables
\[
             U=\sum_{i\in S} y_i\prod_{B\sim i} T_{B,b(i,B)} .
\]
Here \(B\) runs through the connected inactive components adjacent
to \(i\), \(b(i,B)\in B\) is the unique attachment and \(T_{B,b}\)
is the orbit character of the fundamental weight at \(b\) in \(B\).
To see the orbit assertion, any first root other than its parent
simple root can be lowered by an inactive reflection. Otherwise
its squared length two is bounded above by its pairing with that
parent simple coroot, strictly less than two. Reflecting back
gives the product over components.

We use the same letters for angular characters in lowering
variables after removing their highest monomials. To recover
\(T_{B,b}\) there, take any active neighbor \(i\) of \(b\), add
the monomials in \(U\) supported inside \(B\cup\{i\}\) and divide
by \(x_i\). For a chain \(b_1\cdots b_a\) attached at \(b_1\)
this is \(1+x_{b_1}+\cdots+x_{b_1}\cdots x_{b_a}\).

**Angular multiplicity.** Let \(I\) be the active neighbors
of \(b\). For \(I\ne\varnothing\), let \(k\) be the sum of
the ranks of all other inactive components whose entire set
of parents is contained in \(I\). Put
\[
   a_b=\max(0,|I|+k-2),\qquad A_S=\prod_{B,b} T_{B,b}^{a_b},
\]
with \(a_b=0\) when \(I\) is empty. The
[general column argument](E7_ALL_VERTEX_REVIEW.md) proves
divisibility. In centered coordinates write \(U=T_{B,b} Z+U'\).
The directions at parents \(I\) and those \(k\) other angles
annihilate both \(U'\) and \(T_{B,b}\) identically. After imposing
\(\ker\lambda\) at least \(|I|+k-1\) such directions remain.
Their Hessian columns are
\((D_vZ)D T_{B,b}+T_{B,b}D^2Z(v,-)\). At most one column can
use the first summand in the determinant. This proves the
power without any assumption on reducedness.

The table gives all positive \(a_b\). An entry \(b^a\) means
\(a_b=a\) and a bare node has exponent one. The component is
read from the support, so the same node can index different
characters in a row. For instance support 15 gives the A3
exterior square at 4 twice, while 16 gives the D4 vector
character at 5 once.

| Nodes and powers | Supports |
|---|---|
| 2 | 45, 456, 458, 4567, 4568, 4578, 45678 |
| 2 5^2 | 47, 48, 478 |
| 2 5^3 | 467, 468, 4678 |
| 2 5^5 | 46 |
| 2 6 | 457 |
| 2^3 | 34, 134 |
| 2^3 3^5 | 14 |
| 3 | 145, 147, 148, 1456, 1458, 1478, 14567, 14568, 14578, 145678 |
| 3 5 | 1467, 1468, 14678 |
| 3 5^3 | 146 |
| 3 6 | 1457 |
| 3^3 5 | 24 |
| 3^4 | 124 |
| 4 | 23, 237, 238, 356, 358, 2367, 2368, 2378, 3567, 3568, 3578, 12356, 12358, 23678, 35678, 123567, 123568, 123578, 1235678 |
| 4 5 | 236 |
| 4 6 | 357, 12357 |
| 4^2 | 15, 2356, 2358, 23567, 23568, 23578, 235678 |
| 4^2 6 | 2357 |
| 4^3 | 25, 125, 135 |
| 4^4 | 35, 1235 |
| 4^5 | 235 |
| 5 | 16, 26, 36, 126, 136, 247, 248, 1236, 2478, 3467, 3468, 13467, 13468, 34678, 134678 |
| 5^2 | 1246, 2346, 2467, 2468, 12346, 24678 |
| 5^3 | 346, 1346 |
| 5^4 | 246 |
| 6 | 157, 257, 1257, 1357, 2457, 3457, 12457, 13457, 23457, 123457 |
| 6^3 | 58 |
| 6^4 | 578 |
| 6^5 | 57 |
| 7^5 | 68 |

**Shared multiplicity.** Suppose two or more parents meet a
component \(B\) of rank at least two, all at a single node.
Then \(U=R_S T_{B,b}+U'\) in centered variables with \(U'\)
independent of \(B\). Apply the column argument to the
\(\operatorname{rank}B\) angular directions of \(B\), all lying
in \(\ker\lambda\). This yields \(e_S=\operatorname{rank}B-1\)
copies of the shared coefficient \(R_S\). The E8 possibilities
are exactly the following, with any subset of the extra nodes
allowed. Elsewhere \(e_S=0\).

| Required parents \(i,j\) | Extra nodes | Common chain | \(e_S\) |
|---|---|---|---:|
| 23 | 1 | 45678 | 4 |
| 25 | 678 | 431 | 2 |
| 35 | 1678 | 42 | 1 |

In lowering letters \(R_S=x_i A_i+x_j A_j\), where \(A_2=1\)
and \(A_3,A_5\) are the chain polynomials on the maximal inactive
initial segments of \(1,678\) respectively. An empty chain has
polynomial 1. All divisibilities descend from the cover since
the Laurent ring upstairs is free over the original ring, split
by lattice cosets. Within each row the listed bases are pairwise
coprime geometric primes. The [verifier](tools/check_e8_all_vertex.py)
checks the exact root characters and, for each base, a degree-one
variable whose two coefficients are coprime. Coprimality over
\(\mathbb Q\) persists over \(\mathbb C\) by Gauss's lemma and
extension of constants, or by taking conjugate factors. Each
base uses at most six letters.

**Critical images.** On any connected component of a slice
where the monomial along \(\lambda\) is constant, take \(DU\)
modulo \(\mathbb C\lambda\). Its Jacobian determinant is \(F\).
The active components before projection are the parent summands
of \(U\). A vanishing angular factor forces all corresponding
parent summands to vanish. For two or more parents some nonzero
linear combination killing \(\lambda\) then vanishes. For a
single parent the positive exponent implies private angles in
another component. All their derivatives vanish. On the shared
factor the common angular derivatives vanish. Thus any divisorial
image supplied by the listed factors lies in and hence equals
a homogeneous hyperplane.

## 2. The Newton hull and the simple residual prime

Write \(F_*=F/(A_S R_S^{e_S})\), \(B_*=\operatorname{Newt}F_*\).
All claims about this polytope are uniform in the positive labels.
We describe both its construction and why the edge tests suffice.

For an arbitrary cost on the deficit lattice, act by the inactive
Weyl group to make inactive costs nonnegative. This fixes
\(\lambda\) and permutes the first roots. Add a sufficiently
large multiple of \(\ell\). Now all costs are dominant, and
the minimizing face of the full normalized determinant belongs
to \(F\). The [inclusive-path formula](WALL_DET_NEWTON.md)
gives its minimum by adding the eight shortest costs from the
active nodes and subtracting the largest. Subtract seven times
the added multiple to recover the minimum for \(F\). The formula
depends only on \(S\). The same is true after division since
Minkowski sums add support functions.

### From distance orders to certified edges

For generic costs positive on the inactive nodes, write \(D(i)\)
for the inclusive shortest distances, after a common large shift
on the active nodes. Their strict order can be any permutation
in which each inactive node has an earlier neighbor. Indeed
choose arbitrary positive distances in this order, set the
active costs to their distances, and the inactive costs to
\(D(i)-D(p(i))\), where \(p(i)\) is the earliest neighbor.
Following parents attains these distances and no other walk
can improve them. Conversely the shortest-path recurrence
forces exactly these costs. The distance-to-cost matrices on
the strict regions are triangular after reordering.

Write \(\beta_j\) for the simple-root sum on the chosen path
to \(j\). To obtain the minimizing vertex for \(B_*\), add
all paths except the last. The angular factors have constant
initial. For a shared factor subtract \(e_S\) copies of the
simple root at the nearer parent. The inactive reflections
on the resulting vertices are
\[
        v\longmapsto v-\big((Cv)_j+a_j-e_S[j=4]\big)\alpha_j,
\]
where \(C\) is the Cartan matrix. The shift follows by reflecting
the divided factors. A normalized angular character shifts by
\(-\alpha_j\) at its first node, a normalized shared coefficient
by \(+\alpha_4\). Reflecting gives all vertices because any
generic cost can be taken to the chosen chamber.

Two adjacent entries of a feasible order may be interchanged
if the new order is feasible. At equality the two regions
share a wall, since no other distances tie and the cost
matrices agree there. Distinct resulting vertices give an
edge. If interchange is impossible the later entry is inactive
and the earlier one is its earliest neighbor. The equality
is then the wall of zero cost at that inactive node. The
other region is obtained by reflecting. Again a distinct
vertex gives an edge. In this latter case at the wall only
one distance tie occurs. On the positive side the tied child
must come second since it has no earlier alternative parent.
Other nearby orders are excluded by strict inequalities.
These arguments certify every edge used below. Missing edges
could only enlarge the list to be excluded.

### Integral placements

A Minkowski summand assigns to each vertex \(v\) its unique
maximizing vertex \(u_v\) for a cost in the interior of the
corresponding normal cone. Equivalently use minimizing cones
throughout. Along an edge
\[
     u_v-u_w=c(v-w),\qquad 0\le c\le1,\qquad
          c\,\gcd(v-w)\in\mathbb Z
\]
for integral summands. Every summand vertex occurs. These
facts follow from addition of exposed faces.

The [first computation](tools/check_e8_all_vertex.py) checks
dimension seven and finds a primitive edge at every support.
Exactly one complex prime of \(F_*\) receives that edge, with
multiplicity one. The complementary product is rational up
to a Laurent unit. In fact every automorphism of \(\mathbb C\)
over \(\mathbb Q\) preserves the unique recipient and hence
also the product of all remaining factors. Normalize by a
vertex term to remove the unit.

The complementary product has zero assigned displacement on
the chosen edge. Assign zero to both endpoints by translation.
For each remaining vertex intersect the finite lists allowed
from assigned neighbors. Propagate forced values, branch over
all remaining options and reject inconsistent edges. The code
requires a connected graph and verifies the vertices also by
enumerating acyclic parent orders. The totals are 113,968
vertices and 761,476 certified edges. Of 225 supports, 185
give only the zero assignment. The remaining 40 give 49
nonconstant assignments. These are necessary possibilities
for a rational factor.

## 3. A coordinate-face lemma and the 49 exclusions

Here is a useful label-independence result. It applies to
simply laced finite irreducible diagrams with first layer
as above.

**Deletion lemma.** Delete any one node \(i\). Call the
components left without an active node private, and let \(m\)
be the sum of their ranks. The minimum \(x_i\) exponent in
\(F\) is \(m\). The entire polynomial at this minimum depends
on the positive labels only through a nonzero scalar. In the
bordered determinant normalization of §1 this scalar is the
square of the simple coefficient of \(\lambda\) at \(i\).

**Proof.** First roots with \(\gamma_i=0\) span precisely the
other components, a space \(H\) of dimension \(7-m\) in E8.
Root supports are connected. Conversely inside each component
containing active nodes take shortest paths starting at an
active node with no other active nodes on the path. The path
sums are roots and a coherent selection gives a triangular
basis. In a private component \(B\) the simple coefficients
of \(\lambda\) solve
\[
     C_B\,\lambda_B=\lambda_i e_b,
\]
where \(b\) neighbors \(i\) and \(\lambda_i>0\) denotes the
simple coefficient. Thus modulo \(H\) the vector \(\lambda\)
is \(\lambda_i\) times a fixed nonzero vector. The first roots
with \(\gamma_i=1\), together with \(H\), span the whole space.
Take a shortest path from an active node to \(i\) and extend
it to each node of every private component. These are again
first roots and triangular after projection. Hence a least-cost
basis modulo \(\lambda\) uses a basis of \(H\) and \(m\) roots
with \(\gamma_i=1\). Every such bordered determinant scales
by \(\lambda_i\). Squaring and summing proves the claim. In
other ranks replace seven by the rank minus one.

The same proportionality holds for \(F_*\) since the divided
factors do not depend on labels. In E8 all of them have
minimum \(x_i\) exponent zero. Thus for these faces we may
set all active labels to one. The witness rows in the verifier
give a deleted node \(i\), a varying letter \(k\) and a prime
\(p\). Substitute
\((2,3,5,7,11,13,17,19)\) for the letters, multiplying the
\(i\)-th by \(s\) and the \(k\)-th by \(t\). Take the \(s^m\)
coefficient of the bordered determinant and divide by the
specialized initial of the graph factors. Reduce modulo \(p\)
and strip the lowest power of \(t\).

The verifier checks the predicted full width in \(t\) survives.
By Gauss's lemma a rational factorization gives integral
primitive factors after clearing contents. The width of each
factor cannot increase under specialization and widths add,
so each must keep its face width. Thus the proposed width
from the assigned vertices must be a subset sum of the
irreducible factor degrees with multiplicities. The 43 tests
exclude all 49 assignments. This is a certificate about a
characteristic-zero polynomial for every choice of labels.
The [second computation](E8_ALL_VERTEX_REVIEW.md) instead uses
rational factorizations on a different line.

It follows that \(F_*=K_0\) is a geometric prime up to Laurent
units. Its dimension distinguishes it from every divided
factor. Initial forms multiply, so exactly one prime \(K\)
of the full determinant receives \(K_0\), and does so simply.

## 4. Every shared copy goes to the same full prime

The 26 shared supports have a common chain with \(m-1\) nodes,
\(m=3,4,6\). Work in centered variables. Write \(u_1,\ldots,u_m\)
for the defining letters with \(\prod u_k=1\),
\(T=\sum u_k\), \(E_2=\sum_{k<l}u_k u_l\). Let \(p,q\)
be the parent letters and \(I,J'\) their satellite characters
on chains of rank at most three. The remaining variables are
independent of this common chain. Thus
\[
         R=pI+qJ',\qquad U=RT+U'.
\]
We write \(R\) for the centered shared factor, differing from
\(R_S\) by a unit. The larger satellite and the possible
angular factors outside the common chain require keeping the
spectator variables throughout.

### The coefficient in the second layer

Expansion of the Weyl denominator gives the second layer \(V\)
as the sum of the symmetric square of \(U\) and the grade-two
root monomials, with one Cartan square subtracted at each parent
of label one, including any active nodes outside the pair. To
verify the numerator assertion, take a reduced word in order
of action on \(\lambda+\rho\). Every step subtracts a positive
integer multiple of its own simple root. The first active
step at \(a\) costs at least \(d_a+1\). Attaining cost two
requires \(d_a=1\) and no earlier neighboring inactive step.
The earlier steps then commute past the active step and no
further active step can occur. Grouping numerator terms by
the inactive Weyl group leaves that reflection with negative
sign. Division by the inactive denominator gives its attached
Levi character with doubled highest weights. This is the
Cartan square in the formula.

The grade-two roots containing both parents contribute
\(pqIJ'E_2\), and all other grade-two roots contribute at
most an affine polynomial in \(T\) with spectator coefficients.
Here is a diagram proof. Removing either parent leaves chains.
Roots avoiding a parent therefore have only coefficients zero
and one. On the common chain a remaining parent contributes
either the whole defining orbit or no common dependence.
Indeed the common chain ends at the omitted arm and its only
connection to the rest is through the other parent. Varying
the end of a path there includes the empty segment. A root
avoiding both parents cannot touch the common chain.

For a root using both parents all other active coefficients
vanish. Along a chain let \(z_1,\ldots,z_l\) be the simple
coefficients, with \(z_{l+1}=0\) and \(z_0=a\) the sum of
the attached parent coefficients. The chain contribution to
half the norm squared, including the attaching edges, is
\[
          \frac12\left(\sum_{j=0}^l(z_j-z_{j+1})^2-a^2\right).
\]
On a satellite \(a=1\), so the minimum is zero, attained
by a single unit drop. On the common chain \(a=2\), the
minimum is \(-1\), attained by two distinct unit drops.
The parents themselves contribute two. Norm two therefore
forces each minimum and zero coefficients in every disconnected
part. Conversely these vectors of norm two are roots. One
can lower a positive norm-two lattice vector by a simple
reflection at a positive pairing, which is one unless the
vector is that simple root. The single and double drops give
the asserted defining and exterior-square characters after
centering.

On \(R=0\) put \(B=pI=-qJ'\), \(\delta_a=[d_a=1]\) and
\(\sigma_I=e_2(I)/I^2\) for the second elementary polynomial
in the defining satellite letters, zero on an empty satellite.
Use the analogous \(\sigma_{J'}\). Modulo polynomials in \(T\)
with spectator coefficients,
\[
 \begin{aligned}
 V|_{R=0}&\equiv c E_2,\\
 c/B^2&=-3+\delta_i+\delta_j+
         (2-\delta_i)\sigma_I+(2-\delta_j)\sigma_{J'}.
 \end{aligned}
\]
Indeed the symmetric square is \((U^2+U(t^2))/2\), and for
each defining character \(I(t^2)=I^2-2e_2(I)\), with Cartan
square \(I^2-e_2(I)\). The mixed root orbit contributes
\(-B^2 E_2\). In dominant satellite limits both \(\sigma\)'s
tend to zero, while the constant is at most \(-1\). Thus \(c\)
is nonzero in the spectator field.

### The pencil at the common divisor

At a general point of \(R=0\) the subspace
\[
            W=\{w:\ \sum w_i=\sum u_i w_i=0\}
\]
of common angular directions is killed by \(DU\) and by
\(D^2U\) before restriction. Its dimension is \(m-2\).
The determinant order found in §§1–3 is exactly \(m-2\).
This order is unchanged on the finite étale cover, so \(W\)
is exactly the kernel after restriction to \(\ker\lambda\).

Remove the highest monomial from the full Hessian, eliminate
a direction pairing nontrivially with \(\lambda\), and divide
the remaining seven by seven Schur complement by \(s\). Its
constant term is \(D^2U|_{\ker\lambda}\). At first order on
\(W\) the correction from the eliminated direction vanishes
since both \(DU\) and \(D^2U\) kill \(W\) at \(R=0\).
After differentiating substitute \(q=(sh-pI)/J'\). Hold
\(W\) fixed. Eliminate an invertible complementary minor at
order zero. The extra Schur product begins in order two,
so up to a nonzero factor independent of \(h\) the order
\(m-2\) coefficient of the normalized determinant is
\[
                \det_W(h D^2T+D^2 V|_{R=0}).
\]
Here normalization removes the initial \(s^7\). A polynomial
in \(T\) adds only a multiple of \(D^2T\) on this space.
The matrix of \(D^2E_2\) restricts to that of
\(\operatorname{diag}(Tu_i-2u_i^2)\). After an affine change
of parameter with nonzero spectator slope and translation
Laurent in \(u\) over the spectator field, complementary minors
of the rows \(1,u\) give
\[
      L(H)=\sum_{i<j}(u_i-u_j)^2\prod_{k\ne i,j}u_k(H+u_k).
\]

The [general pencil theorem](E7_ALL_VERTEX_REVIEW.md) gives
irreducibility over the ordered product-one torus and a pole
in its monic normalization away from \(T=0\). To recall the
argument, set \(w_i=1/u_i\), \(P=\prod(1+H w_i)\), \(z=\sum w_i\).
Then
\[
                  H L=m z P-(m+H z)P'.
\]
On \(z=0\) near \(P=1+H^m\), the letters \(w_i\) can be
ordered holomorphically, but \(L=-mP'/H\) has fixed nonzero
leading coefficient and arbitrary small lower coefficients.
Small braids of its roots realize \(S_{m-2}\) while fixing
the ordered letters. For the pole set
\(w=(a,1,\ldots,1,a^{-1})\) with \(a+a^{-1}=2-2m\).
Here \(z=T=-m\), the leading coefficient vanishes and the next
one is \(4m^2(m-2)\). This survives independent spectators
and the stated affine change. The
[review](E8_ALL_VERTEX_REVIEW.md) checks absolute irreducibility
and the pole a second way.

Suppose \(J/K\) took \(e>0\) copies of \(R\) in its initial.
Strip the initial orders in \(s\) of \(K\) and \(J/K\)
separately. After the substitution for \(q\), each new order
is at most the multiplicity of \(R\) in that initial, by
the coefficient of the corresponding highest power of \(h\).
Their sum is \(m-2\) by the displayed pencil, so both bounds
are attained. In particular \(J/K\) gives a factor of degree
\(e\) of the pencil. Its coefficients are Laurent in \(u\)
over the spectator field, because \(q\) has nonzero spectator
constant term. The leading coefficient is a unit after
inverting \(T\). Indeed all angular factors in shared rows
are either \(T\) or satellite characters independent of \(u\).
Since the pencil is irreducible this would give its entire
monic normalization regular away from \(T=0\), a contradiction.

## 5. The Weyl group and the fold

The inactive Weyl group fixes the unique seven-dimensional
initial prime up to units and hence fixes \(K\). At every
strictly positive cost each complementary factor has a monomial
initial. Indeed every such minimizing face of the full
determinant is a subface of the active-degree face by the
[path theorem](WALL_DET_NEWTON.md), and the inclusion passes
to summands by addition of faces. Only angular factors remain
in the complementary initial and each has constant term one
and nonnegative exponents.

For an active wall at \(i\) set its cost to zero and take
the others generic positive. Choose shortest paths. There
are two terminal nodes \(p,q\ne i\) in this forest. With at
least three active nodes take leaves in two other trees. With
two active nodes, an inactive neighbor of \(i\) must be its
child, providing a leaf in addition to one from the other
tree. If there is no such neighbor, \(i\) is a diagram leaf
and the other active node is its neighbor. The remaining
tree then has the other two diagram leaves as terminals.

Raise the costs of \(p,q\) to make them tied and strictly
farthest. All shortest paths remain unique since neither
terminal occurs on another chosen path. Perturb to positive
costs at \(i\), compensating at terminals in its tree so the
tie persists. The positive-side initial has just two extremal
vertices, omitting one or the other terminal. Their projections
modulo \(\alpha_i\) are distinct by the terminal coordinates.
The entire wall face has the same projected segment. In fact
its vertices are exposed by arbitrarily small generic
perturbations. On the positive side only the two chosen
vertices can occur, and on the other side their reflected
images have the same projections. The projected positive
face of each summand is contained in its projected wall
face. Equality of the sums forces equality separately,
for example by support functions. Thus only \(K\) has a
nonpoint projected wall face. Reflection in the wall preserves
that property, proving stability of \(K\) under every active
simple reflection.

Center the complementary Newton hull by the barycenter of its
vertices. It is now invariant and has a single maximizing
vertex throughout each open chamber by the monomial assertion.
Thus it is an orbit hull. The dominant vertex has integral
Dynkin labels since differences of neighboring vertices
are in \(Q\). As \(P=Q\), centering uses an integral translation.
The centered polynomial is invariant too. The scalar under any
reflection is one on evaluating at the identity, where \(J\)
is nonzero by its positive definite weight second moment.
The inactive labels at the dominant vertex are exactly the
multiplicities of the remaining angular characters at their
first nodes. Each such character has edge \(1+x_j\) there,
as also checked by the verifier. This proves the bounds.

Finally take integral positive costs at a strict two-terminal
tie as above. Let \(l_j\) be the path costs, \(L=\max l_j\),
\(X_j=t^{-\beta_j}=s^{l_j}Y_j\), and
\(\lambda=\sum_j a'_j\beta_j\). The two terminal coefficients
are positive since they are the original simple coefficients.
In logarithmic \(X\)-coordinates put \(g=D\log\Phi\),
\(H=D^2\log\Phi\). A deficit with nonzero path coordinate
at \(j\) costs at least \(l_j\), with equality only for
\(\beta_j\), of multiplicity one. The same leading estimate
holds in the logarithm since all nonconstant deficits cost
positively. Hence
\[
       g=-a'+O(s),\qquad H=\operatorname{diag}(s^{l_j})
                              (\operatorname{diag}(Y_j)+O(s)).
\]
The critical equation for small nonzero \(s\) becomes
\[
 s^L(1+g^tH^{-1}g)
       =(a'_p)^2/Y_p+(a'_q)^2/Y_q+O(s)=0.
\]
Fix \(Y_p=1\) and other free letters at one. Lift
\(Y_q=-(a'_q/a'_p)^2\) by the implicit function theorem.
Only \(K\) can vanish there. The kernel \(s^L H^{-1}g\)
has limiting coordinates \(-a'_j/Y_j\) on the two terminals
and zero elsewhere. Their opposite signs give a nonzero
derivative of the displayed equation along the kernel.
Corank one and this transversality give an ordinary fold.
By symmetry \(H^{-1}g\) represents the branch normal for
\(D\Phi\) and pairs with that target as \(-\Phi\ne0\).
Thus the image is nonconical. Both conditions hold generically
on the irreducible prime \(K\).

## Reproduction

From the borel directory use Sage.

~~~sh
sage -python tools/check_e8_all_vertex.py
sage -python tools/check_e8_all_vertex_pencil.py
sage -python tools/check_e8_all_vertex_review.py
~~~

The computations concern root data, finite assignments,
polynomial identities and factorizations. Label uniformity,
the passage to the full determinant, and the source fold
are deductions above. No priority or external-review claim
is made.
