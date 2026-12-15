# E7 mixed vertices and the critical prime of the first layer

## Result

Let \(G\) be simply connected and simple of type E7 over \(\mathbb C\).
Use Bourbaki edges \(13,34,45,56,67,24\), weight and root lattices
\(P,Q\), simple roots \(\alpha_i\) and fundamental weights
\(\omega_i\). Let \(\lambda=\sum_i d_i\omega_i\ne0\) be dominant
integral. The active set \(S\) consists of nodes with \(d_i>0\).
The inactive components are the connected components after deleting
\(S\). Set \(M=Q+\mathbb Z\lambda\). The character of the irreducible
module is \(\Phi\) and \(D\) denotes logarithmic differentiation.
By [Kostant–Michor, §§2–3](https://arxiv.org/pdf/math/0109066)
and the [torus formula of Rogers, Theorem 1](https://arxiv.org/pdf/1701.01538),
the critical determinant on the torus of the trace-projection map
is \(J=\det D^2\Phi\) up to a nonzero scalar. We work with the
characteristic-zero Laurent polynomial.

Call a support *mixed* if it is neither a ray nor a
[simple highest vertex](WALL_FACE_SIEVE.md). For a simple vertex
each inactive component is a chain attached at an end to just one
active node and no two chains attach to the same active node.
There are seven rays, seventeen simple supports including the full
one, and 103 mixed supports. This note treats all the mixed supports
uniformly in their positive labels.

**Theorem (project deduction).** Put \(x_i=t^{-\alpha_i}\) and
take the initial of \(t^{-7\lambda}J\) for minimum total active
degree. It is a Laurent unit times
\[
              K_0\,A_S\,R_S^{e_S}.
\]
Here \(A_S\) and \(R_S^{e_S}\) are the explicit factors in §1.
The residual prime \(K_0\) has multiplicity one and is geometrically
irreducible on both \(Q\) and \(P\). Every nonconical divisorial
critical image on a radial slice of the first layer comes from
\(K_0\). This last assertion allows several components upon
restriction to a slice.

Exactly one prime \(K\) of \(J\) receives \(K_0\) in its initial.
It is simple and Weyl stable up to Laurent units, on \(Q\) after
stripping the weight, and also on \(M,P\). It receives **all**
copies of \(R_S\). Its general point gives an ordinary fold with
nonconical critical image. The complementary product of factors
with multiplicities has a Weyl orbit hull up to translation. At
its dominant vertex the inactive labels are bounded by the
multiplicities in \(A_S\), at the first nodes of the indicated
chains, and at 4 for the exterior square. Every nonconstant
inactive edge polynomial is a power of \(1+x_i\), up to units.

The proof uses the [Newton support formula](WALL_DET_NEWTON.md),
the strategy of the [E6 first-layer proof](E6_ALL_VERTEX.md),
and the exact certificates here. The larger common chains and
the exterior square require additional checks. This theorem
concerns the source critical locus. The width of \(K\) and the
passage from the leading inverse map to monodromy are separate
questions. In particular \(M\) itself need not be the quotient
by the full deck group. For \(\lambda\notin Q\) one still has
the [twisted-inversion pairing](WALL_FOLD_E7_PARITY.md).

The [independent review](E7_ALL_VERTEX_REVIEW.md) derives the
two tables from the diagram, reconstructs the Newton hull from
path orders and proves a full symmetric group theorem for the
common-chain pencil in every chain size.

## 1. Explicit factors

For a chain \(b=b_1\cdots b_a\) write
\(P_b=1+x_{b_1}+\cdots+x_{b_1}\cdots x_{b_a}\).
Set
\[
 W=1+x_4(1+x_2)(1+x_3)+x_2x_3x_4^2,
\]
the exterior square on \(2,4,3\) normalized by its highest
monomial. Strings of digits in the support column denote sets
of nodes. Unlisted mixed supports have \(A_S=1\).

| \(A_S\) | Supports |
|---|---|
| \(P_{2}^2 P_{3}^4\) | 14 |
| \(W\) | 15 |
| \(P_{4567}\) | 23 |
| \(P_{31}^2 P_{567}\) | 24 |
| \(P_{431}^2\) | 25 |
| \(P_{2}^2\) | 34, 134 |
| \(P_{42}^3\) | 35 |
| \(P_{2}\) | 45, 456, 457, 4567 |
| \(P_{2} P_{5}^4\) | 46 |
| \(P_{2} P_{56}^2\) | 47 |
| \(P_{6}^4\) | 57 |
| \(P_{3}^3\) | 124 |
| \(P_{43}^2\) | 125 |
| \(P_{42}^2\) | 135 |
| \(P_{3}\) | 145, 147, 1456, 1457, 14567 |
| \(P_{3} P_{5}^2\) | 146 |
| \(P_{4}^4\) | 235 |
| \(P_{45}\) | 236, 2367 |
| \(P_{456}\) | 237 |
| \(P_{5}^3\) | 246 |
| \(P_{56}\) | 247 |
| \(P_{5}^2\) | 346, 1346, 2467 |
| \(P_{42}\) | 356, 357, 3567 |
| \(P_{2} P_{5}^3\) | 467 |
| \(P_{4}^3\) | 1235 |
| \(P_{5}\) | 1246, 2346, 3467, 12346, 13467 |
| \(P_{3} P_{5}\) | 1467 |
| \(P_{4}^2\) | 2356, 2357, 23567 |
| \(P_{4}\) | 12356, 12357, 123567 |

For \(R_S\), let \(b_2=x_2\), \(b_3=x_3\) times \(P_1\) if 1
is inactive and times one otherwise, and \(b_5=x_5\) times
\(P_{67}\) if 6 and 7 are inactive, \(P_6\) if only 6 of those
two is inactive, and one if 6 is active. In each row
\(R_S=b_i+b_j\). The shared chain has \(m-1\) nodes and
\(e_S=m-2\). Elsewhere \(R_S^{e_S}=1\).

| \(ij\) | Chain | \(e_S\) | Supports |
|---|---|---:|---|
| 23 | 4567 | 3 | 23, 123 |
| 25 | 431 | 2 | 25, 256, 257, 2567 |
| 35 | 42 | 1 | 35, 135, 356, 357, 1356, 1357, 3567, 13567 |

Each displayed base is irreducible in the root Laurent ring by
linearity in one variable with coprime coefficients. For \(W\)
use \(x_2\) with coefficients \(x_4(1+x_3+x_3x_4)\) and
\(1+x_4+x_3x_4\). The factors within a row are nonassociate.

## 2. A prime for all positive labels

Write \(\ell\) for the indicator of \(S\). Scale \(x_i\) by
\(s^{\ell_i}\) in the normalized character, so that
\[
 t^{-\lambda}\Phi=1+sU+s^2 V+\cdots,\qquad
 U=\sum_{\gamma>0,\ \ell(\gamma)=1} x^\gamma .
\]
Here \(\gamma>0\) ranges over positive roots. The Weyl denominator
gives the stated multiplicity one after cancellation of the
inactive subsystem. A nonidentity coset term in the numerator
starts in degree at least two, as also checked in §4.

At total active degree six the initial of the normalized
determinant is proportional to
\[
 F=\det(D^2 U|_{\ker\lambda})\ \sim\
 d^t\operatorname{adj}(H)d,\quad
 H=\sum_{\ell(\gamma)=1} (C\gamma)(C\gamma)^t x^\gamma ,
\]
where \(C\) is the Cartan matrix, \(\gamma\) is in simple
coordinates and \(d=(d_i)\). Indeed Cauchy–Binet requires the
highest weight and six independent first-layer columns modulo
that weight. Passing to Dynkin labels sends \(\lambda\) to \(d\).

The hull of \(F\) depends only on \(S\). To evaluate its minimum
at an arbitrary cost first make the inactive costs dominant by the
inactive Weyl group. This fixes \(\lambda\) and permutes the roots
of the first layer. Add a sufficiently large multiple \(a\ell\)
so the cost is dominant and one takes a face of the initial.
The [Newton lemma](WALL_DET_NEWTON.md) gives the minimum deficit
of the full determinant by summing the shortest inclusive path
costs from \(S\) and subtracting the largest. Subtract \(6a\).
Two choices of positive labels can be compared with the same
large \(a\), proving the assertion.

The [first certificate](tools/check_e7_all_vertex.py) checks
divisibility of **each** nonzero cofactor on \(S\) by
\(A_S R_S^{e_S}\). Call the quotient of \(F\) by this product
\(F_*\). Its Newton hull \(B\) is label-independent by addition of
support functions. Only for computing \(B\) can we now use all
active labels one. In every mixed support \(\dim B=6\).

### Integral summands and the finite exclusions

For a Minkowski summand of \(B\) the vertex \(v\) of \(B\)
determines a vertex \(a_v\) of the summand by maximizing on
the interior of the same normal cone. Every summand vertex
occurs. Along an edge \(v w\),
\[
               a_w-a_v=q(w-v),\qquad 0\le q\le1.
\]
Indeed exposed faces add. For integral summands on \(Q\) the
possibilities are \(q=j/\gcd(w-v)\) using the simple coordinates.

In every row an edge is primitive even in \(P\), tested by gcd
one of \(C(w-v)\). Exactly one complex prime of \(F_*\) takes this
edge and does so simply. Its complementary product is rational
up to units. In fact every automorphism of \(\mathbb C\) over
\(\mathbb Q\) preserves that prime by uniqueness and preserves
the complementary product. Normalizing by a vertex monomial with
its coefficient gives rational coefficients. To exclude this
product it thus suffices to exclude nonconstant **rational**
factors with zero length there.

Set both assigned endpoints on that edge equal to zero by
translation. At each new vertex intersect the finite step lists
from all known neighbors. Assign forced values immediately and
branch on all possibilities at a remaining neighbor when needed.
The connected edge graph makes the procedure exhaustive.
The verifier constructs \(B\) and the edges by exact rational
polyhedral arithmetic. Across 103 mixed supports, 84 have no
nonconstant assignment. The other 19 have a total of 24.

For each remaining assignment the certificate specifies a height,
one coordinate \(k\), an expected width \(c>0\) of the assigned
vertices over that face, and a prime number. The table
`WITNESSES` in the script uses digit sums for the height, e.g.
226 denotes \(2z_2+z_6\) on a deficit \(z\). Every nonzero
exposed cofactor row **after division** is proportional to the
exposed sum at all active labels one. Thus the exposed polynomial
is fixed up to nonzero scalar for every choice of positive
labels. The scalar cannot vanish by the hull argument.

Put the letters \(x_i\) equal to \(2,3,5,7,11,13,17\) in order
and multiply the \(k\)-th by an indeterminate. After removing the
lowest power and reducing modulo the indicated prime, both
extremal coefficients survive. A rational factor of width \(c\)
would give a factor of degree \(c\) on this line over the finite
field. Indeed clear primitive contents by Gauss's lemma. Widths
add and cannot increase in the specialization, so each width
must be preserved. The subset sums of the irreducible degrees
with multiplicity exclude \(c\) in all 24 tests.

This proves geometric irreducibility on \(Q\). Put \(K_0=F_*\).
It is distinct from the removed factors by dimension. Under the
finite étale isogeny for \(Q\subset P\) its pullback is reduced
and the isogeny kernel acts transitively on the primes above it.
These translations preserve their hulls. If it split, its chosen
primitive edge would therefore split into equal integral pieces
in \(P\), which is impossible. Multiplication of initials now
gives a unique simple full prime \(K\) carrying \(K_0\). Its
pullback also remains prime because the translated factors
would each have to carry the same simple \(K_0\).

## 3. Critical values of the leading map

Pass to a finite monomial cover with active letters independent
of the inactive subsystem. Explicitly send a deficit to its active
coordinates and the inactive Dynkin labels of its negative.
The map of lattices is injective of finite index by invertibility
of the inactive Cartan matrix. Thus \(U=\sum_{i\in S} y_i A_i\),
where \(A_i\) is the product of the characters of the inactive
components attached to \(i\), each indexed by its attachment
node. These characters follow either from the grade-one Levi
action or by reflecting the simple root \(\alpha_i\) through
the inactive group. For the latter argument any other first-layer
root can be lowered in an inactive direction. Otherwise its
squared length two would be at most its pairing with
\(\alpha_i^\vee\), which is strictly less than two. The highest
weight \(\lambda\) has zero angular component and strictly
positive active coefficients in this frame.

Restrict to a radial slice on which the monomial for the primitive
vector in \(Q\) along \(\lambda\) is constant, on any connected component,
and project \(DU\) modulo \(\lambda\). The active components of
\(DU\) before projection are the masses \(y_i A_i\). The angular
components are the inactive logarithmic derivatives. Vanishing
of a factor in \(A_S\) forces the masses attached at its first
node (node 4 for \(W\)) to vanish. For every listed factor either
at least two such masses vanish, or its unique parent has another
inactive component attached to that parent alone. The verifier
checks these alternatives from the graph, and checks the entire
angular orbit at each node. In the former case a nonzero linear
combination annihilating \(\lambda\) vanishes on the target.
In the latter all derivatives in the other component vanish.
On \(R_S=0\) the common chain derivatives vanish by the factorization
in §4. Each alternative puts the image in a homogeneous linear
hyperplane. If this gives a divisor, it is that hyperplane.
Only \(K_0\) can therefore give a nonconical branch divisor.

## 4. Why the shared factors cannot separate

Here the pair \(ij\) and chain are as in §1. In centered
coordinates write \(u_1,\ldots,u_m\) for the defining letters
on the common chain, of product one. Put
\[
 T=\sum_k u_k,\qquad E_2=\sum_{k<l}u_k u_l,\qquad
 R=pI+qJ',\qquad U=RT+U'.
\]
The letters \(p,q\) correspond to the two parents, \(I,J'\)
to their other attached chains, and \(U'\) is independent of
\(u\). The satellite characters \(I,J'\) are 1, an A1 defining
character or an A2 defining character, with precisely the
chains described for \(b_i,b_j\) in §1. The shift between
\(R\) and \(R_S\) is a Laurent unit. A satellite can itself
meet an additional active node. All arguments below use only
independence of \(U'\) from the common chain.

### The pencil

At a general point of \(R=0\) the kernel of
\(D^2U|_{\ker\lambda}\) is exactly the angular space
\[
 {\cal W}=\{w\in\mathbb C^m:\ \textstyle\sum w_k
                          =\sum u_k w_k=0\}.
\]
It lies in the kernel even before restriction since \(R=0\)
and \(D_wT=0\). Its dimension \(m-2\) is the determinant order
from §2, so the corank cannot be larger.

Remove the highest weight monomial from the full Hessian, take
a Schur complement along an active direction on which \(\lambda\)
is nonzero, and divide the remaining matrix by \(s\). The
constant term is \(D^2U|_{\ker\lambda}\). Its next coefficient
on \({\cal W}\) is \(D^2V|_{{\cal W}}\). Indeed the first-order
mixed entries with the eliminated direction vanish on this space,
by \(D_wU=D^2U(w,-)=0\). Hold \({\cal W}\) fixed and set \(R=sh\)
by \(q=(sh-pI)/J'\), **after** logarithmic differentiation.
Eliminating a nonsingular complementary minor now gives,
after division by \(s^6\), order \(m-2\) in \(s\) with coefficient
proportional over the residual function field to
\[
       \det_{\mathcal W}(hD^2T+D^2V|_{R=0}).
\]
The full degree of this pencil follows also from its leading
coefficient below.

The grade-two character \(V\) is the symmetric square of the
grade-one root layer plus the grade-two roots, minus a Cartan
square for each active label one. To check the last assertion,
follow a reduced expression on \(\lambda+\rho\) in order of
action. Each step adds a positive integer at its own simple
position. The first active step has cost at least \(d_i+1\).
To cost two, it requires \(d_i=1\) and all preceding inactive
steps must avoid its neighbors. They commute past it. No other
active step can occur. Grouping the numerator by the inactive
Weyl group leaves just this active simple reflection with sign
minus and twice the attached highest weights. This proves both
layers by cancellation of the inactive denominator.

The [second certificate](tools/check_e7_all_vertex_pencil.py)
uses the positive-root norm equation within the highest-root box.
In all fourteen shared cases the grade-two roots using both
parents contribute \(pqIJ'E_2\). No root of grade two uses
a parent twice. All other grade-two roots contribute a polynomial
affine in \(T\) with coefficients independent of \(u\).
In uncentered letters the check separates the multiple of the
normalized \(T\) homogeneous of parent degree one, and the
constant term of parent degree zero. Centering therefore gives
exactly this assertion on the product-one torus.

At \(R=0\), put \(B=pI=-qJ'\), \(\delta_a=[d_a=1]\),
\(\sigma_I=e_2(I)/I^2\), and likewise for \(J'\), where \(e_2\)
uses the defining letters of the satellite and is zero for the
constant 1. Modulo polynomials in \(T\) with spectator coefficients,
\[
 V|_{R=0}\equiv c E_2,\qquad
 c=B^2\big(-3+\delta_i+\delta_j+
         (2-\delta_i)\sigma_I+(2-\delta_j)\sigma_{J'}\big).
\]
Indeed the symmetric square is \((U^2+U(t^2))/2\),
\(I(t^2)=I^2-2e_2(I)\), and the Cartan squares on the
defining chains are \(I^2-e_2(I)\) and \(T^2-E_2\).
Even with an A2 satellite the normalized second elementary
polynomial tends to zero in a dominant limit. The constant
\(-3+\delta_i+\delta_j\) is nonzero. Thus \(c\) is generically
nonzero and independent of the common chain.

On \({\cal W}\) a polynomial in \(T\) contributes only a multiple
of \(D^2T=\operatorname{diag}(u_k)\). The Hessian of \(E_2\)
restricts to the diagonal matrix with entries \(Tu_k-2u_k^2\).
By an affine change of \(h\) with slope a nonzero spectator
and translation Laurent in \(u\), the determinant is proportional
to
\[
 L(H)=\sum_{i<j}(u_i-u_j)^2\prod_{k\ne i,j}u_k(H+u_k).
\]
The complementary minors of \(1,u\) give this formula by
Cauchy–Binet. The verifier also checks it using an explicit
matrix basis of the kernel.

### A cubic over the larger chain

The polynomial \(L\) is irreducible over \(\mathbb C(u)\)
on the product-one torus and retains this property with independent
spectators. Its monic normalization has a pole off \(T=0\).
For the proof use the one-parameter tuple
\[
             (z,1,2,\ldots,m-2,1/((m-2)!\,z)).
\]
For \(m=3\) the pencil is linear. For \(m=4,5\) its value at
\(z=4\) reduces modulo 17, respectively, to
\(3H^2+8H+10\) and \(5H^3+6H^2+7H+10\).
Both keep their degree and have no root. Hence the slice is
irreducible over \(\mathbb Q(z)\). At \(z=1\) the root \(-1\)
is simple in both cases, giving a smooth rational point of the
primitive equation. Its absolute components are conjugate by
rational irreducibility, and only one can contain a smooth
rational point. All conjugates would contain it, proving
irreducibility over \(\mathbb C(z)\). As the degree in \(H\)
is preserved, any factorization before restriction would survive
by Gauss's lemma on the Laurent ring.

Here are denominators up to scalar of the ratio of the penultimate
coefficient (degree \(m-3\)) to the leading coefficient on
those slices.

| \(m\) | Denominator |
|---:|---|
| 3 | \(z^2+4z+1\) |
| 4 | \(8z^4+30z^3-38z^2+15z+2\) |
| 5 | \(216z^4+1362z^3-432z^2+227z+6\) |

They are coprime to \(z\) and the numerator of \(T\). Thus the
coefficient ratio on the original torus cannot be Laurent after
inverting just \(T\). The affine change of pencil variable retains
this obstruction.

Suppose the complementary product to \(K\) received \(e>0\)
copies of \(R\) in its initial. Remove the initial \(s\)-orders
from this product and \(K\) separately. After the substitution
for \(q\), coefficients are Laurent in \(u\) over the spectator
field since \(q\) has nonzero constant there. For either factor
its new order in \(s\) is at most the multiplicity of \(R\)
in its initial, by the top power of \(h\) at that multiplicity.
The two orders add to \(m-2\) by the pencil. Both upper bounds
are attained. Hence the complementary product gives a factor of
degree \(e\) of this pencil with leading coefficient a unit after
inverting \(T\). In fact the only possible other initial factors
are those of \(A_S\), which in the shared rows are powers of the
chain character, or 1. By irreducibility this factor would yield
the entire monic pencil with coefficients regular there. The
pole proves the contradiction.

## 5. Weyl propagation, residual labels and the fold

The inactive Weyl group preserves \(K\) up to units since it
fixes the active grading and the unique six-dimensional initial
prime. At every strictly positive cost, each factor other than
\(K\) has a monomial initial. Indeed its active face consists of
angular factors and a monomial. Each angular factor has a unique
minimum at positive costs, and every positive-cost face is a
subface of the active face by the [Newton lemma](WALL_DET_NEWTON.md).
This inclusion passes to summands since exposed faces add.
The full complementary product can therefore be translated
to an ordinary polynomial in the lowering letters of constant
term one after scaling. Indeed the unique minimizing monomial
is the same throughout the connected positive chamber, so all
other exponents differ from it by nonnegative coordinates.
The normalization has rational coefficients. Automorphisms of
\(\mathbb C\) over \(\mathbb Q\) fix the initial prime \(K_0\)
up to units and therefore also fix its unique recipient \(K\)
and the normalized complementary product.

For an active \(i\) give \(i\) cost zero with all other costs
generic positive. Shortest inclusive paths from \(S\) are unique
and form a forest rooted at the active nodes. There are two
terminal vertices \(p,q\) distinct from \(i\). For at least three
active nodes take leaves at two other roots. With two active nodes,
an inactive neighbor of \(i\) is forced to be its child. The only
two-node cases with all neighbors of \(i\) active are 13 at 1,
24 at 2 and 67 at 7. In the remaining tree the pairs \(2,7\),
\(1,7\) and \(1,2\), respectively, are terminal. Raise the costs
of \(p,q\) to make them tied for farthest and no other vertex
as far. This keeps the chosen forest since raising a terminal
cost raises every path to that terminal by the same amount and
cannot improve any other path through it. Now move slightly
inside the positive chamber by raising the cost at \(i\) and
compensating at any of \(p,q\) in its tree.

Project the original wall face of \(J\) along \(\alpha_i\).
It has precisely the projected segment of the perturbed face.
Indeed the only nearby generic positive-side minima come from
omitting one of \(p,q\) by the shortest-path formula. Their
difference projects nontrivially by the terminal coordinates.
The negative-side minima are their reflections, with the same
projections. Every wall vertex can be exposed by such a small
generic perturbation. For each summand the perturbed projected
face is contained in the original projected face. Since their
Minkowski sums agree each inclusion is equality. Consequently
only \(K\) has positive projected dimension on the wall. Reflection
in this wall preserves that property and hence fixes \(K\) up
to a Laurent unit.

Translate the complementary hull by the negative barycenter of
its vertices. It is Weyl invariant. In each open chamber it has
one maximizing vertex by the monomial assertion, hence it is
an orbit hull. Its dominant vertex is integral in Dynkin labels
because its differences with adjacent reflected vertices lie
in \(Q\). The translated polynomial is invariant too. The
reflection scalar is one on evaluating at the identity, since
the original determinant is nonzero there by positive second
moments. On the active face the dominant vertex has inactive
labels equal to the highest weights of its remaining angular
characters counted with multiplicities. This proves the bounds.
The edges in inactive directions are obtained by retaining
only their one-letter terms, giving powers of \(1+x_i\).

For clarity the ordinary fold test of
[the E6 argument, §4](E6_ALL_VERTEX.md) applies in this rank
without a bound on the labels. Use the strictly positive tied
cost above, made integral. Write \(\beta_j\) for its path ending
at \(j\), \(l_j\) for its cost and \(L=\max l_j\).
Set \(X_j=t^{-\beta_j}=s^{l_j}Y_j\) and
\(\lambda=\sum a'_j\beta_j\). Both terminal coefficients
\(a'_p,a'_q\) are positive because they are the original simple
coefficients. With \(g=D\log\Phi\), \(H=D^2\log\Phi\) in
logarithmic \(X\)-coordinates, the first allowed path deficits give
\[
 g=-a'+O(s),\qquad H=\operatorname{diag}(s^{l_j})
                  (\operatorname{diag}(Y_j)+O(s)).
\]
For fixed unit \(Y_j\) and small nonzero \(s\) the critical equation
is
\[
 s^L(1+g^tH^{-1}g)=(a'_p)^2/Y_p+(a'_q)^2/Y_q+O(s)=0.
\]
With \(Y_p=1\) lift \(Y_q=-(a'_q/a'_p)^2\) by the implicit
function theorem. Only \(K\) can vanish there. The kernel vector
\(s^LH^{-1}g\) has limiting entries \(-a'_j/Y_j\) at the two
terminals and zero elsewhere. The terminal entries have opposite
signs in the limit. Differentiation of the equation along this
kernel is therefore nonzero. Corank one and transversality give
a fold. The normal to its image is represented by \(H^{-1}g\)
by symmetry of the Hessian. It pairs with the radial target
\(D\Phi\) to give \(-\Phi\ne0\), proving nonconicality.

## Reproduction and scope

From the borel directory run

~~~sh
sage -python tools/check_e7_all_vertex.py
sage -python tools/check_e7_all_vertex_pencil.py
~~~

The finite calculations check the root layers, divisibilities,
exposed polynomial equalities, integral summands and pencil
witnesses. Label uniformity, propagation and the passage to the
full local critical equation are mathematical arguments above.
A meridian at a general critical value could involve other
critical inverses. The assertion about this prime alone makes no
uniqueness claim for that meridian.
