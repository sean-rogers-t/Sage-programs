# E6 first layers and the distinguished prime at every mixed vertex

## Result and scope

Use the simply connected complex group of type E6, in Bourbaki
numbering with junction 4 and ends 1, 2, 6. Write \(Q,P\) for the
root and weight lattices, and \(M=Q+\mathbb Z\lambda\). Let
\(\lambda=\sum_i d_i\omega_i\ne0\) be integral dominant, with
active set \(S=\{i:d_i>0\}\). Write \(\Phi=\chi_\lambda\),
\(J=\det D^2\Phi\), using logarithmic derivatives. By the
[trace construction](https://arxiv.org/abs/math/0109066) and
[weight formula](https://arxiv.org/abs/1701.01538), this is the
torus critical determinant of the irreducible Springer–Cayley
map up to a constant factor. We use ordinary highest weight theory,
the Weyl character formula and the project
[Newton lemma](WALL_DET_NEWTON.md).

There are six single nodes, twelve supports with a simple vertex
(including full support) and **45 other supports**. Simple vertex
means the inactive components are chains attached singly at an end
to distinct active nodes. Call the 45 others *mixed* here. For the
first two groups see the [end rays](WALL_DET_END_RAYS.md),
[internal rays](WALL_DET_INTERNAL_RAYS.md) and
[simple vertices](WALL_FACE_SIEVE.md). The following project
deduction treats all 45 mixed supports without a label cutoff.

**Theorem.** In the lowering letters \(x_i=t^{-\alpha_i}\), strip
\(t^{6\lambda}\) from \(J\). The initial for total active degree
has one simple geometrically irreducible factor \(K_0\) after
removing exactly the listed powers below, up to Laurent units.
It stays irreducible on the weight torus. The unique Laurent prime
\(K\) of the full determinant receiving \(K_0\) in this initial is
simple, Weyl stable up to units, and receives *all* copies of the
listed shared sums. Its general point is an ordinary fold onto
a nonconical divisor. The assertion applies on \(M\) as well.

Consequently the product of all remaining factors, with
multiplicities, has a Weyl orbit hull after translation. Its
dominant vertex has integral labels. The only possible nonzero
inactive labels are bounded by the listed angular powers at their
first nodes. This is a reduction for both the width test and the
study of ramification. It neither excludes the remaining angular
or active labels nor counts all folds over a general branch value.

Here and throughout take the other diagram orientation by exchanging
\(1,6\) and \(3,5\) simultaneously. For a chain \(b_1\cdots b_k\)
the symbol \(P_{b_1\cdots b_k}\) means
\(1+x_{b_1}+\cdots+x_{b_1}\cdots x_{b_k}\), the defining
character times a monomial. The first column lists all 27 mixed
supports modulo symmetry.

| Support | Angular powers | Shared sums |
|---|---|---|
| 12, 13, 15, 16 | 1 | 1 |
| 14 | \(P_2 P_3^3\) | 1 |
| 23 | \(P_{456}\) | \((x_2+x_3P_1)^2\) |
| 24 | \(P_{31} P_{56}\) | 1 |
| 34 | \(P_2\) | 1 |
| 35 | \(P_{42}^2\) | \(x_3P_1+x_5P_6\) |
| 123 | 1 | \((x_2+x_3)^2\) |
| 124 | \(P_3^2\) | 1 |
| 125 | \(P_{43}\) | 1 |
| 126, 136 | 1 | 1 |
| 134 | \(P_2\) | 1 |
| 135 | \(P_{42}\) | \(x_3+x_5P_6\) |
| 145 | \(P_3\) | 1 |
| 146 | \(P_3 P_5\) | 1 |
| 235 | \(P_4^3\) | 1 |
| 1235 | \(P_4^2\) | 1 |
| 1236, 1245, 1246 | 1 | 1 |
| 1346 | \(P_5\) | 1 |
| 1356 | 1 | \(x_3+x_5\) |
| 12346 | 1 | 1 |
| 12356 | \(P_4\) | 1 |

## 1. The main initial by edge equations

For a positive root \(\gamma\), let \(|\gamma|_S\) be its
coefficient sum on active positions. Scale their letters by \(s\)
after stripping the highest weight monomial. Then
\[
 t^{-\lambda}\Phi=1+sU+s^2V+\cdots,\qquad
 U=\sum_{|\gamma|_S=1}x^\gamma .
\]
Indeed the shifted Weyl numerator, grouped by cosets for the
inactive Levi, has its first nonidentity corrections in cost at
least two. After cancellation on the inactive Levi the denominator
gives the displayed root sum. In particular all multiplicities
there are one. The same numerator argument through degree two
is recalled below.

The leading determinant, at cost five, is proportional to
\[
 F=\det\left(D^2U|_{\ker\lambda}\right)
 \ \sim\ \sum_{\{\gamma_1,\ldots,\gamma_5\}}
       \det[\gamma_1,\ldots,\gamma_5,\lambda]^2
                       x^{\gamma_1+\cdots+\gamma_5}.
\]
The sum takes five-element subsets of the first layer. The highest
column supplies one independent direction. All other columns can
be taken modulo it. This is also the bordered Cauchy–Binet formula
of the Newton lemma. Use coordinates in the simple basis in the
sum and multiply the last column by 3, so that it is
\(3C^{-1}d\) for the Cartan matrix \(C\). The resulting polynomial
is a quadratic form in the ordinary labels.

For **fixed support**, the Newton polytope of \(F\) is independent
of the positive values of the labels. To see this, take any cost
on all letters, make its inactive part dominant by the inactive
Weyl group and add a large multiple of the active cost. The
inactive reflections act linearly on deficits and preserve \(F\)
because they fix \(\lambda\) and permute its first layer. The new
cost is dominant. Starting it sufficiently close, after rescaling,
to the active cost gives an exposed face of the first layer. The
minimum deficit of the full determinant at every dominant cost
equals the sum of inclusive distances from the active set minus
the largest distance, by the Newton lemma. This formula is
independent of label values. Subtract the added multiple of five
to conclude. This argument compares any two choices by using a
sufficiently large multiple for both.

The [exact calculation](tools/check_e6_all_vertex.py) expands the
fivefold wedges in the sum, and checks divisibility of **each**
quadratic coefficient over \(\mathbb Q\) by the product in the
last two columns of the table. Those listed factors are irreducible
in the root Laurent ring by primitivity and linearity in one letter.
They are pairwise nonassociate in each row. Let \(F_*\) be the
quotient. Its polytope is also independent of labels, by Minkowski
addition. We thus calculate its polytope with every active label
one. No irreducibility inference is made from specializing those
labels.

### The edge test

For a lattice polytope \(B\) and any Minkowski summand \(A\), each
vertex \(v\) of \(B\) gives a unique vertex \(u_v\) of \(A\), by
exposing with a generic covector within its normal cone. All vertices
of \(A\) occur. On every edge \(v w\) of \(B\),
\[
             u_w-u_v=f_{vw}(w-v),\qquad 0\le f_{vw}\le1.
\]
These follow by adding exposed faces. For integral \(A\) each
\(f_{vw}\) is a multiple of the reciprocal of the edge lattice
length. We use \(B=\mathcal N(F_*)\) on \(Q\).

1. Compute the exact hull and edges. On any three-cycle the
   fractions agree since its vertices are noncollinear. Combine
   these equalities and choose a spanning tree of the edge graph.
   Write the \(u_v\)'s along this tree up to translation and impose
   all other edge equations. This computes the linear space of
   fractions by rational arithmetic.
2. Choose an edge primitive even on \(P\), tested by gcd one of
   the entries of \(C(w-v)\). It exists in every row. Exactly one
   prime over \(\mathbb C[Q]\) receives this edge, with multiplicity
   one. Its complementary product must have fraction zero there.
   That product is rational up to units. Indeed automorphisms of
   \(\mathbb C\) over \(\mathbb Q\) preserve the distinguished
   prime up to units by uniqueness, since the coefficients at
   integral labels are rational. Normalizing at a vertex then
   gives a rational polynomial.
3. Fix this zero and choose enough other edge fractions as free
   coordinates to parametrize the linear solution space. Run their
   finite grids as above and keep only vectors satisfying every
   interval and integrality bound. In the combined three-cycle
   groups use the gcd of the edge lengths. This gives necessary
   conditions and needs no converse concerning polytopality.

For 22 rows the linear space has dimension one before fixing the
edge, and no nonzero possibility remains. Five rows have dimension
two. The remaining proposed hulls in these rows are ruled out by
one exposed polynomial apiece. In the following table, maximize
the indicated coordinate of the deficit vector \(z\), or the
specified linear functional. Widths in letter coordinates are
given as six digits. The last column gives the individual widths
of the nonmonomial rational irreducible factors of the exposed
polynomial, including multiplicities.

| Support | Functional | Candidate exposed widths | Rational factor widths |
|---|---|---|---|
| 12 | \(z_2\) | 001111 or 002222 | 003443 |
| 13 | \(z_3\) | 010111 | 030443 |
| 15 | \(z_5\) | 011101 | 022200, 011200, three 000001 |
| 16 | \(z_1\) | 011220 | 032430 |
| 136 | \(2z_3+z_1\) | 010110 | 020220 |

The calculation checks that all nonzero exposed quadratic rows
are proportional over \(\mathbb Q\). The exposed polynomial
therefore has fixed factorization up to scalar, since it never
vanishes identically by the hull argument. A complementary factor
would give a sum, with the available multiplicities, of the
widths in the last column. None does. This proves geometric
irreducibility of \(F_*\) on \(Q\). Define \(K_0=F_*\) up to
units. Its polytope has dimension five, distinguishing it from
every removed factor.

The pullback of \(K_0\) to the weight torus is reduced, with the
finite isogeny kernel transitive on its primes. Translations do not
change exponent hulls. All these primes would therefore share the
selected edge equally, impossible by primitivity on \(P\) unless
there is just one. The unique prime \(K\) of the full determinant
receiving \(K_0\) is simple by multiplicativity of initials.
The same pullback argument applies to \(K\), since every pullback
prime would have to receive the simple \(K_0\). We can thus work
on the root lattice in the remaining proof and then pull back.

## 2. Joining all copies of a shared sum

A difference from the simple-vertex argument is that a shared
sum may have a nonmonomial initial **inside** the dominant chamber.
It must not be discarded. We prove that no factor other than \(K\)
can receive even one copy.

For each of the five relevant supports use the following data.
In this section take a finite monomial cover which centers active
letters perpendicular to the inactive roots. This is obtained by
sending each deficit to its active coefficients and the labels
of its negative on inactive simple coroots. It is injective by
invertibility of the inactive Cartan matrix. Use \(p,q\) for the
centered letters of \(i,j\). The shared chain has defining letters
\(u_1,\ldots,u_m\) with product one. Write \(T=\sum u_k\) and
\(E_2=\sum_{k<l}u_ku_l\). The symbols \(I,J'\) mean either one
or the centered defining character on the single indicated
satellite, of the form \(w+w^{-1}\). The determinant itself
continues to be denoted by \(J\).

| Support | \(i,j\) | Shared chain | Satellite of \(i,j\) | Other active nodes |
|---|---|---|---|---|
| 23 | 2,3 | 456 | none, 1 | none |
| 123 | 2,3 | 456 | none, none | 1 |
| 35 | 3,5 | 42 | 1, 6 | none |
| 135 | 3,5 | 42 | none, 6 | 1 |
| 1356 | 3,5 | 42 | none, none | 1, 6 |

Put \(R=pI+qJ'\), the relevant shared sum up to a common
monomial, and let \(E\) be the sum of the other active letters.
Then \(U=RT+E\). The highest weight has no angular exponent.
Throughout, logarithmic differentiation of the character precedes
any substitution relating \(p,q\).

### The kernel and the second character layer

At a general point of \(R=0\) the restricted matrix
\(D^2U|_{\ker\lambda}\) has kernel exactly
\[
       W=\{w\in\mathbb C^m:\ \sum w_k=\sum u_k w_k=0\}.
\]
Indeed \(W\) lies in the kernel even before restriction, since
\(R=0\) and \(D_wT=0\). Its dimension is \(m-2\) and the determinant
has exactly this order along \(R=0\) by §1. The corank bound follows
by multilinearity. On passing to the full determinant,
eliminate the invertible highest column using an active
direction outside \(\ker\lambda\) and divide the remaining matrix
by \(s\). Its value at \(s=0\) is the restricted \(D^2U\).
On \(W\) the first correction equals \(D^2V|_W\). In fact the
order-one mixed entry with the eliminated direction vanishes on
\(W\) by \(D_wU=0\) and \(D^2U(w,-)=0\). Thus at \(R=sh\),
with the other coordinates fixed, the leading determinant after
removing \(s^5\) has a further factor \(s^{m-2}\). Its coefficient
up to a nonzero scalar in the spectator field is
\[
                   \det_W(h D^2T+D^2V|_{R=0}).
\]
Here \(W\) is held fixed, and differentiation of \(V\) in this
display is only angular. These assertions also follow by a second
Schur complement on an invertible minor complementary to \(W\).

Through degree two the normalized character is obtained from the
denominator by taking the symmetric square of the first root layer
and adding the grade-two roots, then subtracting a Cartan square
at each active label one. To justify the last step, follow a
reduced expression on \(\lambda+\rho\) in order of action. Each
step adds a positive integer to its own simple deficit. The first
active step costs at least \(d_i+1\) at its chosen node. To cost
two, previous inactive steps cannot have used any neighboring
node. They commute past it, and the only contributing nonidentity
coset is represented by this active simple reflection. Its
inactive alternant after division has twice the attachment labels
of the first-layer summand, giving the Cartan square.

The grade-two roots involving \(i,j\) together give \(pqIJ'E_2\).
There are no roots with active coefficients \(2\) at \(i\) or
\(j\) alone. A root using an additional active end pairs it
with its neighbor, giving a term linear in \(T\). These facts
follow by the [root calculation](tools/check_e6_all_vertex_pencil.py).
At \(R=0\), put \(B=pI=-qJ'\), and let \(\delta_l=[d_l=1]\).
Use \(\sigma_i=I^{-2}\) if \(i\) has a satellite, and zero
otherwise, and likewise \(\sigma_j\) with \(J'\). The coefficient
of \(E_2\) in \(V\), modulo polynomials in \(T\) with spectator
coefficients, equals
\[
 c=B^2\big[-3+\delta_i+\delta_j
              +(2-\delta_i)\sigma_i+(2-\delta_j)\sigma_j\big].
\]
Indeed the symmetric square is \((U^2+U(t^2))/2\). The shared
sum in \(U^2\) vanishes, and \(T(t^2)=T^2-2E_2\). An actual
satellite satisfies \(I(t^2)=I^2-2\) and has Cartan square
\(I^2-1\). The chain Cartan square is \(T^2-E_2\). In particular
\(c\) is generically nonzero and independent of \(u\), including
when both ordinary labels are one.

### A pole obstructs every separate factor

On \(W\), \(D^2T\) is the restriction of \(\operatorname{diag}(u_k)\).
Any polynomial in \(T\) contributes an angular Hessian proportional
to this form. The Hessian of \(E_2\) restricts to that of the
diagonal entries \(T u_k-2u_k^2\). Thus after an affine change of
the pencil variable whose slope is a unit over the spectator
field and whose translation is Laurent in \(u\), its polynomial
is proportional to
\[
 L(H)=\sum_{i<j}(u_i-u_j)^2\prod_{k\ne i,j}u_k(H+u_k).
\]
Indeed apply Cauchy–Binet to the diagonal pencil on \(W\).
The maximal minors of the inclusion of \(W\) are proportional,
with signs, to complementary minors of the rows \(1,u\).

This pencil is irreducible over the complex rational function
field in the independent letters on the product-one torus and
spectators. Its monic normalization has a pole even after inverting
all the angular factors. Here are exact one-variable checks.

* For \(m=3\), set \(u=(z,1,1/z)\). The coefficient ratio
  of the constant to the leading term is
  \(2(z^2+z+1)/(z^2+4z+1)\), with a pole off \(T=0\).
* For \(m=4\), use \(u=(z,1,2,1/(2z))\). The coefficients from
  highest to constant, multiplied by \(4z^2\), are
  \[
  \begin{aligned}
     &8z^4+30z^3-38z^2+15z+2,\\
     &2(24z^4+14z^3-33z^2+7z+6),\\
     &48z^4-24z^3-5z^2-12z+12.
  \end{aligned}
  \]
  The first is coprime to the second and to \(2zT\).
  The discriminant has degree eight, nonzero constant and no
  common factor with its derivative. Thus it is nonsquare even
  with algebraically closed constants. This rules out a square
  before specialization since a square root of the original
  Laurent discriminant would be Laurent by integral closedness.

A coefficient regular after inverting \(T\) could not give
these poles on the indicated slices. No other angular factor in
these five rows has to be inverted. The
[pencil check](tools/check_e6_all_vertex_pencil.py) verifies
the diagonal restriction directly and the pole and discriminant
tests over the rationals.

Suppose the complementary product to \(K\) received \(R^e\)
in the first layer, \(e>0\). Remove the initial active power from
each factor. Use \(q=(sh-pI)/J'\), working over the field of
non-chain spectators. Coefficients of the resulting series are
Laurent in the chain letters, since the constant term of \(q\)
is a nonzero spectator unit. Orders in \(s\) of the two factors
are at most their respective \(R\)-multiplicities, by the
coefficient of the top possible power of \(h\) at that order.
Their sum is \(m-2\) by the displayed pencil, so both orders
are exact. The complementary product gives a degree-\(e\)
factor of the pencil with leading coefficient a unit after
inverting \(T\), by §1 and the absence of \(K_0\) in this
product. This contradicts irreducibility and the pole of the
monic normalization. All shared sums are therefore received by
\(K\). No assertion that the first layer itself is reduced was
used.

## 3. Propagation and the residual hull

The inactive Weyl group preserves the distinguished prime up to
units, since it preserves the active grading and the unique
five-dimensional initial prime. Every factor except \(K\) has a
monomial initial at **every** strictly positive cost. In fact, its
active face is, up to monomials, a product of angular characters
from the table, each with a unique minimum there. The
[Newton lemma](WALL_DET_NEWTON.md) makes any positive-cost face
a further face of the active face. This inclusion passes to the
summands by Minkowski addition.

Here is an argument for propagation across any active wall \(i\).
Use zero cost there and strictly positive costs elsewhere. Choose
generic values so all inclusive shortest paths from the active
nodes are unique. These paths form a rooted forest, one tree for
each active node. There are two terminal vertices \(p,q\)
different from \(i\). This holds with three or more active nodes
since each tree has a leaf. With two, if \(i\) has an inactive
neighbor its zero cost forces a child, giving the same assertion.
Otherwise up to symmetry the cases are \(13\) at \(1\) and
\(24\) at \(2\), where the remaining tree has two terminal
vertices. Increase the terminal costs of \(p,q\) until exactly
these two are tied for farthest. This does not alter the forest,
since increasing a terminal cost hurts only paths passing through
it and changes the cost of every path ending there equally.
Perturb slightly into the positive chamber by increasing the
cost at \(i\) and compensating at each of \(p,q\) in its tree.
The shortest paths stay unique and the farthest tie persists.

The wall face of the full determinant projects modulo
\(\mathbb R\alpha_i\) to exactly the segment already attained
by the perturbed face. Indeed only two vertices occur on the
positive side locally, by the shortest path formula, corresponding
to omitting \(p\) or \(q\). Both occur at the perturbed cost
and their difference projects nontrivially, by the terminal
coefficients. On the negative side the vertices are the
reflections of those two by Weyl invariance up to translation
along \(\alpha_i\). Every vertex of the original wall face can
be exposed by a small generic perturbation on one side or the
other. This proves equality of the projected faces.

For every summand the perturbed projected face is contained in
its original projection. Their Minkowski sums agree, hence each
inclusion is equality by adding support functions. Only \(K\)
has a positive-dimensional projection at the perturbed cost,
so also at the wall. Reflection fixes the wall cost and preserves
the projection up to translation. Thus \(s_i K=K\) up to units.

Center the complementary product by translating the barycenter
of its vertices to zero. Its hull is Weyl invariant by the
preceding work, and an orbit hull since the open chambers all
have unique maximizing vertices. The dominant vertex is a weight
since its differences with adjacent reflected vertices are
root-lattice multiples of simple roots. The scalar for every
reflection on the translated polynomial is one by evaluation
at the identity, where the Hessian is nondegenerate by positive
second moments. The inactive labels are exactly the multiplicities
of the corresponding angular characters carried by this product,
since the active face is the orbit hull for the inactive Weyl
group and each such character has one fundamental highest weight.
This gives the asserted bounds.

## 4. A nonconical fold without a size hypothesis

Use a strictly positive integral cost with unique paths and two
tied farthest nodes \(p,q\), clearing denominators in the
construction above. Write \(\beta_j\) for the path sum ending
at \(j\), \(l_j\) for its cost, \(L=\max l_j\), and
\(\lambda=\sum a'_j\beta_j\). Both \(a'_p,a'_q\) are positive
because terminal coefficients are the original simple coefficients
of the highest weight. Set \(X_j=t^{-\beta_j}=s^{l_j}Y_j\) and
use log \(X\) derivatives. Put \(g=D\log\Phi\), \(H=D^2\log\Phi\).
In a neighborhood of any fixed tuple of units,
\[
 g=-a'+O(s),\qquad
 H=\operatorname{diag}(s^{l_j})
           \big(\operatorname{diag}(Y_j)+O(s)\big).
\]
Indeed a deficit using the \(j\)-th path coordinate costs at
least \(l_j\), with equality only for \(\beta_j\) of multiplicity
one, by the Newton lemma. The normalized character has constant
term one, so passing to its logarithm preserves that first
nonconstant derivative.

As in the [F4 argument, §7](F4_MIXED_VERTEX.md), the critical
equation for small nonzero \(s\) is
\[
 s^L(1+g^tH^{-1}g)
          =(a'_p)^2/Y_p+(a'_q)^2/Y_q+O(s)=0.
\]
With \(Y_p=1\), lift the simple solution
\(Y_q=-(a'_q/a'_p)^2\) by the implicit function theorem. Only
\(K\) can vanish here. The kernel vector \(s^L H^{-1}g\)
limits to entries \(-a'_p/Y_p,-a'_q/Y_q\) at the two terminal
nodes and zero elsewhere. The entries are distinct, giving a
nonzero log derivative of the displayed equation in this
direction. The corank is one and the kernel is transverse to the
critical hypersurface. Eliminating the five regular directions
therefore gives an ordinary fold. Its image has dimension five.
At general points the tangent annihilator is the Hessian kernel
by symmetry, and the radial target \(D\Phi\) pairs with
\(H^{-1}g\) to \(-\Phi\ne0\). This gives nonconicality.

## Checks and limits

From this directory run

~~~sh
sage -python tools/check_e6_all_vertex.py
sage -python tools/check_e6_all_vertex_pencil.py
~~~

The first uses the reflection orbit, exact PPL hulls, rational
edge systems and rational polynomial factorization. The second
enumerates roots independently from the norm equation within the
highest-root box and checks the shared-chain calculations. These
are finite characteristic-zero checks of diagram and polynomial
facts. The conclusions for arbitrary labels, the passage from
hulls to primes, the deformation, the Weyl propagation and the
fold test are the arguments above. The next obstruction for a
monodromy proof is how much of the determinant can lie outside
this distinguished prime, together with the separate problem of
the action generated by its ramification.
