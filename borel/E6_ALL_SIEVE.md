# The E6 mixed-support width test on connected faces of rank at most four

## The implication

Use the complex simply connected group of type E6 and a highest weight
\(\lambda\) with ordinary Dynkin labels \(d_i\). Take its active set
\(S\) among the 45 nonsimple supports with at least two active nodes
of the [vertex theorem](E6_ALL_VERTEX.md). Use its conclusions about
the distinguished prime \(K\), and let \(A\) be the complementary
product in the logarithmic determinant \(J=\det D^2\chi_\lambda\).
Strip the vertex monomial and normalize \(A\) to constant one in the
simple lowering letters \(x_i=t^{-\alpha_i}\). This is a rational
polynomial since the simple initial prime specifying \(K\) is unique
and defined over the rationals. After translation, its hull is the
Weyl orbit hull of a dominant weight with integral labels \(\ell_i\).
Inactive labels are bounded by the angular powers in that theorem,
and the corresponding simple edges are \((1+x_i)^{\ell_i}\).

**Active-edge hypothesis.** At an active node \(i\) allow \(-1\)
and the following nonreal roots of \(1+x+\cdots+x^{d_i}\)
as the only edge zeros of \(A\).

* Order three is allowed everywhere.
* Orders four and six are allowed when \(i\) has both an active
  and an inactive neighbor.

The hypothesis is deliberately weaker than a restriction to
\(-1\) alone. Its proof is separate. This calculation allows all
these orders simultaneously at all permitted places.

**Conclusion.** For \(P=\operatorname{conv}(W\lambda)\) there is
a fundamental end coweight \(u\) such that
\[
                     w_u(\mathcal N(K))\ \ge\ 5w_u(P).
\]
Indeed at each end the complementary connected diagram sees an active
node. Thus the face of \(P\) there spans affinely five dimensions
in an affine hyperplane missing zero. Six independent weights from
it contribute to the determinant by Cauchy–Binet, with positive
coefficients. The opposite face works as well. Consequently
\(w_u(\mathcal N(J))=6w_u(P)\). By addition of widths it suffices
to rule out the two strict inequalities
\[
                       r\cdot(\ell-d)>0
                \qquad\text{for both rows }r,                  \tag{1}
\]
where \(r\) is the sum of rows 1 and 6, or row 2, of three times
the inverse Cartan matrix. Indeed opposition swaps 1 with 6 and
fixes 2. The conclusion is the width required by
[the packet argument](E6_ALL_BRANCH.md).

This is a project deduction using the Weyl character formula, the
[Newton proof](WALL_DET_NEWTON.md), the
[earlier simple-vertex sieve](WALL_FACE_SIEVE.md), and an exact
finite calculation. The new test permits arbitrary attachments to a
retained connected subdiagram. It also tracks the degree and linear
coefficient of an edge separately, so permits multiple nonreal orders.
It is a necessary-divisibility argument over characteristic zero.

## 1. Face extraction with several attachments

Let \(T\) be any connected proper subdiagram meeting \(S\), with
\(s=|T|\). Keep its variables and assign pairwise distinct powers
of two as costs to the omitted positions. For each omitted \(j\)
choose a minimum cost path from an active node to \(j\), counting
the cost at both ends. Discard the part inside \(T\). The resulting
omitted path \(p_j\) is unique. Indeed a path entering \(T\) can
start there for free and every outside component has one attachment
to \(T\). Among different sets of omitted positions the costs are
distinct. If a route from \(T\) first meets an omitted active node,
discard the preceding part, which cannot improve it. Ties at that
first step give the same omitted path, taken to start at the
omitted active node. The paths form a forest, with each initial
segment the chosen path to its own endpoint. Let \(j_0\) be the
unique most expensive endpoint.

Write \(f\) for the normalized irreducible character of the retained
diagram with labels \(d|_T\), \(L_i\) for its normalized fundamental
character at \(i\), \(f_i^+\) for the one with label \(i\) raised by
one. For \(j\ne j_0\) outside \(T\) put \(b\) equal to the first
position of \(p_j\). The coefficient of the omitted monomial with
ones on \(p_j\) and zeros elsewhere in the normalized full character
is
\[
 M_j=
 \begin{cases}
 f,& b\ {\rm active,\ not\ adjacent\ to}\ T,\\
 f L_i,& b\ {\rm active,\ adjacent\ to}\ i\in T,\\
 f L_i-f_i^+,& b\ {\rm inactive,\ adjacent\ to}\ i\in T .
 \end{cases}                                                  \tag{2}
\]
Indeed after the first node, each further position is inactive
and has no neighbor in \(T\), since reaching such a neighbor
from \(T\) instead would cost less. A simple reflection at the
last node removes it from the path, preserving the multiplicity
and all retained deficits. At the first node use the first
coefficient in the Weyl formula after cancellation of the
retained denominator. The roots using \(b\) once and no other
omitted node give the attachment representation \(L_i\) or
the trivial one. They span the cyclic module generated from
the corresponding negative simple root vector by the retained
negative simple root operators, by root-space brackets and Jacobi.
The shifted reflection in \(b\) contributes exactly for an
inactive \(b\), giving the negative raised character. This is
the [continuation calculation](WALL_FACE_SIEVE.md) before
dividing out its path monomial.

Write \(A_T\) for \(A\) with omitted variables set to zero.
We have the Laurent divisibility over \(\mathbb Q\)
\[
 A_T\ \mid\ G\,\prod_{j\notin T,\ j\ne j_0}M_j,\qquad
 G=\det\begin{pmatrix}f&(Df)^t\\ Df&D^2f\end{pmatrix}          \tag{3}
\]
for **each** of the cost orders. Here derivatives are in the
retained letters.

To check this, take the path sums as a unimodular basis of the
omitted lattice. An omitted coordinate of a deficit in this
basis is its ordinary coefficient at the endpoint minus the
coefficients at the children. If nonzero, the ordinary support
contains the endpoint or a child. Each connected part of the
support of a weight deficit meets an active node. Thus the cost
is at least the minimum path cost there, with equality only for
the prescribed omitted path, with each coefficient one. The
child costs are strictly larger. A nonzero tuple in the
Cauchy–Binet expansion needs at least \(5-s\) distinct omitted
deficit positions, since modulo \(T\) there is only one more
vector available, the highest weight. The minimum is attained
using one weight from each selected path except the farthest,
plus \(s+1\) weights of the retained face. Their omitted path
coordinates give unit columns in differences. The highest
weight has nonzero coordinate at \(j_0\) because that vertex
is terminal and its simple coefficient is positive. The remaining
minor is the affine determinant of the retained weights.
Squaring and summing therefore gives exactly (3), times a common
monomial and a nonzero constant. All terms (2) occur, by lowering
once along a path from an active node. The retained weights affinely
span by connectedness and nontriviality, so \(G\ne0\). The lowest
cost part of \(A\) is \(A_T\), proving the divisibility.

## 2. The active bounds and finiteness

Take \(T=\{i\}\) for an active \(i\). Here \(f=S_d=1+x+\cdots+x^d\)
with \(d=d_i\), and the three cases of (2) are \(S_d\),
\(S_d(1+x)\), and \(xS_{d-1}\), respectively. The edge curvature
\(G=S_dD^2 S_d-(DS_d)^2\) has no zeros at \(-1\) or the permitted
nonreal roots, by the [geometric-string identity](WALL_DET_END_RAYS.md).
Equivalently on the unit circle the curvature equation away from
one requires \(|S_d|=d+1\), impossible. Thus the multiplicity
cap at \(-1\) is the minimum over cost orders of the sum over the
four selected paths of the following bounds in the order of (2),
with \(b=d\bmod2\),
\[
                        b,\quad b+1,\quad 1-b .
\]
For each permitted nonreal order dividing \(d+1\), use the minimum
over cost orders of the number of selected paths of the first two
kinds. Use zero for other orders. All string zeros are simple.

Call the pair of degree and linear coefficient of an edge its
signature, with constant term normalized to one. Signatures add
under products. Take all sums allowed by these multiplicity caps,
independently even when the minima come from different cost
orders. For the possible cyclotomic factors with orders \(2,3,4,6\)
the contributions are respectively
\[
                       (1,1),\ (2,1),\ (2,0),\ (2,-1).
\]
Rationality is used for keeping conjugate roots together. At
inactive nodes use the pairs \((h,h)\) for \(h\) from zero up
to the angular bound.

For each node take the maximum \(s_i\) of \(\ell_i-d_i\) under
these tests. At an active node it suffices to try \(1\le d_i\le12\),
since the signature sets depend only on \(d_i\bmod12\).
The individual costs \(k_i=s_i+d_i-\ell_i\) are nonnegative.
To violate the width test we need, for both rows of (1),
\[
                       \sum_i r_i k_i\le r\cdot s-1.             \tag{4}
\]
All entries of both rows are positive. In particular at any active
node \(k_i\ge d_i-12\) by reduction modulo 12. Thus (4) supplies
a finite upper bound even if all labels are allowed to grow
independently.

## 3. Testing the signature vectors on faces

Intersect \(A_T\) successively by rational gcd with each factor
in (3), dividing out the part assigned. Split each \(fL_i\)
into its two factors. At each step both gcd inputs are invariant
under the retained Weyl group up to a monomial and scalar.
For \(G\) use the change of affine weight coordinates, and
for \(fL_i-f_i^+\) the two common highest weights. The same
holds for the gcd. All factors are nonzero at the identity,
since the retained affine determinant is positive and the layer
coefficients have positive sums. Hence the scalar is one. The
gcd hull is a Minkowski summand of the orbit hull of \(A_T\).
Every open Weyl chamber therefore exposes a single point and,
after centering, these points form one orbit. Its labels are
integral by subtracting adjacent reflected vertices in the root
lattice. The degree and linear coefficient of each edge use the
same signature set as above, since the edge divides the original
one. This applies to partial products of gcds too. In particular
for a fundamental factor \(L_i\) only the trivial signature
or that of \(L_i\) itself is possible. Its remaining factor
in \(L_i\) also has nonnegative integral labels, and their sum
is one unit at \(i\).

All gcd parts with vertex constant normalized to one can be
taken integral. Here is a check even when the supplying factor
only has a constant after a monomial shift. For a generic strictly
positive cost on \(T\) the minimum term of each supplying factor
has coefficient one. This is immediate for a normalized character.
For \(G\), use the unique shortest paths **inside** the retained
diagram, starting at the retained active nodes. In the affine
determinant one needs the highest term and all \(s\) minimal
path terms. Each has multiplicity one and the path basis is
unimodular. For an inactive first layer \(fL_i-f_i^+\), the
first term likewise uses the shortest path from a retained active
node to the first omitted position. It has multiplicity one
by the unique order of simple lowerings. Thus Gauss's lemma
allows integer primitive divisors with minimum coefficient one.
The gcd part coming from \(A_T\) has the same vertex for every
strictly positive cost, so its translation to constant one
is such a divisor.

Let \(v\) be the vector of edge degrees of one such divisor and
\(l\) its linear coefficients. Write \(C_T\) for the retained
Cartan matrix and star for its opposition. On substituting
\(x_i=c_i t\) in a prime field with nonzero constants \(c_i\),
the degree, leading coefficient and linear coefficient are
necessarily
\[
 e=C_T^{-1}(v+v^*),\qquad
                  \sum_i e_i,\quad \prod_i c_i^{e_i},
                           \quad \sum_i c_i l_i .                \tag{5}
\]
Indeed the opposite vertex is the unique last term, with
coefficient one. The resulting univariate polynomial still
divides the specialization of the supplying factor after
dropping any monomial at zero. In particular a nonzero
specialization suffices, with no requirement that it preserve
all degrees or be squarefree in the supplying factor.

Factor each specialized polynomial over the prime field. Form
all possible triples by taking subsets with multiplicity of the
irreducible factors, each normalized to constant one. Degrees
and linear terms add, and leading coefficients multiply. Keep
only signature vectors with triples (5) in these sets at every
test used. Add possible vectors for all factors in the product
(3), retaining the signature bounds on partial sums. Intersect
the results for all cost orders. A missing vector proves that a
proposed \(A_T\) cannot divide (3). Finding a vector need not
prove anything about a characteristic-zero factor.

## 4. Reproduction and checks

Run the [sieve](tools/check_e6_all_sieve.py) from this directory.

~~~sh
sage -python tools/check_e6_all_sieve.py
sage -python tools/check_e6_all_sieve.py --alternate
~~~

Both commands test all 27 representatives up to opposition.
A list of support strings may be appended for a partial replay.
The first uses primes 1009 and 1013, with the first \(s\) entries
of \((2,3,7,11)\) and \((5,17,37,71)\), respectively. The alternate
uses 1019 and 1031 with \((11,23,53,79)\) and \((19,29,43,131)\).
A chain starts at its lower-numbered end. D4 uses order \(2,4,3,5\).

The [shared alternant routine](tools/check_wall_end_finish.py)
computes the normalized Weyl numerator and its logarithmic
derivatives up to order two before specializing. Exact polynomial
division by the corresponding denominator jets gives the matrix
in (3). All specialized determinants are taken in the polynomial
ring over the prime field. The integer arrays used for alternant
exponents and coefficients have ample range. The sieve asserts
\(d_i\le100\) at each call. In rank at most four, even after
raising a label and shifting by \(\rho\), every simple-coordinate
deficit is below \(2000\) by the inverse Cartan matrices. The
coefficients reduced between products are below \(1100\), so
multiplying by two deficits and summing over at most 192 Weyl
elements stays within signed 64-bit arithmetic.

The search assigns nodes recursively, in the order printed for
each support. Each choice of a label and signature must satisfy
the remaining budgets in (4). As soon as a retained connected
subdiagram of ranks two to four has been assigned and meets
the active set, the corresponding tests of §3 can be applied.
The implementation skips a test in the permissive direction
when a count would be large (more than 20,000 triples, 200,000
candidate vectors, or 50,000 pairs in a product). Such a skip
cannot reject a valid assignment. The numbers of surviving
prefixes are the same in the two runs.

| Assigned positions | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Total over representatives | 23 | 24 | 300 | 1192 | 1668 | 257 | 0 |

The empty prefix is omitted for four representatives where
even the separate node bounds leave no possible completion.
No full assignment survives. This proves the stated implication.
The second run changes the modular evidence but shares the code
and the underlying divisibility argument. Neither run attempts
to compute monodromy by a finite-field sample or to prove that
the entire determinant is irreducible.
