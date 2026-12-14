# A sixfold width bound in E7 from faces of rank at most five

## Result

Work over the complex numbers with Bourbaki edges \(13,34,45,56,67,24\).
Put \(\lambda=\sum_i d_i\omega_i\), with \(d_i\) nonnegative integers.
Consider the 103 mixed supports \(S=\{i:d_i>0\}\) of the
[vertex argument](E7_ALL_VERTEX.md). Write \(P=\operatorname{conv}(W\lambda)\),
\(x_i=t^{-\alpha_i}\) and \(J=t^{-7\lambda}\det D^2\chi_\lambda\),
using logarithmic derivatives. In the root Laurent ring write \(J=K A\).
The following implication is a project deduction using Cauchy–Binet,
the Weyl character formula, the [Newton lemma](WALL_DET_NEWTON.md)
and the [E6 connected-face argument](E6_ALL_SIEVE.md).

**Hypotheses on the complement.** The Laurent polynomial \(A\) is
Weyl stable up to units and can be normalized to a rational polynomial
of constant term one. At each active position \(i\), its edge
\(A|_{x_j=0,\ j\ne i}\) has only the following possible zeros.

* The value \(-1\) is permitted everywhere.
* If all neighbors of \(i\) are active, and a neighbor has an
  inactive leaf attached, additionally allow primitive roots of
  order three or four whose order divides \(d_i+1\).

The second allowance concerns eleven pointed supports. In particular
the implication applies when the stronger exclusion of all nonreal
edge zeros is available. No angular factor table is needed here.
The edge restrictions themselves are separate geometric inputs.
See [curvature and shorter strings](E7_ALL_EDGES.md) for part of that
argument.

**Conclusion.** In the direction of at least one of the three end
fundamental coweights \(u\),
\[
                 w_u(\mathcal N(K))\ \ge\ 6w_u(P).
\]
Here \(w\) denotes width and \(\mathcal N\) the Newton polytope.
This is the obstruction needed in the [adjunction argument](WALL_ADJUNCTION.md).
All labels on an allowed support vary independently with no size bound.

Since the complement has constant term one, its hull has a single
exposed vertex for every strictly dominant direction. By Weyl
stability the translated hull is an orbit hull. Indeed affine Weyl
symmetries obtained by adding the translating units act on the hull
and fix its barycenter. After centering there the vertex belongs to
the closed dominant chamber by comparison with its simple reflections.
Its labels \(\ell_i\) are nonnegative integers, since each is the
length of the simple edge in the root lattice, including length zero
when the reflection fixes the vertex. Every end of the diagram leaves
a connected diagram meeting \(S\). Its exposed face of \(P\) therefore
affinely spans a hyperplane missing zero. Seven independent weights
on it give noncancelling terms by Cauchy–Binet. The opposite works
as well. Thus \(w_u(\mathcal N(J))=7 w_u(P)\) at these ends.
Opposition is the identity. By additivity of widths a failure of
the conclusion requires
\[
                        r(\ell-d)>0
\]
for all three rows below, using the indicated positive multiples
of end rows of the inverse Cartan matrix.
\[
 (2,2,3,4,3,2,1),\qquad (4,7,8,12,9,6,3),\qquad (2,3,4,6,5,4,3).
\]

## 1. A single inactive letter

Here is a direct bound not requiring irreducibility calculations on
the initial determinant. Give an inactive node \(b\) cost zero and
all others distinct powers of two in any order. Let \(p_j\) be the
shortest inclusive path to \(j\) from the active set, of cost \(D_j\).
Shortest paths are unique. Distinct paths cannot have the same set
of paid nodes except for the optional last step to \(b\). Indeed
every shortest path contains just one active vertex, the starting
one. The other end is then determined if the set is known.
If \(h\) is the predecessor of \(b\), then \(D_b=D_h\).
This is the only tied pair. Keep orders where this cost is below
the farthest cost at \(j_0\). Such orders exist, since one can
make an active start on a path to \(b\) cheap and a different
active node expensive.

In the path basis of the Newton lemma, an independent seven-tuple
of weights of minimum total lowering cost contains the highest
weight and one entry for each path position except \(j_0\).
To see the equality conditions with the zero letter, note that
a nonzero path-coordinate at \(j\) requires using \(j\) or one
of its children. A path to a child costs strictly more, except
for the child \(b\) of \(h\). Equality therefore fixes the entire
paid part of that entry to \(p_j\) with \(b\) removed. This also
holds for the tied positions. Outside the pair, the possible
coefficients of \(b\) are as follows.

* If the paid path contains no neighbor of \(b\), only zero is
  possible.
* If it contains just one neighbor, both zero and one occur.
* If it contains two neighbors, the path crosses \(b\) and only
  one is possible.

Indeed reflection at \(b\) replaces the coefficient by the number
of paid neighbors minus that coefficient. Negative deficits are
impossible. In the last case coefficient zero would disconnect
the support with a component containing no active vertex. All
the allowed terms have multiplicity one by path lowering and
reflection. In the tied positions both columns of the pair
\((p_h,p_b)\) must be used by independence. These differ by
the simple root at \(b\), so any choices at the other positions
give the same squared determinant. The initial in \(x_b\) is
therefore, up to a monomial and nonzero scalar,
\[
 (1+x_b)^a,\qquad
 a=\#\{j\ne b,h,j_0:\ |p_j\cap N(b)|=1\}
\]
with \(N(b)\) the neighbors. The edge of \(A\) divides every such
initial. The minimum \(a\) bounds \(\ell_b\), and the edge is exactly
\((1+x_b)^{\ell_b}\). In this diagram the minimum is always at most
four. This argument also works in other simply laced trees with
at least two active nodes.

## 2. Connected faces with an active node

Retain any connected proper subdiagram \(T\) of size \(s\) meeting
\(S\), and assign distinct powers of two to its complement, zero
inside. Write \(f\) for the normalized irreducible character on \(T\)
of labels \(d|_T\), \(L_i\) for the normalized fundamental character,
and \(f_i^+\) for the normalized character with label \(i\) increased
by one. Here normalization strips off the highest monomial.
The [face extraction](E6_ALL_SIEVE.md), §1, gives
\[
 A_T \ \bigm|\ G\prod_{j\notin T,\ j\ne j_0}M_j,\qquad
 G=\det\begin{pmatrix}f&(Df)^t\\ Df&D^2f\end{pmatrix}.
\]
The left hand side sets all omitted variables to zero. Take shortest
paths as before, retaining only omitted positions, and omit the most
expensive endpoint \(j_0\). If the first omitted step \(b\) of a path
is active and does not touch \(T\), the corresponding \(M_j\) is \(f\).
If \(b\) is active touching \(i\in T\), it is \(fL_i\). Otherwise it
is \(fL_i-f_i^+\), with \(i\in T\) the node touched by \(b\).

For clarity, the rank count here uses \(s+1\) affinely independent
weights of the retained diagram and \(6-s\) entries with the
cheapest omitted path coordinates. The cost argument works because
the omitted path basis is unitriangular and each connected piece of
a deficit support meets an active node. In the omitted coordinate at
the last endpoint only the common highest column contributes.
Its coefficient is nonzero by positivity of the inverse Cartan
matrix and terminality of that endpoint. Subtract one retained
column from the others and apply Cauchy–Binet to obtain \(G\)
and the specified path layers. Terminal reflections remove the
subsequent steps of each path, preserving the retained letters.
At its first step, the grade-one parabolic Verma character is the
retained character times the attachment module. For an inactive
first step the simple relation subtracts its highest constituent.
This proves the stated divisibility in the Laurent ring, for every
cost order used. All factors are nonzero at the identity.

In particular for \(T=\{i\}\), \(i\) active, these layer factors
are, in the same order, \(S_d,\ S_d(1+x),\ x S_{d-1}\), with
\(d=d_i\), \(S_j=1+\cdots+x^j\). The curvature factor \(G\)
has no nonzero unit-circle root by the
[string identity](WALL_DET_END_RAYS.md). Consequently the bound at
\(-1\) is the minimum over these orders of the sum over the five
chosen paths of \(b,b+1,1-b\), respectively, where \(b=d\bmod 2\).
For each allowed nonreal order the upper bound is the minimum
number of paths of the first two kinds.

Record each edge by its degree and linear coefficient. These pairs
add under multiplication of normalized polynomials. The independent
multiplicity bounds allow the pairs \((1,1),(2,1),(2,0)\) from
orders \(2,3,4\), respectively, keeping conjugates together by
rationality. Define \(m_i\) as the largest possible \(\ell_i-d_i\).
At active nodes it suffices to try \(1\le d_i\le12\) since all
bounds are periodic with period twelve. At inactive nodes take
\(d_i=0\). A failure of the width bound would require, for all
three positive rows,
\[
 \sum_i r_i(m_i+d_i-\ell_i)\le r m-1.
\]
Each summand is nonnegative and at an active position
\(m_i+d_i-\ell_i\ge d_i-12\). This proves the finiteness used
in the searches.

## 3. Exact obstruction by specialization

Apply the [factor test](E6_ALL_SIEVE.md), §3, on all connected
retained diagrams of sizes two through five that meet the support.
They are chains and forks of types D4 and D5. Split each \(fL_i\)
into its two factors. Successive rational gcds assign the required
factor \(A_T\) among the supplying polynomials, without assuming
any are irreducible. These parts inherit Weyl stability up to
units by uniqueness of gcd and the common highest monomial of
\(fL_i\) and \(f_i^+\). Each hull is an orbit hull after centering,
as it is a summand of the orbit hull of \(A_T\). Its edge pairs
must be among those allowed above. This also applies to partial
products. A fundamental character supplies either nothing or
its unique unit label, since its complementary summand again
has nonnegative integral labels.

The parts normalized to constant one are integral by Gauss's lemma.
For a generic strictly positive cost on \(T\) every supplying
polynomial has minimum coefficient one. For the affine determinant
this follows using the highest entry and all internal cheapest paths,
with determinant of absolute value one. For the subtracted component
it follows from the unique cheapest lowering path to the inactive
step. Character factors are immediate. Hence a primitive divisor
has minimum coefficient a unit over the integers.

If a part has degree vector \(v\) and linear coefficients \(l\)
on simple edges, put \(a=C_T^{-1}(v+v^*)\) with star the opposition
in \(T\). On the line \(x_i=c_i t\) over a prime field the degree,
top coefficient and coefficient of \(t\) are necessarily
\[
                 \sum a_i,\qquad c^a,\qquad\sum c_i l_i .
\]
Indeed the opposite exposed vertex is unique and its coefficient
one follows by Weyl symmetry, with scalar one because the part
is nonzero at identity. The specialization cannot lose that term.
After stripping monomials at zero, the univariate supplying factors
must therefore have subproducts with these triples, with every
irreducible normalized to constant one and used at most to its
multiplicity. A zero specialization supplies no test. Intersect
the possibilities across lines and cost orders and require the
sum of part signatures to be the signature of \(A_T\).
These are necessary conditions over characteristic zero.

## 4. Reproduction

Run the [sieve](tools/check_e7_all_sieve.py) from this directory.
It uses the [alternant routines](tools/check_wall_end_finish.py)
to compute the normalized character and its logarithmic derivatives
before evaluating the affine determinant. The two runs use different
prime fields and lines.

~~~sh
sage -python tools/check_e7_all_sieve.py
sage -python tools/check_e7_all_sieve.py --alternate
~~~

The first lines use the needed prefix of \((2,3,7,11,17)\)
and \((5,17,37,71,83)\) over primes 1009 and 1013. The second
uses \((11,23,53,79,109)\) and \((19,29,43,131,31)\) over primes
1019 and 1031. Chains start from the smaller end. The D4 order
is \(2,4,3,5\). The D5 orders are \(1,3,4,2,5\) and \(6,5,4,2,3\).
The two fork tips interchange under opposition in D5. Every
retained label used for an alternant is checked to be at most
100 before raising one position. After adding the Weyl shift,
the simple deficits stay below 5000 by the inverse Cartan matrices
in these types. With at most 1920 summands the modular entries
and their second moments fit comfortably in signed 64-bit arrays.
All divisions of specialized jets are exact.

The program assigns the seven positions in its printed order,
testing the budgets of §2 and each new completed face through
rank four. Rank five is tested on full assignments only.
Large tests are skipped permissively above 20000 triples,
200000 vectors or 50000 pairs, as in the E6 routine. No such skip
can reject a true assignment.

| Assigned positions | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| First lines | 95 | 96 | 581 | 1761 | 2832 | 1739 | 134 | 0 |
| Alternate lines | 95 | 96 | 581 | 1752 | 2832 | 1739 | 134 | 0 |

The counts sum prefixes over 103 supports. Eight have no admissible
range from the separate edge bounds. Neither run leaves a complete
assignment. This proves the implication. The different intermediate
counts are harmless because any modular false positives only enlarge
the search. The [second construction](E7_ALL_SIEVE_REVIEW.md) uses
a different calculation of the characters and of whole-product
divisibility.
