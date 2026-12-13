# From one sign on the edge to a finite proof on parabolic faces

## Result

Throughout take complex simply connected E6, E7 or E8. Consider the
Springer–Cayley map for a nonzero irreducible representation of highest
weight \(\lambda\) on the original simply connected group. Give the
support in Bourbaki numbering. The following is a project deduction.

**Theorem.** Suppose the primitive tangent edge directions at the
highest vertex form a basis of the root lattice. Equivalently the
inactive chains attach by one end each to distinct active positions.
Then the [full individual rule](WALL_LIFTS.md) holds, with **no
size exceptions**. In particular the deck orbits admit all
permutations and we obtain the group on actual inverse points over
the ordered Cartan, simultaneous quotient and Lie bases.

The strict case is [earlier work](STRICT_EXCEPTIONAL_MONODROMY.md).
On the walls the three-node supports are exactly 234, 245 and 345
in each type. We treat those nine supports in §4, the 15 with
four active nodes in §5 and the remaining 24 in §6. For nonsimple
three-node supports see the [phase argument](WALL_FIELD_INTERIOR.md),
which leaves possible finite exceptions.
For simultaneous conclusions see the [session guide](EXCEPTIONAL_WALL_SESSION.md).

The input includes the published [trace construction](https://arxiv.org/abs/math/0109066),
[Rogers's formula](https://arxiv.org/abs/1701.01538), Weyl character
theory, and the project [effective simple-vertex theorem](WALL_EFFECTIVE.md),
with its references including finite group classification. What follows
is a general finite test and its execution. It avoids any conjecture
about generic coefficients or reduction of a Galois group to a finite
field.

## 1. What is being excluded?

Use the lowering letters of the [tail proof](WALL_SIMPLE_VERTEX.md).
At an active node \(i\) with a tail of \(k_i-1\) inactive nodes these
are the negative root monomials of all paths from \(i\) through any
initial segment of that tail, beginning with the simple letter.
Throughout this proof we require the simple-vertex condition there.
The letters form a basis of the **root** lattice. All the following
factor divisibilities take place in this lattice after stripping the
highest monomial. The lift back to the group uses the irreducibility
on covers of the distinguished component proved in the earlier work.

Put \(J=\det D^2\chi_\lambda\) using log derivatives. Remove the
unique simple factor carrying the lowest vertex sum of reciprocal
letters, as in the [vertex proof](WALL_TERMINAL.md). Normalize the
remaining product \(A\) in the vertex chart to have constant term one.
It is rational by uniqueness. Its centered hull is the Weyl orbit
polytope with dominant labels \(\ell_i\) on the active nodes, zero
elsewhere. Each simple active edge polynomial is exactly
\[
                              (1+x_i)^{\ell_i}.
\]
This uses the effective proof **and** the [fourth-root exclusion](WALL_FOURTH.md).
In particular \(\ell_i\) is also the **linear coefficient** of that
letter. These statements do not assert that \(A\) is a product of
binomials. In E the [fan obstruction](WALL_GEOMETRY.md) in fact
excludes binomial factors on walls.

Write \(d\) for the ordinary labels of \(\lambda\), \(C\) for the
ambient Cartan matrix, star for opposition. By the orbital graph,
internal ramification and [adjunction](WALL_ADJUNCTION.md) argument
of the effective proof we only need exclude vectors satisfying
\[
 (C^{-1}(\ell-d))_j+(C^{-1}(\ell-d))_{j^*}>0
                       \quad\text{for every diagram end }j.       \tag{1}
\]
The same proof bounds \(\ell_i\) by explicit \(m_i\) depending only
on support and label parity. Hence only finitely many \(d\) need
consideration even before using the tests below.

## 2. A general face test

Retain a connected subdiagram of size \(s<r\) consisting of active
positions and possibly initial segments of their inactive tails.
Suppose its retained letters are a basis and take the corresponding
face, setting all other letters to zero. Write \(f\) for the retained
normalized character, \(T_b\) for the first layer polynomial of
an omitted letter \(b\), and put
\[
       G=\det\begin{pmatrix}f&(Df)^t\\ Df&D^2 f\end{pmatrix}
                          \bigg/\prod_{\text{retained }a} x_a ,
                                                                    \tag{2}
\]
where in the product \(x_a\) denotes an actual retained letter.
All derivatives here are in the face. Then the restriction of
\(A\) divides, for **each** omitted letter \(b_0\),
\[
                        G\prod_{b\ne b_0\ {\rm omitted}} T_b .       \tag{3}
\]

Indeed independent weights require at least \(r-s-1\) transverse
letters in each determinant monomial, by Cauchy–Binet. Setting
the exponent of \(b_0\) to zero and taking each other omitted
letter once gives (3) up to a nonzero squared height and the
removed monomial. One needs exactly \(s+1\) weights on the face
and one at each selected layer. Expansion on the transverse
coordinates after replacing the omitted constant coordinate by
a border gives precisely the displayed moment determinant. The
face of \(A\) is nonzero, so the complementary factor has the
same lowest transverse order and its initial accounts for the
divisibility. Each retained letter must occur in the bordered
sum, by independence of the differences. Its lowest total term
takes the highest weight and each single letter once, with
squared determinant one. Hence \(G\) is polynomial with constant
one and integral coefficients. So is each \(T_b\).

For an omitted continuation of a tail at a retained node let
\(j\) be the **last retained** node along it, possibly the original
active node. Let \(z\) be the product of simple lowering variables
on the retained part of that path. In the retained root system let
\(L_j\) be the normalized fundamental character and \(f^+\) the
normalized character obtained by increasing label \(j\) by one.
Then
\[
                           T_b=(f L_j-f^+)/z .                       \tag{4}
\]
For the first omitted node this follows by taking its simple
deficit one in the Weyl numerator and denominator. The positive
roots contributing to the first denominator layer form the
representation of highest weight \(\omega_j\) in lowering notation.
For an elementary verification, starting with the omitted simple
root apply the retained negative root generators. They span that
layer by the root-space bracket construction and Jacobi, since
exactly one omitted generator occurs. This is a highest vector
of the indicated weight. The shifted numerator contributes the
negative raised character by the omitted reflection of cost one.
Any preceding cost at its attachment would raise that cost, and
commuting reflections are already included in the retained sum.
Divide by \(z\) to use the actual letter. The later letters have
the same layer by reflections along the omitted tail.

## 3. Constraining a divisor by three coefficients

Intersect the face of \(A\) with the factors in (3) successively
by rational gcd, dividing out what has been assigned. Each resulting
divisor is integral and normalized to have constant one by Gauss's
lemma. Its hull, up to translation, is a retained Weyl orbit hull
with nonnegative integral labels \(q\). Here is why.

* The retained Weyl group preserves each factor up to a monomial.
  For the bordered determinant this follows by transforming the
  affine weight coordinates. For a layer, a retained reflection
  changes the transverse letter only by a retained monomial and
  does not mix omitted letters. The face of \(A\) itself is
  preserved up to monomial by the same argument.
* Thus each gcd divisor is preserved up to monomial and scalar.
  The scalar is one by evaluation at the identity. The layers are
  nonzero there and the bordered moment is positive definite by
  the affinely independent weights. Each divisor's normal fan
  coarsens the chamber fan, since it is a Minkowski summand of
  the face hull of \(A\). Its chamber vertices therefore form one
  orbit after centering, and every simple edge degree is the
  corresponding label. This also works for point summands.
* The labels add to the retained \(\ell\). Thus each vanishes
  at inactive positions. On each active edge the divisor must
  itself have polynomial \((1+x_i)^{q_i}\), by divisibility and
  constant term one.

Specialize the retained **simple** variables to \(c_i t\) with
\(c_i\) nonzero in a prime field. Let \(C_S\) and star now refer
to the retained diagram and put \(e=C_S^{-1}(q+q^*)\). The
degree, leading coefficient and linear coefficient of the
specialized divisor must be
\[
                 \sum e_i,\qquad \prod c_i^{e_i},\qquad
                 \sum c_i q_i .                                    \tag{5}
\]
The extreme coefficients survive since the two chamber vertices
are unique and both have coefficient one. Integer coordinates
of their difference follow also from Weyl action. One may use
any subset of these tests. Factoring over the prime field and
taking products with allowed multiplicities gives a necessary
condition, since the divisor still divides the same polynomial.
For products normalized at zero the three data combine by
addition, multiplication and addition respectively. A resource
cutoff in a subset test must **retain** every untested possibility.
No step infers complex irreducibility from a univariate reduction.

## 4. Nine entire supports

Take the three active nodes and the first inactive neighbor at
the center. These form D4, with the three active nodes a path
through its center. All omitted letters are tail continuations.
For each possible omitted position test (3) by (4) and (5),
then intersect the possible label sums. The
[primary calculation](tools/check_wall_three_active.py) starts
with the following numbers of weights for which (1) is possible
with \(\ell=m\). It includes all positive labels since the end
rows are strictly positive.

| Type | 234 | 245 | 345 | Weights remaining after D4 |
|---|---:|---:|---:|---:|
| E6 | 202 | 202 | 183 | 2 |
| E7 | 472 | 425 | 380 | 6 |
| E8 | 938 | 813 | 692 | 6 |

For the 14 remaining weights take an entire end facet. For 234
and 245 delete node 1, leaving D of rank \(r-1\). For 345 delete
node 2, leaving A of rank \(r-1\). Only the bordered determinant
occurs in (3). Even the degree test alone now eliminates every
vector satisfying (1). The [end code](tools/check_wall_end_finish.py)
uses permutations or even signed permutations on orthogonal
coordinates, forming specialized alternants and both derivatives
before exact division. This finishes the proof.

The first implementation omitted one copy of the central label
in each leaf exponent in D4. The [independent review](WALL_D4_REVIEW.md)
caught the discrepancy. In path order with the inactive leaf last,
\(q=(i,j,k,0)\) gives
\[
 e=(2i+2j+k,\ 2i+4j+2k,\ i+2j+2k,\ i+2j+k).
\]
The table uses the corrected calculation. An earlier attempt
using only the active A3 had many unexcluded factors. Retaining
an inactive neighbor in D4 changes the numerator and substantially
sharpens the test. See the [independent calculation](tools/audit_wall_d4.py)
for different specializations and a different sequence of final
faces.

~~~sh
sage -python tools/check_wall_three_active.py
sage -python tools/audit_wall_d4.py
~~~

## 5. Four active nodes

We need one extension of (4). For a letter at an **omitted active**
node, its first layer is \(f L_j\) if it attaches to retained \(j\),
and \(f\) otherwise. The numerator reflection now costs at least two,
so only the denominator term survives. Any commuting omitted tail
permutation gives the same answer for its other letters. In all
these connected tests there is at most one retained neighbor. In
allocating labels by §3 we can split off each \(L_j\). Its divisor
can contribute only zero or one unit at \(j\), by addition of the
dominant hull labels (or by taking gcd and considering also the
complement, whose fan coarsens the chamber fan of \(L_j\)).

For each parity start at the least positive input vector and increase
each coordinate by steps of two as long as (1) with the cap \(m\)
still permits it. All rows are positive. This enumerates exactly the
finite initial candidates, excluding equality by the
strict sign in (1). On all 15
supports combined, the [calculation](tools/check_wall_four_sieve.py)
gives the following counts of weights, counting their supports.

| Last condition imposed | Still possible |
|---|---:|
| End widths using parity caps | 64,138 |
| A3 pair bounds with a first inactive neighbor | 653 |
| Whole active diagram A4 or D4 | 161 |
| Available D5 extensions by one inactive neighbor | 12 |
| End facets | 0 |

Here the [A3 step](tools/check_wall_local.py) only reduces the
coordinate bounds, which may leave incompatible combinations in
the search. The [whole active step](tools/check_wall_four_active.py)
keeps actual candidate label vectors. For a divisor of \(G\) its
edge multiplicity at \(-1\) is bounded by three times the oddness
indicator of \(d_i\), plus the active valence of \(i\). Indeed in
(2) along the edge the centered two-dimensional moment determinant
is the nonvanishing curvature factor there, by the
[effective argument](WALL_EFFECTIVE.md). The other three transverse
letters each supply the string \(S_{d_i}=1+\cdots+x^{d_i}\), with
one extra \(1+x\) at neighbors. A continuation layer uses
\(S_{d_i-1}\) at its own node and \(S_{d_i}\) elsewhere, again
with the neighbor multiplier. This gives the smaller boxes used
in that step. The [D5 step](tools/check_wall_four_extend.py)
can simply apply (5) to the whole product (3), with its repetitions.
Finally delete leaf 2 or 1 to retain A or D, only requiring degree.
A deleted active leaf with no tail can remove an active label
from the test. This is harmless because (5) uses only retained
labels. See the [separate review](WALL_FOUR_ACTIVE_REVIEW.md)
for the bounds, derivations and scope of independent checks.

## 6. Five or more active nodes

There are 24 such proper simple supports. One can count all simple
supports by retaining initial segments from the trivalent vertex
along the three arms, with at most one segment empty. The remaining
nodes then attach in tails at distinct positions. Conversely the
simple condition forces the trivalent vertex active, since an
inactive chain cannot contain the junction and attach just once
at an end. Connectivity and the attachment rule force the segment
description. This gives 11, 16 and 21 proper simple supports in
the three types, including §§4–5.

The [recursive calculation](tools/check_wall_prefix.py) carries
both the \(d_i\) and possible \(\ell_i\) as a connected active
subtree grows. Put
\[
 t_i=\max_{d=1,2}\big(m_i(d)-d\big).
\]
Use the positive integral end rows \(b\) in (1) scaled by three.
Fill a vector \(a\) with the assigned differences \(\ell-d\)
and the optimistic bounds \(t\) elsewhere. At the next node \(i\)
any completion must have
\[
 d_i+t_i-\ell_i\le R=\min_b\lfloor(b\cdot a-1)/b_i\rfloor.
\]
Since \(m_i(d)\le t_i+2\), enumerate only \(1\le d_i\le R+2\).
This proves exhaustiveness by induction, even when different
partial residual labels give different budgets.

* Require [A2 and available A3 tests](tools/check_wall_larger.py)
  along each new edge. The residual cap never exceeds 12.
* For prefixes of three through five active nodes, adjoin a first
  inactive neighbor where the resulting diagram is A or D.
  On such a face apply (3) for each choice of omission. Split
  its labels in all possible ways among the factors, using (5)
  for each piece. The restrictions at an omitted active node
  are as in §5. The other omitted letters use (4).
* At complete assignments also try [connected triple extensions](tools/check_wall_larger_faces.py)
  and finally the end facets. Tests above resource or degree limits
  are skipped in the permissive direction. Requiring only existence
  of an allocation separately for each test is necessary and suffices
  for exclusion when no such choices survive.

See the [larger review](WALL_LARGER_REVIEW.md) for the independent
Jacobi–Trudi calculation, tested ranges, and a second derivation of
the recursion. The alternate-prime command changes the larger
window evaluations. It shares the pair and final facet tests.
The commands below assume Sage with its Python dependencies and
the working directory of this note.

~~~sh
sage -python tools/check_wall_four_sieve.py
sage -python tools/audit_wall_four_active.py
sage -python tools/check_wall_prefix.py -j 4
sage -python tools/check_wall_prefix.py --second -j 4
sage -python tools/audit_wall_larger.py
~~~


The primary calculation finishes with no possible vector in any
of the 24 batches. Only batch 11 needs the final facets, for two
input weights. Thus a residual divisor violating all the end bounds
is impossible in every case. By the orbital and adjunction argument
in the [effective theorem](WALL_EFFECTIVE.md) this proves alternating
containment. The oddness and lift arguments give the stated theorem.
