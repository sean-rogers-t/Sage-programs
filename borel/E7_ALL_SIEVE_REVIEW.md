# Independent reconstruction of the E7 sixfold width test

The [main proof](E7_ALL_SIEVE.md) permits additional active roots
of orders three and four at the eleven positions specified there.
This review permits the same roots. It uses the stronger inactive
bounds from the [vertex calculation](E7_ALL_VERTEX.md).
The arguments use the same Cauchy–Binet identity. The character
calculation, order of search, factor tests and modular inputs
are independent of the primary computation.

## Divisibility and finite parameters

Let \(A\) be the normalized complementary product. For each connected
retained diagram \(T\) meeting the support, assign distinct powers
of three to the omitted positions. Start at the retained set
and the omitted active nodes, paying also for these last nodes.
Propagate by the cheapest next step, retaining the paid part of
each path. This gives the integral basis of omitted path columns
by triangularity in the order of discovery.

In a nonzero Cauchy–Binet term on seven weight columns, at most
one column may use the common highest weight and at most \(|T|\)
more the retained simple coordinates. Each remaining selected
coordinate uses its endpoint or a later child and costs at least
its chosen path cost by connectedness of every deficit component
to the active set. The least possible total therefore uses all
paid paths except the last. At equality the columns realizing
those costs have the prescribed omitted parts. The other columns
are retained. The last omitted coordinate in the common highest
weight is nonzero because the last endpoint is terminal. This
reduces the squared determinant to the square of a retained affine
minor times a constant. Summation gives the affine moment determinant
of the retained character times the full path layers.

After removing the terminal steps by reflections, each layer is
the restriction at degree one of the exterior letter. The normalized
retained character occurs alone if there is no attachment. Otherwise
it is multiplied by the attaching fundamental character. At an
inactive first step one must subtract the highest constituent.
These are the grade-one simple-root relations in the induced
module. Thus \(A_T\), obtained from \(A\) by setting omitted
variables to zero, divides each whole product just obtained.
It is integral after normalization, since for a generic positive
cost in \(T\) the cheapest term has coefficient one in each
layer and in the affine determinant. The paths of the latter
include all retained endpoints, form a unimodular basis, and
have multiplicity one. Gauss's lemma applies before specialization.

The rank-one cases recover the active edge bounds in §2 of the
main proof. At an inactive position use the angular bounds of
the vertex calculation. In particular the angular exterior
square in support \(15\) has unit label at position 4. For one
comparison, the inactive bounds of the main path computation
exceed these bounds only at position 2 of \(13,56,57,67,567\).
They differ by two there for \(13\) and one in the other four.
This confirms the new path estimate is safe under the angular
calculation as well.

The three end inequalities use the exact rows of the main proof.
For each position list all triples \((d_i,\ell_i,l_i)\) of ordinary
label, degree of the edge, and its linear coefficient, initially
with \(1\le d_i\le12\) at active nodes. Raising such a label by
a multiple of twelve leaves the two edge bounds unchanged. It
lowers the gain \(\ell_i-d_i\) by that multiple. The maximum gain
at all other positions gives a finite cap on each such increase.
Search inactive positions first and then take a node touching
as many assigned positions as possible. A prefix is impossible
if any of the three rows is nonpositive even using maximum gains
at unassigned positions.

## Whole-product obstruction

The [second checker](tools/check_e7_all_sieve_review.py) selects
the mixed supports by counting distinct inactive Weyl translates
of active simple root directions. These are the tangent edges,
by the Weyl chambers through the dominant vertex. It obtains
the longest element of each retained diagram by walking from
the regular weight \(\rho_T\) down to \(-\rho_T\), producing
a reduced word. It uses the Demazure formula on integer
multiplicities. At pairing \(k\) add the string of deficits
\(0,\ldots,k\) for \(k\ge0\), add nothing for \(k=-1\), and
subtract the string \(k+1,\ldots,-1\) for \(k<-1\).

On the line \(x_i=c_i t\) in increasing retained node order take
the first \(|T|\) entries of \((179,307,419,562,811)\) over
\(\mathbf F_{65521}\). With \(m_b\) the multiplicity at deficit
\(b\), compute directly
\[
                   G=\det\sum_b m_b c^b t^{|b|}(1,b)^t(1,b).
\]
Take the gcd of the specialized whole products of \(G\) with
the layers, over the different path choices. There is no
assignment of divisor pieces to layers here. For degree vector
\(v\), linear coefficient vector \(l\), opposition star and
\(e=C_T^{-1}(v+v^*)\) the required divisor must have
\[
  \deg=\sum_i e_i,\quad
  \mathrm{lc}=c^e,\quad [t]=\sum_i c_i l_i,\quad
  [t^{\deg-1}]/\mathrm{lc}=\sum_i l_i^*/c_i .
\]
The first and last terms come from unique opposite vertices whose
coefficients agree by Weyl symmetry. Terms one step inside either
vertex come from its simple edges. In particular specialization
does not decrease the degree of this divisor.

Discard factors \(t\) in the gcd. Separate its irreducible powers
into two lists. In each list form the four entries for all choices
of factors with multiplicity, after normalizing each irreducible to
constant one. Degrees and both ratios add, and leading coefficients
multiply. For each tuple from the smaller list look up the required
complement in the larger list. An absent match is an exact obstruction
over characteristic zero. A single long list in an early version
forced permissive skips that left false candidates, for instance on
\(134\) with \(d_3=19\). Splitting the lists allows these candidates
to be discarded without assuming that a skipped case is impossible.
Tests are still skipped in the permissive direction if the whole
specialization is zero, one side exceeds 20000 distinct tuples,
or the retained rank is at least four and the sum of its ordinary
labels exceeds 15. Rank five is tested on full assignments only.

~~~sh
sage -python tools/check_e7_all_sieve_review.py
~~~

| Positions assigned | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Prefixes over all mixed supports | 95 | 109 | 260 | 756 | 2808 | 2292 | 522 | 0 |

The 103 supports include eight with empty independent ranges.
There is no complete assignment failing the width condition.
This independently verifies the numerical implication used in the
group proof, conditional on its stated edge and vertex inputs.
