# Independent reconstruction of the E6 width bound

This second calculation proves the required width implication under the
**stronger** edge conclusion of the local arguments. It needs all
active complementary edges to have no zeros except possibly \(-1\).
The [main sieve](E6_ALL_SIEVE.md) allows more zeros. Both arguments
use the same face divisibility, checked below. They use different
character calculations, tests of divisibility, and search orders.

## Why a face test works

Work over the rationals, with the dominant vertex monomial stripped
off and the complementary product \(A\) normalized to constant one.
Write \(d\) for the highest labels and \(\ell\) for the complementary
edge degrees. The active and inactive edge restrictions now give
\((1+x_i)^{\ell_i}\) at **every** node. For a connected retained
diagram \(T\) meeting the support, extend the list of its simple roots
to a basis by the cheapest omitted paths \(p_j\) to all outside nodes.
Give outside nodes costs \(1,3,9,\ldots\) in any order and inside nodes
cost zero. Each path uses just its outside part. Start simultaneously
at retained nodes and at outside active nodes (paying for the latter).
Different lists of vertices have different costs, so greedy relaxation
determines the unique outside part. The change of basis is unitriangular
in increasing path cost.

A lowering monomial using the outside node \(j\) must contain a path
to an active node by the support of a nonzero sequence of simple
lowerings. If instead the **path-basis** coordinate there is nonzero,
it uses \(j\) or a child, which is even more expensive. In a nonzero
six-column determinant one may use one column for the common highest
vector, \(|T|\) more for retained directions and must use at least
\(5-|T|\) different outside path coordinates. Expanding in this basis
therefore gives a cost bound by the sum of the cheapest \(5-|T|\)
path costs. At equality those paths are the exact outside parts of the
corresponding columns. Every other column lies on the retained face.
The unassigned outside coordinate is terminal, so the corresponding
coefficient of the highest weight is positive. Subtract one retained
column from every other column. The determinant reduces to an affine
minor of the retained weights times that fixed highest coefficient.
Squaring, weighting by multiplicities and summing gives, up to a
nonzero constant and monomial,
\[
 G\prod_{j\ne j_0}M_j,\qquad
 G=\det\!\sum_b m_b x^b(1,b)^t(1,b),
\]
where \(m_b\) are the retained character multiplicities, \(j_0\)
is the last outside node and the product is over outside nodes.
The \(M_j\) are the whole path layers of §1 of the main sieve.
Beyond the first path step the terminal reflection removes that
step, since the node is inactive with only one adjacent deficit of
one. At the first step the grade-one parabolic Verma character is
the retained representation times the trivial or adjacent fundamental
representation. For an inactive first node one subtracts precisely
the raised highest component by the degree-one simple relation.
Equivalently these are the first two terms of the Weyl numerator
after summing over the retained parabolic. The factors are nonzero
by the path lowerings and the retained affine span. Thus the minimum
is achieved. Multiplicativity of initial forms now gives divisibility
by the specialization \(A_T\) of \(A\).

For a generic positive order within \(T\), the minimum of the affine
minor expression uses the highest term and each cheapest internal
path once. The same path argument with the entire affine basis gives
a determinant of absolute value one. The minimum of each layer
likewise uses a unique cheapest path and has multiplicity one, since
the lowering operators must act in path order. Gauss's lemma then gives
integrality of \(A_T\) with its given normalization. This also avoids
any issue of reducing rational coefficients at a bad prime.

## Whole-product test

The [second implementation](tools/check_e6_all_sieve_review.py) uses
a longest word obtained by descending from \(\rho_T\). It computes
the character using Demazure operators directly on the integer
weight multiplicities. At current pairing \(k\), add deficits
\(0,\ldots,k\) for \(k\ge0\), add nothing for \(k=-1\), and subtract
those for \(k+1,\ldots,-1\) when \(k<-1\). It constructs \(G\) by
the displayed moment determinant. This differs from specializing
an alternating numerator and denominator with their derivatives.

For nodes in increasing order in \(T\), substitute \(x_i=c_i t\),
using the first \(|T|\) entries of \((179,307,419,562)\) in
\(\mathbf F_{65521}\). Compute the gcd of the **entire** products
for the various path choices. No assignment of pieces of \(A_T\) to
individual layers is needed. For \(v=\ell|_T\), write star for
opposition and \(a=C_T^{-1}(v+v^*)\). The following four quantities
of the required divisor after normalizing to constant one are fixed:
\[
 \deg=\sum_i a_i,\qquad
 \operatorname{lc}=c^a,\qquad
 [t] = \sum_i c_i v_i,\qquad
 [t^{\deg-1}]/\operatorname{lc}=\sum_i v_i^*/c_i .
\]
Indeed the two exposed extreme coefficients are one by Weyl
symmetry after centering. The terms of distance one from either
extreme lie on its simple edges. In particular reduction does not
decrease the degree of this divisor. Discard powers of \(t\) and
take all submultisets of irreducible factors of the gcd. Degree
and the two near-end ratios add, and the leading coefficients
multiply. If a product vanishes on the line it imposes no restriction.
If all vanish or a subset test exceeds 50,000 distinct tuples, keep
the assignment. A rejection is therefore an exact obstruction in
characteristic zero.

At one retained active node the permitted degree is bounded by
counting the multiplicity at \(-1\) in all the layer products,
with parity as in §2 of the main sieve. The inactive upper bounds
are the [angular powers](E6_ALL_VERTEX.md). For both strictly positive
rows \((2,2,3,4,3,2)\), \((1,2,2,3,2,1)\), a failure would require
\(r\cdot(\ell-d)>0\). For each parity start with \(d_i=1\) or \(2\)
at active nodes. This gives the largest possible gain \(\ell_i-d_i\)
for that parity. Increasing \(d_i\) by \(2u\) costs \(2u r_i\)
without improving the cap, giving finite bounds independently at
each position. Visit positions \(4,2,3,5,1,6\), retaining the best
possible remaining gain in each row and testing newly completed
connected faces of ranks two through four.

~~~sh
sage -python tools/check_e6_all_sieve_review.py
~~~

| Positions assigned | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Surviving prefixes over 27 representatives | 23 | 214 | 731 | 652 | 19 | 2 | 0 |

Four representatives have no admissible individual ranges. No
full assignment can violate the width bound. This is an independent
finite verification of the implication used for the permutation
argument. It relies on the geometric and edge inputs described above.
