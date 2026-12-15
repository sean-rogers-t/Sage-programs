# Independent check of the positive-rank cycle bound

This is an internal proof audit of [the effective dimension argument](A_STRICT_SECOND_CYCLES.md)
using [the pinned-cycle estimates](A_STRICT_PINNED_CYCLES.md).
I find its stated dimension bounds valid. The original separate
treatment of the \(t=1/3\) path endpoint works. Here is another
way to obtain strictness there, together with checks of the other
thresholds and the projection step. The application requires the
moving hypersurface inputs in the [angular](A_STRICT_ALTERNATE.md)
and [joint](A_STRICT_ALTERNATE_RADIAL.md) comparisons.

## The degree under comparison

Let \(L=d+1\) be the top degree of the effective potential. The
claim concerns \(L\ge5\), and \(L=4\) for \(t\ge1/2\).
The joint range \(t<1/2\) is first disposed of by the rank-one
matrix calculation of the pinned-cycle note. In its estimate
\(B=R+J\), all words of total length at least five with at least
three occurrences of \(J\) have order at least \(3/2>D=1+t\).
With two or fewer, three occurrences of \(R\) require either
\(RR\), \(RJR\), or proportional columns. In the second case
\(RJR=\operatorname{tr}(RJ)R\) with \(\nu\operatorname{tr}(RJ)\ge1\)
gives at least \(1/2-t\) extra order over the bare cost
\(2t+1/2\) of that word. Two remaining letters cost at least
\(2t\) and in a nonzero length-five word one of them must be
a \(J\), giving at least \(1+t+1/2+t>D\) overall.
Since two \(J\)'s allow at most three \(R\)'s, longer words
are already covered. Degree four is excluded whenever
\(0<t<1/2\) by \(2t+1>D\). These arguments permit the one
omitted letter in that calculation. For it, the pair estimates
to active letters cost at least one, and the opposite triangle
products multiply to order at least \(2+2t\) with sum of order
at least \(1+t\). This gives the simultaneous row and column
scaling at \(1/2\), without needing a strict improvement.

In the remaining ranges \(L t>D\). At every \(l\ge L\), a
product of at least two positive-degree scalar coefficients
of total degree \(l\) costs strictly more than \(D\), by the
bounds \(\min(it,D)\) in degree \(i\). Thus the scalar and
logarithm agree at that order in those degrees. In the projected
comparison \(t=c\), and for \(l\ge4,\ lc>D\) the inequality
\[
                   c+\min(1,(l-2)c)>1
\]
holds strictly, including \(c=1/3\) when \(l\ge5\).
The radial chain rule kills \(w\) under the derivative of
the full homogeneous gradient term. Symmetry and homogeneity
then place its values in \(w^\perp\). Projection along
\(\lambda\) is injective on that space, and the effective
gradient lives in the same space. This gives equality of the
full homogeneous term with the effective one after the specified
linear identification. In the joint comparison the full
gradient is used from the outset. In particular a longer
term cannot be lost by the projection.

## Comparison with the reference

In the small-\(t\) range \(1/3\le t=c<1/2\), the individual
simple cycle bounds \(\min(it,D)\) and uniqueness at
\(it>D\) suffice. A proper partition of such a length has
strictly larger total bound than \(D\). In the uniqueness
argument two different minimum Hamiltonians on the same support
give a shorter directed cycle by using a differing arrow and
the return path. Removing it leaves a balanced graph. A
Hamiltonian left over costs at least the same minimum, and the
other pieces together partition the original length properly.
Without a Hamiltonian the cost bound for the two lengths is
strict by concavity, or by separating those pieces already
costing \(D\).

For \(t\ge1/2\) put \(d_2=\min(2t,1+t)\). The low threshold
is \(u<d_2/2\le c\) for reference edge order \(u\).
Inside each low clique the ultrametric applies with all orders
at least \(1/2\). The triangle comparison uses the sign of
the product in the specified direction. For
\(p_{ij}=B_{ij}B_{ji}\), differentiating the column matrix gives
\[
   \partial_i p_{ij}
       =(B_{jj}-B_{ii})p_{ij}+\sum_{k\ne i,j}B_{ij}B_{jk}B_{ki}.
\]
The same identity for the reference implies a discrepancy
of order at least \(D\) in that sum. The scalar error bound
is \(t+1\ge D\) and the pair error bound \(d_2+1/2\ge D\).
A reversed leading triangle sign below \(D\) could therefore
only be canceled by another reversal. On a shortest reversed
edge in the order of the real letters all such third vertices
are outside the interval, giving the same leading sign and
excluding cancellation.

For a low chord of order \(u\), splitting the cycle into two
and dividing their products by the chord pair is valid since
its order is exactly \(2u<d_2\). Each split piece costs
strictly more than \(2u\). The error from changing the pair
in the denominator costs at least \(d_2+1>D\), since the
two connecting paths each have reference cost at least
\(u+1/2\). This is the strict, rather than weak, comparison
needed for a crossing cycle longer than \(L\).
Without a low chord the low graph on that support is a
matching. The Hamiltonian uniqueness test then uses at least
two crossing edges and the positive cost of every residual
simple cycle in the decomposition of the balanced graph.
A decomposition only into pairs after removing the chord
cycle would require the reverse of the full remaining path
in the other Hamiltonian. It would close with the removed
arrow before traversing all vertices, impossible.

The discrepancy estimates also apply to decomposable walks
of length four. For replacing a triangle one gains the
positive cost of the extra loop. Replacing a pair costs
at least \(d_2+1>D\) with the rest, and replacing a loop
at least \(t+3/2>D\). Thus in the indicated degrees the
only surviving terms are the simple-cycle forms, with
one possible orientation per support, and every longer
crossing simple cycle costs strictly more than \(D\).

## The swapped paths

Two supports of length \(L\) sharing \(L-1\) vertices have
union of size \(L+1\). If a shared crossing pair has unequal
directed distances, swap the paths between its vertices.
The two resulting loop-free closed walks have lengths
\(a<L<b\) with \(a+b=2L\). They both visit different
cliques, and their total cost is \(2D\).

* For \(t\ge1/2\), a crossing walk of length at least three
  costs at least \(D\), strictly more for the long walk.
  This follows for a non-simple walk by taking a crossing
  piece and any other piece, giving at least \(d_2+1>D\)
  if the crossing piece is a pair. Thus only \(a=2\) needs
  checking. Then \(b=2L-2>L+1\), forcing a decomposition
  of the long walk. The total costs at least \(2d_2+1\),
  strictly above \(2D\) except at \(t=1/2\). There a
  non-simple walk of length at least six costs strictly
  more than two, since even with only two pieces at least
  one has length at least three. This resolves the tie.
* For \(1/3\le t=c<1/2\) and \(L\ge5\), every pair is
  treated as crossing. If the long walk is simple, it must
  have length \(L+1\), leaving \(a=L-1\ge4\), which costs
  at least \(D\). Otherwise there are at least three
  simple pieces. With none costing at least \(D\), their
  sum is at least \(2Lt>2D\). Two such pieces already
  suffice because there is a third. With exactly one,
  the others have total length at least four and cost
  at least \(4t\ge D\). At \(t=1/3\) equality would force
  their total length to be exactly four, leaving the
  exceptional piece of length \(2L-4>L\). Its cost is
  then strictly above \(D\) by the longer-cycle test.
  This excludes equality without a separate placement
  argument at the endpoint.

The crossing pairs are connected on the shared vertices,
since deleting a matching from a complete graph on at least
three vertices leaves it connected. Equality of all their
cyclic distances aligns every shared vertex. Thus a replacement
occupies its original position. A simultaneous replacement
of two different positions by one given outside vertex would
give two cycles sharing \(L-1\) vertices where the position
of this vertex disagreed after matching any untouched one.

For the deletion calculation, differentiation of the full
squarefree monomial of a cycle on a replacement support
contributes its replacement coefficient up to a common sign.
With one vertex omitted, the only other contributing monomial
has exponent two at the successor of the omitted place,
with the opposite sign and the compensating factorial \(2!\).
This gives the stated \(L\) linear equations. On the original
support their diagonal coefficients are the single nonzero
original weight. The only other possible entry of each row
is in the successor column. A dependence is therefore
determined by a single coefficient even if some successor
entries vanish. This proves rank at least \(L-1=d\).

## Checks

The [exact finite controls](tools/check_a_strict_route_cycles.py)
enumerate the loop-free length partitions of both walks
through \(L=9\) at selected rational values of \(t\), and
all replacements with one shared vertex fixed in position.
The run gave 2,232 small-cost checks, 4,494 large-cost checks
and 46,224 distinct alternative placements. The two bare
endpoint bounds tie as expected before the extra geometric
restrictions. The all-length argument is the proof above.
