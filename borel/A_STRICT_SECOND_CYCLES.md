# Effective dimension from nearly equal cycle supports

This is a project deduction for the
[second strict type A comparison](A_STRICT_SECOND_SESSION.md).
It complements the [logarithmic projection obstruction](A_STRICT_ROUTE_LOG.md).
Here \(j>0\) is the relative angular rank. We work in the
[nonzero pairing comparison](A_STRICT_ALTERNATE.md) or the
[full velocity comparison](A_STRICT_ALTERNATE_RADIAL.md).
Use \(m=k+1\) for the number of effective spatial variables.
Write \(d=\deg P\) for the degree of the reduced polynomial
**map**, hence \(\ell=d+1\) for the leading degree of its
potential.

**Claim.** If \(d\ge4\), the top potential depends on at least
\(d\) independent variables. The same holds for \(d=3\)
except possibly at \(c<1/2\) in the nonzero pairing comparison,
or \(t=0\) in the full velocity comparison, with \(t\)
defined below. In particular \(d\le m\) throughout this range.
The conclusion concerns the top part alone. This matters in
the case \(j=k-1\) of the logarithmic obstruction.

The [earlier cycle proof](A_STRICT_PARITY_CYCLES.md) obtained
a stronger dimension estimate when all nontrivial cycles
have a common lower cost bound. Here there may be cheaper
cycles. It suffices to compare longest contributing cycles
whose supports differ by just one vertex. A long walk made
by exchanging their paths must repeat a vertex whenever it
uses more vertices than their union.

## 1. Inputs from the alternants

We use the notation and estimates of the
[pinned-cycle calculation](A_STRICT_PINNED_CYCLES.md).
In particular, at displacement \(\epsilon^c X\) the Weyl
numerator generator is
\[
  B=\epsilon^c E^{-1}\operatorname{diag}(M_i)E,\qquad
  E_{ij}=s_j^{M_i}.
\]
Use \(B^0\) for the Weyl denominator. Their column determinants
have columns \(\exp(X_i B)e_i\) and \(\exp(X_i B^0)e_i\).
Their ratio is \(g(\epsilon^c X)/g(0)\). Translate the
center generically at this scale first if needed, as in §2
of that calculation. Let
\[
        a=\nu g(0)\le c,\qquad t=c-a,\qquad D=1+t .
\]
In the nonzero pairing comparison \(a=0,\ c\ge1/3\).
In the full comparison \(c\ge1\), with \(t\ge0\).
For \(0\le t<1/2\) in the latter comparison the rank-one
calculation of §6 there gives \(d\le2\) when \(t>0\)
and \(d\le3\) when \(t=0\). This proves the claim in that
range with the stated exception.

We can thus take \(t\ge1/3\) with \(t=c\) when \(t<1/2\).
Consider degrees \(l\ge4\) with \(lt>D\). Taking the
logarithm of the scalar ratio leaves the coefficients of
these degrees unchanged at order \(D\). Indeed the degree
\(i\) coefficient has order at least \(\min(it,D)\) for
\(i\ge1\), so every product involving at least two factors
in degree \(l\) has higher order. The same statement holds
for exponentiation. Hence the order \(D\) log coefficients
give, up to a nonzero common multiplier, the degree \(l\)
parts of the potential at order \(1+c\).

For the projected comparison we justify using the **full**
scalar coefficients here. Let \(G_i\) be the degree \(i\)
part of \(G(\epsilon^c X)\), where \(G=\nabla g\).
By §1 of the pinned calculation,
\(\nu G_i\ge\min(1,ic)\). The derivative of \(G_{l-1}\)
in direction \(-\dot{\log s}=w+o(1)\) has order at least
\(c+\min(1,(l-2)c)>1\), by the radial chain rule.
By gradient symmetry the order one coefficient of \(G_{l-1}\)
takes values in \(w^\perp\). Projection along \(\lambda\) is
injective there, since \(\lambda(w)\ne0\). The projected
comparison already places the image in \(\pi E_{\rm eff}\),
where \(E_{\rm eff}\subset w^\perp\) is the effective space.
Thus these coefficients really are gradients on that space,
with the same essential dimension after the invertible changes
of effective coordinates. In the full comparison this follows
directly from the variation bound and symmetry.

## 2. Which cycles contribute

Use the cost of a directed closed walk given by the order of
the product of its entries in \(B\), with an analogous
reference cost for \(B^0\). We recall the following facts,
checking degree four explicitly.

* For \(1/3\le t=c<1/2\), every simple cycle of length \(i\)
  costs at least \(\min(ic,D)\) and the reference costs at
  least \(ic\). For \(lt>D\), at most one oriented simple
  cycle of length \(l\) on a prescribed support costs \(D\).
  These are exactly the induction and uniqueness in §3 of
  the pinned calculation. Any non-simple walk or product of
  cycles of total length \(l\) costs strictly more than \(D\),
  by summing the lower bounds.
* For \(t\ge1/2\) put \(d_2=\min(2t,D)\). Call a pair low
  when twice its reference off-diagonal order in the symmetric
  gauge is less than \(d_2\), and crossing otherwise. Low pairs
  form disjoint cliques, with isolated vertices included.
  Every pair costs at least one, and a crossing pair costs at
  least \(d_2\). Every simple cycle of length \(i\ge3\)
  costs at least \(\min(i/2,D)\), by the triangle and cycle
  comparisons of §§4–5 there. Every such cycle crossing
  cliques costs at least \(D\), because its reference cost
  is at least \(d_2+1/2\ge D\).
  In length \(l\ge4\) a low chord gives agreement with the
  reference strictly beyond \(D\). Without a low chord the
  reference costs strictly more than \(D\), and at most one
  cyclic ordering on that support costs \(D\).
  Products of two or more cycles of total length at least
  five agree with their references strictly beyond \(D\).
  This last assertion also holds in length four. A triangle
  discrepancy costs at least \(D\), a pair discrepancy costs
  at least \(d_2\) with the other two edges costing at least
  one, and a loop discrepancy at least \(t\) with the other
  three edges costing at least \(3/2\). In every case the
  sum exceeds \(D\).

Consequently in the range of §1 the homogeneous coefficient
at order \(D\) is a sum of the [cycle forms](A_STRICT_CYCLES.md)
\[
                        \sum_{|C|=l} b_C Z_C .
\]
Here \(b_C\ne0\) for each participating cycle, which has cost
\(D\) in \(B\). No support occurs twice. Indeed the log
expansion is a sum over closed walks, and the discrepancies
above leave just single cycles at this order. Their full
squarefree monomials survive. Thus in this range no longer
cycle with nonzero contribution can be hidden by cancellation.

Fix the maximum contributing length \(\ell\) in the claim.
Every simple cycle of greater length has cost strictly
greater than \(D\) in the small \(t\) case. In the large
\(t\) case this holds for longer **crossing** simple cycles.
Indeed such a cycle with a low chord agrees with its
reference beyond \(D\), and its reference costs at least
\(d_2+1>D\). A cycle without a low chord would contribute.
For the small \(t\) case regard all vertices as singletons
and all pairs as crossing for the combinatorics below.

## 3. Placement on neighboring supports

Let \(C,C'\) be two contributing cycles of length \(\ell\)
sharing \(\ell-1\) vertices. Compare the directed distance
between two shared vertices on a crossing pair. Suppose
the distances differ. Exchange the two paths between the
vertices, keeping the direction fixed. This gives two
closed walks of lengths \(a<\ell<b\), with \(a+b=2\ell\)
and \(a\ge2\). Each crosses cliques. Their combined cost
is exactly \(2D\).

When \(t\ge1/2\), a crossing closed walk of length at least
three costs at least \(D\). In a decomposition into simple
cycles some cycle crosses cliques. If this is a pair in
a non-simple walk the cost is at least \(d_2+1>D\);
an additional cycle beside a crossing cycle of length at
least three also gives strict inequality. Thus for
\(a\ge3\), §2 and the long walk give a contradiction.
If \(a=2\) then \(b=2\ell-2>\ell+1\), so the long walk
is non-simple on the union of the two supports. The sum
of the costs is at least \(2d_2+1\), strictly greater
than \(2D\) except possibly when \(t=1/2\). At that
endpoint \(D=3/2\). Every simple cycle of length at least
three costs at least \(3/2\), and pairs cost at least one.
A non-simple walk of length at least six then costs strictly
more than two, giving the same contradiction.

When \(t=c<1/2\), we need only \(\ell\ge5\).
First suppose the long walk is simple.
Its cost exceeds \(D\). If \(at\ge D\) this already
contradicts the total cost. Otherwise \(a\le3\), so
\(b\ge2\ell-3\). Thus \(b>\ell+1\),
impossible for a simple cycle. If the long walk repeats a
vertex, split both walks into simple cycles. In the absence
of any piece of cost at least \(D\) the combined lower
bound is \(2\ell t>2D\). If at least two such pieces occur,
there is a further one of positive cost. With precisely
one such piece, the remaining pieces have total length
at least four, so the combined cost is at least \(D+4t\),
strictly greater than \(2D\) unless \(t=1/3\).
At this endpoint a possible equality requires exactly
two remaining pieces, both pairs. Thus the two swapped
vertices must be consecutive on both cycles in opposite
orders. To see this, the short walk would otherwise have
length at least three. The two pairs would then have to
make up the entire short walk, which would leave the long
one simple, or make up the long walk, impossible by length.

In particular at \(t=1/3\) every distance between vertices
nonconsecutive on \(C\) is fixed on the shared set. For
\(\ell\ge5\) the graph on the shared \(\ell-1\) vertices
joining nonconsecutive pairs of \(C\) is connected.
It is the complement of a path on at least four vertices.
For the other ranges we have equality of all distances
on crossing pairs. These too form a connected graph on
the shared set, since low pairs in any contributing cycle
form a matching by absence of low chords, and there are
at least three shared vertices.

In all cases, placing the cycles on the cyclic group of
order \(\ell\) and matching one shared vertex therefore
matches every shared vertex. The replacement has to
occupy exactly the vacated place.

## 4. Dimension

For a fixed \(C\), let \(I_i\) be the possible replacements
for \(i\in C\), including \(i\). These sets are disjoint.
Indeed if an outside vertex could replace two different
vertices, the two resulting cycles would themselves share
\(\ell-1\) vertices. Matching the position of an untouched
vertex would force that new vertex to occupy two positions,
contrary to §3.

For \(u\) annihilating the top form under directional
differentiation, read the coefficient of the squarefree
monomial on \(C\setminus\{i\}\). The
[deletion identity](A_STRICT_PARITY_CYCLES.md) gives
\[
       0=\sum_{j\in I_i} b_{C-i+j}
                  (u_j-u_{\operatorname{succ}_C(i)})
\]
up to an overall sign. The \(\ell\) covectors here have
rank at least \(\ell-1\). In their restriction to the
positions of \(C\), only the covector indexed by \(i\)
and its predecessor can involve position \(i\), and
its own coefficient \(b_C\) is nonzero. Starting with
any one coefficient of a dependence determines all the
others. Thus the essential dimension is at least
\(\ell-1=d\), as claimed.

Together with the logarithmic obstruction, \(j=k\)
would require \(d\ge m+1\), impossible in the claimed
range. If \(j=k-1\), then \(d\ge m\), with at most
\(m-1\) essential variables at equality since the joint
top gradient in degree at least three is harmonic.
That too is impossible. Degree three outside the claim
is handled separately.
