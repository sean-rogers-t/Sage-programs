# Velocity at a fixed ratio with the isolated slot

This is a project deduction for the
[remaining large-pin comparison](A_STRICT_SECOND_SESSION.md).
Use the hypotheses and notation of the
[first velocity calculation](A_STRICT_SECOND_LARGE.md).
Assume \(k\ne0,\ \gamma=1<p\), and put
\(D_*=p-1=\nu u\), where \(u=\epsilon^p/g(0)\).
We now allow **any valuation-preserving derivation** \(V\)
of the moving coefficient field, with \(V\log\epsilon\)
integral. Suppose it fixes the ratio of the isolated
letter to one active letter. Write
\[
       r=\min_{i,j\ {\rm active}}\nu V\log(s_i/s_j).
\]
We prove first that
\[
                            r\ge (p+1)/2 .                   \tag{1}
\]
In the application \(V\) subtracts a multiple of the radial
derivation from an angular one. The proof does not require
the active radial differences to have order at least \(r\).

## 1. The two weighted errors

Suppose \(r<(p+1)/2\). Subtract a common translation from
the log velocity, divide by \(\epsilon^r\), and denote
the resulting diagonal matrix by \(F\). It is integral,
including the isolated entry by the fixed-ratio hypothesis.
Denote its residues by \(f_i\), arranging by the translation
that \(\sum f_i\lambda_i^2=0\). Set
\[
     S=\sum\lambda_i^2,\qquad
             \sigma^2=\sum f_i^2\lambda_i^2/S>0.
\]
The \(f_i\) are constant on the maximal pin clusters,
since any root pinned to order greater than \(r\) has
zero velocity difference in residue. Write \(B\) for
the pin-scale numerator evaluation matrix and use
superscript \(0\) for its reference. Use \(D\) for the
negative pin Laplacian and \(m_i=b_i/\lambda_i\) on
active slots as in the [integral gauge proof](A_STRICT_CHANGE_GAUGE.md).

We keep the two errors in the
[weighted gradient identity](A_STRICT_DEFORM_PIN.md)
instead of discarding them. Define
\[
 {\cal E}_i(F)=u^{-1}
       [\,\operatorname{diag}(B^3F-B^2F B)\,]_i
          -u^{-1}[\,\operatorname{diag}((B^0)^3F-
                       (B^0)^2 F B^0)\,]_i.
\]
The pin jet gives integrality, and by (5) of that
calculation, for constants \(\xi,\eta\),
\[
 \begin{split}
     \overline{\mathcal E}_i(F)
         &=2f_i(D\lambda)_i+2\xi\lambda_i,\\
     \overline{\mathcal E}_i(F^2)
         &=2(f_i^2-\sigma^2)(D\lambda)_i+2\eta\lambda_i.
 \end{split}                                                  \tag{2}
\]
Indeed subtract the \(\lambda^2\)-weighted mean times
the identity weight in each equation to cancel the
\(b\) term. The errors will almost cancel as well.

For \(R=B[B,F]=\epsilon^{p-r}(VB-p(V\log\epsilon)B)\)
the matrices in the weighted formula are \(BR\) and
\(BRF+R(BF-FB)+BFR\) respectively. After subtracting
twice \(F_i\) times the first diagonal, each summand
of the second diagonal has order at least
\[
       p-r+\nu P_{ij}+\nu(F_i-F_j)
                                     \qquad(i\ne j).
\]
The same estimate holds for the reference. For an
active pair let \(t_{ij}=\max(0,\nu(s_i/s_j-1))\)
and \(d_{ij}=p-t_{ij}\). Its pair order is at least
\(\min(2d_{ij},D_*)\). If \(2d_{ij}<D_*\), the velocity
difference has order at least \(t_{ij}-r\), giving
a total at least \(2(p-r)+d_{ij}>D_*\).

All other pairs have order at least \(D_*\), including
those through the isolated slot, so the total again exceeds
\(D_*\). Consequently
\[
   \overline{\mathcal E}_i(F^2)=2f_i\overline{\mathcal E}_i(F),
   \qquad
     (f_i^2+\sigma^2)(D\lambda)_i=(\eta-2 f_i\xi)\lambda_i .
                                                               \tag{3}
\]
Thus on every class of **equal \(f_i\)** among the
active letters, \(D\lambda=-\kappa\lambda\) with
a single coefficient \(\kappa\) on the class, and
\(m_i=a+2\kappa/S\) is constant there. The class
consists either of singleton maximal pins alone,
with \(\kappa=0\), or of nonsingleton maximal pins
alone, with \(\kappa>0\). Indeed strict energy holds on
every nonsingleton, whose coefficient sum is now zero.
A class of the latter kind will be called a positive class.

## 2. Cycle costs through a positive class

Two letters in different classes must have \(t_{ij}\le r\).
Hence across classes the reference has pair order
strictly greater than \(D_*\), and its pin spatial derivatives
also have order greater than \(D_*\). Thus actual pairs
have order exactly \(D_*\) across classes.
The cycle bound of [the integral gauge proof](A_STRICT_CHANGE_GAUGE.md)
applies to these classes too. Indeed its proof only uses
separation strictly below the pin threshold \((p+1)/2\),
containment of the maximal pin clusters, and the existence
of at least two classes. In particular every closed active
walk crossing classes costs at least \(D_*\), by
decomposition into simple cycles.

Fix one positive class \(I\) and a spectator \(l\)
in another class. Write \(m=m_i\) on \(I\). Then
\(2m+m_l\ne0\). To see this, choose a pair \(i,j\)
of opposite coefficient signs on one maximal pin
cluster in \(I\). The product \(V_{ijl}V_{ilj}\)
has order \(2D_*\) and positive leading coefficient by
the three pair products. By reality their sum has
order exactly \(D_*\), giving the assertion.

In the spectator gauge \(B_{li}=1\) for \(i\in I\),
every internal entry is integral by the triangle bound.
Within each maximal pin cluster the entries off the
diagonal are units by the pair products. Between
distinct maximal pin clusters, exactly one direction
on any pair is a unit. Indeed the triangle sum through
\(l\) has order \(D_*\) by \(2m+m_l\ne0\), while the
product of its two orientations costs strictly more
than \(2D_*\). No directed triangle of units can cross
maximal pin clusters since those pair products have
positive order and the triangle sum is \(O(u)\).
Thus the unit directions are uniform between clusters
and put the clusters in a strict linear order.

Group together the slots for which \(2d_{ij}<D_*\).
These equivalence classes within \(I\) are intervals
in this linear order. Otherwise take \(i\) before \(j\)
before \(k\), with \(i,k\) in one such class but \(j\)
outside. Then \(V_{ijk}\) has order \(2d_{ik}<D_*\)
while its reverse has order at least \(2D_*\),
contrary to the sum. Every walk in \(I\) crossing
these intervals and returning costs at least \(D_*\),
since a backward crossing costs at least \(D_*\).

The isolated letter causes no loss in this estimate.
First suppose a closed walk through \(o\) uses more
than one active class. Replace each segment \(i,o,j\)
using
\[
       (d_j-d_o)B_{io}B_{oj}
        =\epsilon^p(\dot B_{ij}-pB_{ij})
                    -\sum_{a\ {\rm active}}B_{ia}B_{aj}(d_j-d_a),
\]
where now \(d=\dot{\log s}\) denotes the **radial**
velocity. The left factor \(d_j-d_o\) is a unit.
Loops at \(o\) are integral. All resulting active walks
cross classes and all scalar factors are integral.

Now suppose all active letters of the walk lie in \(I\).
Decompose at occurrences of \(o\), considering a path
\(o,i,\ldots,j,o\). In this spectator gauge each
\(B_{jo}B_{oi}\) is integral. Indeed in the displayed
radial identity the two-step paths between letters of
\(I\) through an external active slot have nonnegative
order: prepend the edge \(l,j\) and append \(i,l\)
to close such a path, adding just \(D_*\) to its cost
and giving a walk across classes. The derivative term
is estimated before conjugation. The case \(i=j\)
uses the pair estimate directly.

If \(i\ne j\), the active path from \(i\) to \(j\)
costs at least \(\min(D_*,\nu B_{ij})\).
For a forward path endpoint pair this is automatic.
For a backward pair, apply the interval proof at any
threshold \(0<\theta\le D_*\), grouping by
\(2d_{ab}<\theta\). In the proof the forward triangle
would cost less than \(\theta\) and the reverse at
least \(2\theta\). Taking
\(\theta=\min(D_*,2d_{ij})\) now forces a backward
crossing of cost at least \(\theta\). Within one
maximal pin cluster the bound is zero. Therefore the
path through \(o\) costs at least \(D_*\), using
\(\nu V_{oij}>D_*\) from (4) of the first velocity
proof when \(\nu B_{ij}<D_*\).

## 3. The logarithmic derivatives of matrix entries

We need two comparisons of numerator and reference.
First, on a triangle with all \(2d_{ij}<D_*\), each
orientation agrees with its reference modulo order
\(D_*\). This follows by the real interval proof of
[the pinned cycle comparison](A_STRICT_PINNED_CYCLES.md),
§4, including when some \(d_{ij}=0\). Here are the
estimates for the present scale.

The reference triangle has order \(s=d_{ij}+d_{jl}+d_{li}\),
where \(s\ge 2d_{ij}\) for every edge by ultrametricity.
The product of the two orientations agrees with its
reference modulo order \(2s+D_*-\max 2d_{ij}\).
Their sum is \(O(u)\) and the reference sum is zero.
When \(s\ge D_*\), both actual orientations cost at
least \(D_*\) by the product and sum. Otherwise each
agrees up to a common sign with its reference modulo
order \(D_*\), by the quadratic equation for the roots.
Any triangle crossing the threshold intervals already
costs at least \(D_*\) in both orientations by its two
crossing pairs, and so does one through \(o\).
The sum of directed products through a fixed edge
agrees with reference modulo order \(D_*\), using
\(\partial_i P_{ij}\) and the diagonal entries as
in the gauge proof. For a sign reversal choose a
shortest participating edge in the real order. Every
reversed third vertex on that edge lies outside its
interval. The reference oriented products there have
one sign, so the lowest-order discrepancies cannot
sum to zero. This proves the comparison.

For a cycle inside a threshold interval, split on
any chord by induction. Each smaller cycle has
order at least twice the chord order \(d_{ij}\),
by the reference formula and the comparison already
proved for that cycle. Dividing their product by
\(P_{ij}\) thus preserves agreement modulo order
\(D_*\), including the error of the divisor. With
§2 this proves that **every closed walk meeting \(I\)**
agrees with reference modulo order \(D_*\). Indeed,
a walk wholly within \(I\) and one threshold interval
can be decomposed into simple cycles. For a walk
leaving the interval the preceding estimates apply
directly, and its reference cost is also at least
\(D_*\) by the two crossings. Diagonal loops agree
to the same precision.

For \(i,j\) on one maximal pin cluster in \(I\) use
\(T=\epsilon^{-p}\log(s_j/s_i)\). The exact transport
\(\exp(T B)e_i=e_j\) in the original basis gives
\[
       B_{ij}= B_{ij}\exp(TB)_{ji}.
\]
Each term on the right is a closed walk through \(I\).
The sums converge by the integral gauge and nilpotent
reduction of the full matrix, also for the reference,
or directly from the evaluation exponentials.
Choose all local powers consistently at neighboring
letters. We obtain
\[
                  B_{ij}-B^0_{ij}=O(u)
               \quad\text{on every maximal pin in }I.        \tag{4}
\]
This is stronger than the gauge unit conclusion.

## 4. Canceling the residual derivative error

We show \(\overline{\mathcal E}_i(F)=0\) for \(i\in I\).
If \(r<1\), this follows at once from the order \(p-r>D_*\)
in the matrix identity for \(R\). Suppose \(1\le r<(p+1)/2\)
and write \(b_*=r-1<D_*/2\).
On the pairs with \(2d_{ij}\le b_*\), define
\[
          a_{ij}=V\log(B_{ij}/B^0_{ij}) .
\]
Here and below these symbols denote logarithmic
derivatives, which are integral by valuation preservation.
From the pair and triangle comparisons,
\[
  a_{ij}+a_{ji}=O(\epsilon^{D_*-2d_{ij}}),\qquad
  a_{ij}+a_{jl}+a_{li}=O(\epsilon^{D_*-s})
\]
for triangles with all three pairs in this range. In
particular (4) gives \(a_{ij}=O(u)\) on the maximal
pin pairs.

Apart from the factor \(\epsilon^{p-r}/u\) of order
\(-b_*\), the error \({\cal E}_i(F)\) is, modulo order
strictly greater than \(b_*\),
\[
                \sum_{2d_{ij}\le b_*} P^0_{ij} a_{ji}.
                                                               \tag{5}
\]
This is the diagonal formula with \(BR\). Replacing a
pair by its reference costs at least \(D_*\), and the
diagonal term has the same error by the jet and valuation
preservation. All other pairs have order above \(b_*\).

If a summand in (5) has order at most \(b_*\), take
the smallest such order \(b'\) among all slots of \(I\),
then the largest \(U=d_{ij}\) attaining that order.
We have \(U>0\) by (4). Group the slots by \(d_{ij}\le U\),
and inside each group take children by \(d_{ij}<U\).
The coefficients of \(a_{ij}\) at order \(b'-2U\)
are differences of potentials constant on each child.
Indeed lower coefficients vanish, and on internal
child edges this coefficient vanishes too by minimality.
At this order the displayed pair and triangle errors
are negligible since \(D_*-3U>b'-2U\). The antisymmetry
and triangle equations give exactly the difference rule.

The order-\(b'\) coefficient of (5) sums to zero
over each child. For \(b'<b_*\) it vanishes at each
slot by integrality. For \(b'=b_*\) use (2): each child
is a union of whole maximal pin clusters and each such
cluster has zero coefficient sum. Internal child edges
cancel by antisymmetry to the required order. External
edges of \(d_{ij}>U\) have higher order by maximality.
Thus at the children we get a graph Laplace equation
for the potentials, whose weights between distinct
children have the same strict sign by the leading
coefficients of \(P^0_{ij}\). They are negative since
these ratios tend to one. Over a real field this
forces all potentials equal, a contradiction.

## 5. Variance

Thus both residues in (2) vanish on every positive
class. On each such class,
\[
         \xi=\kappa f_i,\qquad
         \eta=\kappa(f_i^2-\sigma^2).
\]
If \(\xi=0\), all positive classes have \(f_i=0\)
and \(\eta<0\). But a singleton would give
\(\eta=0\) by (3), and there must be some nonzero
\(f_i\). Thus \(\xi\ne0\). Every positive class then
has the same nonzero value \(x=f_i\). Indeed all
have the sign of \(\xi\), and
\(x-\sigma^2/x=\eta/\xi\) is strictly increasing
on each sign. Equation (3) gives a common value \(y\)
on the singletons. Both kinds must occur by the
weighted mean zero, so \(xy=-\sigma^2\) by the
second moment. But the singleton equation reads
\(2y=\eta/\xi=x-\sigma^2/x=x+y\),
impossible. This proves (1).

The proof uses the strict inequality in (1) in the
argument by contradiction. At equality, pin pairs across
the velocity classes can cancel at the threshold,
and the cycle argument using a spectator in another
velocity class requires further justification.
