# A strict exchange bound for products of root differences

This is a project deduction for the real moving family of
[the rank argument](A_WALL_RANK_TWO.md), \(n\ge5,\ H>A\).
There is **no bound on the number of odd Dynkin labels**.
We require the indicated product structure on the exposed
face and a strict valuation inequality. This covers one or
several vanishing blocks. The inequality uses contact orders of the actual Puiseux point.

## Statement

Order the growth blocks by decreasing growth. An **active**
block is a block with zero Schur value at its initial letters.
Assume every active block has all its shifted Weyl exponent
gaps even. The other blocks need only be nonvanishing at
their initial letters.

In each active block take every pair \(e=(i,j)\) whose
initial letters are opposite. Associate the root
\(\ell_e=X_i-X_j\) and the contact order
\[
               p_e=\nu(1+s_i/s_j)>0 .
\]
Allow infinity for a ratio identically \(-1\). Combine
these lists over **all** active blocks. There are at least
three pairs in the case of interest, since the rank proof
already excludes face multiplicities zero, one and two.
For any sublist \(B\) let \(T(B)\) be the sum after removing
its two largest members, or zero for lists of size at most
two. Write \(T\) for the full list's value. At most two
orders can be infinite, as proved below.

For each adjacent cut \(j\) let \(d_j>0\) be the difference
of the two growth values times the gap between consecutive
assigned shifted exponents across that cut. Use the whole
ordered Weyl list, without subtracting the Weyl vector from
its gaps. Let \(B_j\) be the list left after removing the
pairs in the two blocks touching that cut.

**Theorem.** No real moving competitor with the actual
target and kernel equations can satisfy
\[
            d_j>T-T(B_j)
                  \quad\text{at every cut touching
                                  an active block}.           \tag{1}
\]
In particular the first exchange cost \(D\) among those
cuts must satisfy \(D\le T\). For one active block this
says \(D\le\sum_{a\ge3}p_{(a)}\), with orders sorted from
largest to smallest. For several blocks (1) retains the
cost of all untouched products.

## 1. Factorization and the first Hessian

In an active block every shifted exponent is congruent
to the others modulo two. Factoring the common power
in the Weyl alternant and dividing the remaining
Vandermonde in the squares by the usual Vandermonde
expresses the quotient as a monomial times
\(\prod_{i<j}(s_i+s_j)\) times a Schur polynomial in
the squared letters. The latter is positive on real
nonzero squares. This identity is polynomial after
a monomial shift and so includes confluent letters.
The ratios of effective real letters suffice, by using
a common scalar in each block. Thus the only vanishing
factors are the indicated pairs. More generally the
same proof works whenever the active block quotient
has exactly such a local product times a unit.

The graph of the pairs is a disjoint union of complete
bipartite graphs, grouped by absolute initial letter
within each block. Any three distinct edges give
independent root forms since they have no cycle.
For each infinite order the corresponding root kills
every angular log velocity. Those velocities have rank
\(r-2\) in dimension \(r=n-1\), by the moving target
differential. Thus at most two orders are infinite.

After height normalization, the terms leaving the
active exponent assignments unchanged are a spatial
unit times the original active factors, since the
unchanged leading exterior factors are nonzero.
As in [the transfer proof](A_WALL_TRANSFER.md), §3,
the denominator after within-block cancellation contributes
only a unit. At the moving point in spatial coordinates
\(X\) we therefore have for this portion of the potential
\[
       U(X)\prod_e (a_e+\ell_e(X)),\qquad
                          a_e=\log(-s_i/s_j).
\]
Here \(a_e\) has order \(p_e\), with \(a_e=0\) allowed,
and \(U\) is integral with nonzero reduction at zero.
Indeed the exponential difference divided by its log
increment is a unit. The valuations of terms in the
Hessian are at least \(T\). Equality requires hitting
two different factors with the two largest orders.
Differentiating the unit cannot contribute at that order.

The Hessian coefficient at \(T\) cannot kill a vector
avoiding all the root walls. To see this let \(c_e\)
be the initial coefficient of each finite \(a_e\).

* With two infinite orders the coefficient is a nonzero
  multiple of the symmetrized product of the two roots,
  whose kernel kills both.
* With a unique largest order at edge \(e_0\), finite
  or infinite, put \(b=p_{(2)}\). The coefficient is
  a nonzero multiple of
  \[
        \ell_{e_0}\otimes u+u\otimes\ell_{e_0},\qquad
                         u=\sum_{p_e=b}\ell_e/c_e .
  \]
  The coefficient of the centered log displacement at
  order \(b\) pairs to zero with \(\ell_{e_0}\) and to
  the strictly positive count of those edges with \(u\).
  Thus the two forms are independent and the kernel kills
  \(\ell_{e_0}\).
* Otherwise the largest order \(p\) is finite and attained
  \(k\ge2\) times. Put \(f_e=\ell_e/c_e\) on those edges
  and \(u=\sum f_e\). Up to nonzero scalar the coefficient
  is \(u\otimes u-\sum f_e\otimes f_e\). The centered
  log displacement coefficient at order \(p\) pairs
  to one with every \(f_e\). Pairing a kernel vector
  \(v\) against it gives \((k-1)u(v)=0\). The quadratic
  equation on \(v\) then gives \(\sum f_e(v)^2=0\).
  Reality forces every \(f_e(v)=0\).

The displacement coefficients used here are taken after
removing the growth and initial units, so differences of
the resulting log series give precisely the \(a_e\).
In particular a unique largest order must be handled
separately from tied orders. The formal estimate using
twice the largest order would miss the first nonzero
matrix in the unique case.

## 2. The cut estimate

For each other split of the Weyl numerator into block
minors, let \(J\) be the cuts whose prefix exponent
set differs from the ordered split. Its height loss
is at least \(\sum_{j\in J}d_j\), by summation by parts
of the prefix deficits. The least positive deficit
at a cut is its shifted exponent gap. An active block
whose exponent set has changed touches a cut in \(J\),
since its set is the difference of two consecutive
prefix sets. Hence all pair factors in
\(B_*=\bigcap_{j\in J}B_j\) remain, and the corresponding
Hessian has order at least
\[
                        \sum_{j\in J}d_j+T(B_*).
\]
Here lists are indexed by their edges, retaining
multiplicities. This estimate requires no nonvanishing
assumption on any changed minor.

Removing the union of several sets of edges loses at
most the sum of the individual losses in \(T\). Indeed
express \(T(B)\) as the integral for \(t\ge0\) of
\(\max(0,\#\{e\in B:p_e>t\}-2)\). This is a finite
sum of rectangle areas also with up to two infinite
orders. At fixed \(t\) the loss from removal is the
number of removed edges above threshold capped by the
initial nonnegative integrand. Counts and their capped
losses are subadditive under union. Thus
\[
                 T-T(B_*)\le\sum_{j\in J}(T-T(B_j)).
\]
By (1) every split changing an active assignment
contributes strictly later than \(T\). The actual
kernel equation therefore requires the matrix of §1
to kill the marked normal \(v\), which avoids every
root wall. This proves the theorem.

## 3. A second bound by scaling the full alternant

There is another sufficient condition for exclusion,
useful for larger clusters. Let \(p=p_{(3)}\), finite
even if two ratios are exactly \(-1\). For an active block
\(I\) set
\[
    w_I=\max_{i\in I}\sum_{j\in I\setminus\{i\}}
        \min\{p,\nu(1-(s_i/s_j)^2)\}\le (|I|-1)p .
\]
Then no such competitor can satisfy
\[
   d_j>\sum_{\substack{I\ \mathrm{active}\\
                        I\ \mathrm{touches\ cut}\ j}} w_I
                  \quad\text{at every cut touching
                  an active block}.                         \tag{2}
\]
The two tests are separate. Each uses its respective
inequality over the full list of cuts.

Indeed, in the spatial Taylor series substitute
\(\epsilon^p X\) with \(X\) an indeterminate vector in
the sum-zero space. First work over the rational function
field in its \(r\) independent coordinates. The valuation
is the first order with nonzero coefficient as a rational
function, i.e. the Gauss valuation on polynomial numerators
and denominators, extended to the series. Since \(p>0\),
the exponentials have polynomial coefficients of finite
degree at each order. For each normalized block letter
\(u_i\) the moved value is \(U_i=u_i\exp(\epsilon^p X_i)\).
Every difference \(U_i-U_j\) and sum \(U_i+U_j\) has
order the minimum of \(p\) and its order at the center.
The linear term in \(X_i-X_j\) at a tied order cannot be
canceled by a scalar. At most one of the sum or difference
has positive order, so that order is precisely the pair
cost in \(w_I\). In particular the sum of the clipped
opposite-contact orders is \(T+2p\).

In a changed assignment let \(k_I\) rows be new in the
active block \(I\). Expand its alternant by these rows
before specialization. Each summand selects \(k_I\)
columns. The minor on the other columns still has
one exponent parity, so its determinant contains the
Vandermonde of their squared letters. Cancel the usual
Vandermonde on those columns. The residual quotient
there is integral by the Schur identity. The selected
minor is integral too, as all letters after the growth
shift are units. Relative to the original clipped
opposite-contact sum in this block, the only possible
losses are therefore

* the opposite sums incident to selected columns that
  were dropped, and
* the orders of the denominator differences incident
  to selected columns that were not canceled.

These costs are disjoint on each pair. Their total is
bounded by \(k_I w_I\), counting pairs with two selected
ends at most twice in this upper bound. All inactive
block quotients are integral by ordinary Vandermonde
division.

Let \(k_j\) be the number of entries replaced in the
high-side prefix at cut \(j\), so the split's loss in
height is at least \(\sum_j k_j d_j\). Every new row in
\(I\) is counted at one of the adjacent cuts, since it
came from the higher or the lower side. Thus
\(k_I\le\sum_{j\text{ touching }I}k_j\).
For a split changing an active set, (2) gives Gauss order
at least
\[
      T+2p+\sum_j k_j d_j-\sum_{I\ \mathrm{active}}k_I w_I
                         >T+2p .
\]
Return to individual spatial Taylor coefficients
only after combining the minor expansion into its
regular alternant quotient. Every coefficient of
\(\epsilon\) in the resulting scaled expression is a
polynomial in \(X\), so the Gauss bound forces each
coefficient of \(X\)-degree two to vanish through order
\(T+2p\). Undoing the spatial scaling gives Hessian order
strictly greater than \(T\). Section 1 again yields the
contradiction.

For example a single staircase block with two clusters
of size three and all opposite contacts of order \(p\)
has \(T=7p\) and \(w_I\le5p\), so \(D\le5p\).
At equality a changed minor can no longer be discarded
from the order estimate. Neither test asserts that an
equal or earlier exchange produces a competing inverse.

## Exact controls

Run `sage -python tools/check_a_wall_products.py` from this
directory. The script forms 100 product Hessians directly,
including 5 with one infinite order and 15 with two.
It checks the initial matrix order and whether its row
space contains the roots of largest order. It verifies
56,320 cut-loss inequalities. For 56 altered alternants
it differentiates numerator and denominator determinants
on the original letters over \(\mathbb Z[t]\), independently
of the scaled Gauss proof. It tests the value, first
derivative and second derivative bounds. The Hessian
bound is attained 23 times. In 40 tests some same-sign
contacts are deeper than the scale \(p\). These checks
test the order estimates, without assuming that the
chosen letter series lie over the marked critical target.
