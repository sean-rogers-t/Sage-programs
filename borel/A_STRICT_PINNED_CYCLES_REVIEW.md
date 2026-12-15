# Independent review of the pinned-cycle estimate

This is a mathematical audit of
[the primary degree argument](A_STRICT_PINNED_CYCLES.md).
We also remove the possible zero coordinate from the
odd-denominator small-scalar exclusion, under the varying-arc
hypothesis. The argument concerns a primary contact, with
the two sets of scale assumptions in that note. It does not
establish those assumptions in the outstanding purely radial
case.

## Scale, denominators and small costs

The estimates for \(p>0\) use nonzero **real** pin distances.
In the unprojected case, the term \(\kappa G\) in the differentiated
radial equation is bounded at the center, which suffices since
\(c\ge1\). In the projected case the same term is \(O(\epsilon)\).
The other terms on that side are bounded below in order by
\(1-2c\) using the rescaled first and second derivatives of the
projected or full gradient. The order \(-2p\) term on the drift
side has a nonzero pairing with \(\lambda\) by the sum of squares
with a common sign. It is perpendicular to the radial order
vector \(w\), so the projection cannot kill it when
\(\lambda\cdot w\ne0\). This verifies \(c-p\ge1/2\) when a
pin is present. The induction for the pure radial corrections is
also obtained independently in the
[interpolation proof](A_STRICT_CONTACT_ARITHMETIC.md).

For the reference matrix write
\(V_i=\prod_{l\ne i}(s_i-s_l)\). In the interpolation basis
the off-diagonal entry before the extra gauge is
\[
  \epsilon^c\,\frac{s_i^{(n-1)/2}}{s_j^{(n-1)/2}}
                 \frac{s_j V_j}{(s_j-s_i)V_i}.
\]
Indeed it is the derivative in the evaluation variable at
\(s_j\) of the cardinal polynomial at \(s_i\), adjusted for
the common power of each evaluation column. Conjugating by
the diagonal \(s_i^{(n-2)/2}/V_i\), inverse on the left,
gives the stated skew off-diagonal entries. The cost within
a tied cluster is \(c-\nu(s_i/s_j-1)\); if a third point
has different growth, the two legs through it already cost
at least \(2c\). The strict triangle inequality and the
clique property below any threshold at most \(c\) follow.
All these gauges preserve closed products and the column
determinant.

In the regime \(c<1/2\) the cost comparison for the induction
can be written
\[
          \min(hc,D)\ \ge\ (h/j)\min(jc,D),
                 \qquad 0\le h\le j .
\]
It is strict for \(0<h<j\) when \(jc>D\). Thus the shorter
cycles covering \(j\) or \(2j\) edges give precisely the needed
bounds in either repartition. At \(j=n\) one has \(nc>D\)
already at \(c=1/3\), since \(n\ge5\). In the trace expansion
every walk except the possible simple Hamiltonian has cost
strictly larger than \(D\). This proves the terminal exclusion
including at the endpoint \(c=1/3\).

## Signed triangles and larger cycles

Let \(t\ge1/2,\ D=1+t,\ d_2=\min(2t,D)\).
The key inequalities are
\(d_2+1/2\ge D\), \(d_2+1>D\) and \(d_2/2\le c\).
For a triple with at least one non-low edge there are at
least two such edges. The product of the three pair costs
in the sense of adding their orders has order at least
\(2d_2+1\ge 2D\). Since the sum of the oriented terms has
order at least \(D\), each has that order or higher.

For an entirely low triple with reference cost \(m<D\),
the two largest edge costs coincide, so
\(m-2\max u\ge1/2\). The pair comparison gives discrepancy
in the product of the two triangle terms of order at least
\(2m+d_2-2\max u\ge m+D\). Together with the sum comparison,
this says \(T^2-(T^0)^2\) has order at least \(m+D\).
Since \(m<D\) it determines \(T\) modulo that sign at order
\(D\). For \(m\ge D\) the sum and product suffice directly.

The orientation check uses more than the squarefree logarithmic
coefficient. In matrix notation
\(\partial_i B=B^2 E_{ii}-B E_{ii} B\), with \(E_{ii}\)
the diagonal coordinate matrix. Hence
\[
 \partial_i (B_{ij} B_{ji})
   = B_{ij}(B^2)_{ji}-2 B_{ii} B_{ij} B_{ji}
   = (B_{jj}-B_{ii})p_{ij}+\sum_{k\ne i,j}T_{ijk}.
\]
The left side is the negative mixed repeated derivative
\(-\partial_i^2\partial_j\log W_B\). Orders \(t+1\) and
\(d_2+1/2\) control the product discrepancy. Thus the sum of
the oriented errors on a directed edge vanishes through all
orders below \(D\). In a shortest index interval among triples
with a reversed sign, every third letter contributing a
reversal lies outside the interval. All are in the same
real near-equal cluster. Their oriented reference products
have one sign, so no cancellation is possible. This step
would not follow for general complex letters.

For a low chord, each split cycle has reference and actual
cost strictly greater than twice the chord cost by the strict
triangle inequality and comparison through orders below
\(D\). Hence numerator errors in the division formula are
strictly above \(D+2u\). On either path around the cycle
relative to the chord there must be an edge of cost at
least \(u\), since a path of smaller edges would put the
endpoints in a clique of edges strictly below \(u\).
Each path has an extra edge of cost at least \(1/2\).
The reference product of the full cycle therefore has cost
at least \(2u+1\), proving the denominator-error bound.

Without a low chord, the low edges on the vertex set form
a matching. In particular any four-or-more cycle there uses
at least two non-low edges and has reference cost at least
\(d_2+1>D\). To verify uniqueness at cost at most \(D\),
fix a least Hamiltonian and suppose a different one also
has such cost. The reverse fails by the pair-product bound.
A nonreverse second order uses a chord of the first. Remove
it with the return path of the first, of cost at least \(D\)
by induction. If the remainder consists only of pairs then
the unreversed path remaining from the first must use reversed
arrows from the second. The latter has extra arrows which
would have to pair among themselves, contrary to simplicity
of the second Hamiltonian. Otherwise a Hamiltonian or a
shorter cycle of length at least three occurs with additional
positive-cost edges, giving the strict contradiction. The
signed sum then gives the claimed bound on the only possible
minimum.

For total degree at least five, errors in products of at least
two cycles have order strictly above \(D\). After replacing
a loop there are at least four remaining edges of cost at
least \(\min(2,D)>1\) in total. After replacing a pair,
three remaining edges cost at least \(3/2\). For a longer
cycle the remaining cost is positive. Thus in degree \(n\)
the trace difference could have an order-\(D\) term only
from the unique exceptional Hamiltonian, counted \(n\) times.
The eigenvalue estimate excludes it. The exponential of
the logarithmic ratio inherits the bound, since products of
two or more positive degrees adding to at least \(n\) have
order strictly greater than \(D\) from
\(\min(jt,D)\) and \(nt>D\).

## The small-scalar argument

For \(0\le t<1/2\) write \(B=R+J\) as in the rank-one
argument. The normalization on the unit submatrix follows
from the pair and triangle estimates, because after division
by the leading \(\epsilon^{3t}\) the two triangle roots have
sum agreement of order \(1-2t\) and product agreement of
the same order. The repeated limiting root gives each root
accuracy at least \(1/2-t\). If an omitted index \(h\) occurs,
the triangle sum through it has order at least \(1+t\) and
the product of opposite orientations has order at least
\(2+2t\). Thus each such triangle has order at least \(1+t\).
Removing its edge between two unit indices gives
\(\nu B_{ih}+\nu B_{hj}\ge1\); the pair case gives this for
\(i=j\) too. The diagonal gauge balancing that row and column
therefore exists.

In a word of nonzero determinant contribution involving \(a\)
copies of \(R\), at least \(a-1\) copies of \(J\) are needed
because \(R^2=0\) and at most one column can start on the
left with \(R\). At total degree at least five with only two
\(J\)'s one must have exactly three \(R\)'s. Two \(R\)'s in
one column give an \(RJR\) at this cost, which improves
the order via \(\operatorname{tr}(RJ)\). Three distinct
columns force two proportional \(JR\) columns. The degree
four estimate for \(t>0\) follows as in the main proof.
The denominator terms cannot change these degree bounds
at the order used. In the product of the denominator with
the original constant-plus-linear ratio, a degree at least
five contribution from the linear part costs at least
\(2+t>D\), and the degree four version costs at least
\(3/2+t>D\).

## Removing the possible zero coordinate for odd denominators

Here assume hypothesis 1 of the main proof, \(t=0\), with
a varying Puiseux arc and \(w\ne0\) as above. Assume the data
including \(c\) have orders with odd denominators before the
balancing of the omitted index. We show \(\deg P\le2\) even
if \(\lambda\) has a zero coordinate. This is an additional
deduction. No odd-denominator hypothesis was used for the
general degree estimate.

As in the main proof the active block of \(J\) has orders
strictly above \(1/2\), since the gauge there is determined
by the pair and triangle data with no square roots. Also
\(J_{hh}\) has order strictly above \(1/2\) by the first
derivative comparison and the same parity. If there is no
omitted coordinate the conclusion follows immediately.
Otherwise write the residue matrices in the balanced gauge as
\[
 R_0=\begin{pmatrix}u l^t&0\\0&0\end{pmatrix},\qquad
 M=\operatorname{res}(\epsilon^{-1/2}J)
       =\begin{pmatrix}0&a\\b^t&0\end{pmatrix},
\]
where \(u\) is the vector of ones on the active set,
\(l_i\ne0,\ \sum l_i=0\). Put \(\beta=b^tu\).
The eigenvalue orders in \(\operatorname{tr} B^3\), together
with \(R^2=0\), give
\(\operatorname{tr}(R_0 M^2)=\beta\, l^ta=0\).

At degree four and order one there can only be two \(R\)'s
and two \(J\)'s. We may thus compute the coefficient by taking
\(B=R_0+sM\) and extracting \(s^2\) in degree four. If
\(\beta=0\) then \(MR_0=0\), so any \(R_0\) must occur
leftmost in its column or give a zero word. Two such columns
are proportional. Otherwise \(l^t a=0\) and \(R_0 M=0\).

For this last case let \(D_X\) be diagonal with entries
the active variables \(X_i\). The four blocks in the matrix
of exponential columns through order two in \(s\) are
\[
 \begin{pmatrix}
 I+u l^t D_X+s^2 a(b^t D_X^2/2+\beta l^tD_X^3/6)
       & s a X_h\\
 s(b^t D_X+\beta l^t D_X^2/2)&
       1+s^2 b^t a X_h^2/2
 \end{pmatrix}.
\]
Indeed any surviving word with \(R_0\) ends on the right
with it. Expand the Schur complement of the last diagonal
entry and apply the determinant formula for two rank-one
updates. The degree-four term of order \(s^2\) is
\[
  H_4=\frac{\beta}{6}
          \left[
             L\sum_i d_i Y_i^3-D\sum_i l_i Y_i^3
          \right],
  \quad
   Y_i=X_i-X_h,\quad d_i=a_i l_i,\quad
   L=\sum_i l_i Y_i,\quad D=\sum_i d_i Y_i.
\]
One can set \(X_h=0\) from the start for the quartic
coefficient, since the determinant changes under common
translation by \(\exp(X_h\operatorname{tr} B)\) and
\(\operatorname{tr}(R_0+sM)=0\). Division by the reference
denominator cannot contribute in degree four at this order.

Finally \(\partial_w H_4=0\). In fact the quartic potential
is proportional to the unnormalized degree-four term of
\(g(\epsilon^c X)\) at order \(1+c\). The degree-three part
of \(G(\epsilon^c X)\) differentiated along
\(-\dot{\log s}\) has order at least \(1+c\), by the same
radial derivative identity as in the interpolation proof
since the degree-two part already has order at least one.
This kills the \(w\)-derivative of the gradient of \(H_4\),
hence the derivative of \(H_4\) itself by homogeneity.
The optional fixed translation of the source does not
change \(w\) or these estimates.

Comparing \(Y_iY_j^2\) for \(i\ne j\) in \(\partial_w H_4\)
gives
\[
              (l_i d_j-d_i l_j)(w_j-w_h)=0.
\]
If \(d\) is not proportional to \(l\), for every \(j\)
there is an \(i\) making the first factor nonzero. Then all
\(w_j=w_h\), impossible for a nonzero sum-zero \(w\).
Thus the quartic vanishes, proving the improvement.

[Exact controls](tools/check_a_strict_contact_rankone.py)
extract the quartic independently by Newton's determinant
identities at five scalar interpolation nodes. They include
one symbolic full-rank gradient check and 24 exact substitutions
covering both choices of the vanishing factor of
\(\beta\,l^t a\). These tests check the formula; the radial
argument is needed to force its vanishing on actual arcs.
