# Independent E7 projection check

I checked the counts and the isolated A5 differential test in
[the projection proof](E7_ALL_LOCAL_PROJECTION.md). This check
uses the path inequalities and the rectangular and two-label
obstructions as inputs. Its role is to verify the passage
from those tests to the remaining moment list.

The [checker](tools/check_e7_all_local_projection_review.py)
shares the diagram and exact path-budget routines of the
[D audit](E7_ALL_LOCAL_D_REVIEW.md). It constructs the direct
nodes again and traverses the orbit in **twice simple-root
coordinates**. Starting with the columns of the positive
support \(S\), it follows all reflections at positive labels
of their sum. Every orbit point is reachable by reversing
the usual dominant-chamber algorithm. Equal sums identify
equal tuples since the stabilizer of the initial sum fixes
each column. Every such move decreases the entries of the
reflected row weakly, column by column. Indeed the pulled-back
simple root is positive since its pairing with the sum is
positive. Hence an outside row already nonpositive in every
column can be pruned with all its descendants.

Keeping the \(J\)-dominant tuples, use outside rows \(B,E\)
as in §1 of that proof. Discard a row equal to its initial
row, as \(c<1\), and discard tuples with a nonzero cross-ratio
equation of one sign in all its coefficients. Compute the
polynomial gcd of **all** full-column minors of \(B-tE\) for
each retained tuple. It is nonzero in each test, even for the
two-label tests where \(E\) need not have full column rank.
Take its rational roots \(0<c<1\) and test the complete
nullspace for a positive vector. The checker verifies
nullity one after the one-sign exclusions. SymPy's nullspace
basis here has the free coordinate one.

This recovers 62 rectangle rows, 37 with a multiple or interior
direct attachment, 28 distinct projections for these, and
15 rows admitting a nonvertex projection. There is one
three-factor attachment at \(16@23567\), node 4, with two
inactive singletons. Its projection is \(16@567\) and has
no nonvertex solution. Thus no two-factor vanishing test
is applied to this triple. After the smooth-end and height
tests the 11 remaining normalized moment tuples, with
repetitions across rows, agree exactly with §3. For
\(57@4567,\ 57@14567,\ 157@4567\), applying the bound of
two strict drops on the retained chain gives no nonvertex
solution. This verifies the separate two-label projection.

Finally the checker reconstructs the A5 Weyl transport by
reflecting at the last negative label, generates positive
roots by successive additions of simple roots, and recomputes
the two-function rank on the identity angular slice. With
\(Z=J^{-1}l\), set
\[
 Q=J^{-1}\left(\sum_r t_r(r^tZ)rr^t\right)J^{-1}.
\]
Right multiplication by \(J^{-1}\) and two row sign changes
give the four rows \(Z^t,l^tQ,a^tQ,b^t\). They have rank
four, with \(l^tZ=0\) and \(a^tZ\ne0\). The isolated order
is one and the remaining cost is \((6+8-6)/10=4/5\), as
required. None of these calculations tests an exposed
height larger than the selected one.

~~~sh
python -B tools/check_e7_all_local_projection_review.py
~~~

## An independent A5 exclusion by the repeated letter

There is a second obstruction in \(16@24567\) which avoids
the finiteness theorem and the moving differential test.
Orient the chain in order \(7,6,5,4,2\). The rectangle
has two rows of size \(d\), with the inactive node 3
attaching at position four. The projected Dynkin moment
in this order is \(d(0,0,2,4,2)\). Lifting to a GL moment
of total size \(2d\) gives
\[
                        d(3,3,3,1,-3,-5).
\]
The arrival lemma applies since the costs are 1 and \(4/5\).
There is no extra block adjacent to the arrival. Thus the
[criterion of §17](E7_ALL_LOCAL.md) for \(N=k+2=6\) excludes
six or five distinct letter values. There must be at least
four since distinct moments require distinct values. Hence
the three letters with moment \(3d\) coincide, and each of
the other three occurs once.

Scale the repeated letter to 1 and put \(u=3d\). In the
notation of [the two-row calculation](E7_ALL_LOCAL_INTERIOR.md),
let \(i,j\) be two of its positions. Then \(M_i=M_j\)
and \(\partial_{ii}P=2\partial_{ij}P\). Ordinary second
derivatives of \(\log H\) are \(-u\) on this diagonal
and zero off the diagonal by logarithmic flatness. Thus
\[
 -u=\partial_{ii}\log H-2\partial_{ij}\log H
       =\operatorname{tr}(M_i^2)=u^2+2b_i .
\]
The reciprocal matrix argument on four distinct positions
gives \(F_j(X)=Q(X)/Q(x_j)\) at all positions. In particular
we may take \(Q=F_i\), now explicitly
\[
           Q(X)=1-u(X-1)+\tfrac12u(u+1)(X-1)^2.
\]
The letter \(x\) of any other moment \(r\) obeys
\(xQ'(x)+rQ(x)=0\). The coefficients in descending powers
of \(X\) are
\[
   \tfrac12(r+2)u(u+1),\quad -(r+1)u(u+2),\quad
   \tfrac12r(u+1)(u+2),
\]
and the discriminant is
\[
                 u(u+2)\,[u(u+2)-r(r+2)] .
\]
For \(r=d,-3d\) the discriminants are positive and the roots
are positive real by the coefficient signs. For \(r=-5d\)
the bracket is \(-16d(d-1)\).

In fact the remaining letter must be real too. In the
[traced rectangular identity](E7_ALL_RECTANGLE.md), §3,
applied to a letter 1 of moment \(u\), the sole potentially
nonreal term is \((u+5d)/(1-x)\) from that last letter.
Its numerator is nonzero. Thus \(x\) is real, forcing
\(d=1\) by the discriminant. The double root then equals
\(5/3>0\). All letters are positive, whereas on the positive
torus the logarithmic Hessian of the noncentral rectangle
is a covariance matrix with strictly positive variance
in some direction. This contradiction rules out the A5 row
directly.

## A shorter obstruction for any far attachment

For a two-row character on \(N\) letters and \(2\le k\le N-2\),
the criterion of [§17](E7_ALL_LOCAL.md) actually applies with
\[
             \#\{\text{distinct letters}\}
                       \ \ge\ \max\bigl(4,\min(k+2,N-k+1)\bigr).
\]
In particular the A5 exclusion follows already from the four
distinct moment values. This proof needs no collision identity.

Indeed at four or more distinct letters the reciprocal argument
there gives a common \(Q(X)=q_0+q_1X+q_2X^2\). At a stationary
zero the polynomial
\[
                (q_1+q_2X)E_k(X)+c_0
\]
vanishes at every letter, for a constant \(c_0\). The degree
bound \(k+1\) gives the first threshold \(k+2\). To obtain
the second threshold, let \(P(X)=\prod_i(X-x_i)\), retaining
all multiplicities, and \(a=N-k\ge2\). Write \(B(X)\) for
the remainder of \(P(X)\) modulo \(X^a\). Then
\[
                (-1)^kX^a E_k(X)=P(X)-B(X)
\]
by the elementary symmetric coefficients. At each letter
we therefore have
\[
             -(q_1+q_2X)B(X)+(-1)^k c_0 X^a=0 .
\]
This last polynomial has degree at most \(a\), so \(a+1\)
distinct values make it zero identically. Its two lowest
coefficients give \(q_1=q_2=0\), since \(B(0)=P(0)\ne0\).
The same conclusion follows from the two highest coefficients
at the first threshold. Thus \(Q\) is constant, forcing
all moments to vanish in contradiction to positive total
degree. This includes the \(N=6,\ k=4\) test above and
does not require the moment to be real.
