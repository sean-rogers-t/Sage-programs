# A two-row obstruction at every attachment, and the E7 interior case

Use the equal-height setting of [the contact proof](E7_ALL_LOCAL.md)
and [the arrival lemma](E7_ALL_RECTANGLE.md), §4. We give
a project deduction on Schur characters using the Jacobi–Trudi
formula. In E7 it excludes the outstanding interior attachment
\(137@1345\) including all letter collisions. A separate budget
test excludes every exposed A-chain with three or more positive
labels. Neither conclusion treats greater height.

## 1. A two-row theorem

Let \(N\ge4,\ A>B>0\) be integers and
\(\mu=(A,B,0,\ldots,0)\). At nonzero complex letters let
\(H=s_\mu\ne0\) have zero log Hessian and log moment a
vertex, ordered to be \(\mu\) by a permutation. Then
for every \(1\le k<N\) the function
\[
               e_k-\frac{s_{\mu+(1^k)}}{H}                      \tag{1}
\]
cannot have a stationary zero there. All derivatives in
the hypotheses are in log letters. It suffices to have
these conditions on the determinant-one torus with the
corresponding projected moment, by homogeneity of \(H\)
and (1). The theorem permits repeated letters.

Let \(h_i\) be the complete functions, zero at negative
indices. Put
\[
 V_j=\begin{pmatrix}h_{A+j}\\h_{B-1+j}\end{pmatrix},\qquad
 P=(V_0,V_1),\qquad H=\det P .
\]
For ordinary derivatives \(\partial_i\), set
\[
 M_i=P^{-1}\partial_iP
   =\begin{pmatrix} a_i&1+x_i a_i\\ b_i&x_i b_i\end{pmatrix},
 \qquad u_i=\operatorname{tr} M_i=\mu_i/x_i .
\]
Indeed \(\partial_i V_1=V_0+x_i\partial_i V_0\) by
the complete-function series. For \(i\ne j\) one also has
\((x_i-x_j)\partial_{ij}P=\partial_iP-\partial_jP\).
Differentiating \(\log\det P\), the mixed flatness gives
\[
           u_i-u_j=(x_i-x_j)\operatorname{tr}(M_iM_j).
\]
Define the quadratic polynomials
\[
              F_i(X)=1+(x_i-X)u_i-(x_i-X)^2 b_i.
\]
Then \(F_i(x_j)F_j(x_i)=1\) for all \(i,j\). Indeed on
subtracting one the product is \(x_i-x_j\) times the
difference in the preceding identity.

### Distinct letters

Suppose first that the letters are distinct. The reciprocal
matrix \(C_{ij}=F_i(x_j)\) has rank at most three.
If its rank is three, **any three columns are independent**
by the Vandermonde determinant. Conjugate by an invertible
diagonal matrix so that the first row and column are ones,
which is possible by reciprocity. Subtract the all-ones
matrix and drop that row and column to obtain \(D\).
It has rank two by the Schur complement. Every pair of
columns of \(D\) is independent by the three-column property.
Factor \(D_{ij}=u_i'{}^t v_j\) in dimension two. All the
\(v_j\) are nonzero and pairwise nonproportional. Each row
is nonzero as well, since a zero row forces a zero column
by reciprocity. As \(D_{ii}=0\), necessarily
\(D_{ij}=z_i\det(v_i,v_j)\) with \(z_i\ne0\).
For all distinct remaining indices this is nonzero.
Reciprocity thus gives
\[
                   C_{ij}=-D_{ij}/D_{ji}=z_i/z_j
\]
in the normalized matrix. The submatrix off the first row
and column has rank one, so the last \(N-1\) columns of
\(C\) have rank at most two. This contradicts the
three-column property.

Rank two would likewise give a rank-one \(D\), impossible
since any nonzero off-diagonal entry and its reverse give
a nonzero principal two-row minor. Hence \(C\) has rank one.
By interpolation there is a common quadratic or lower
degree polynomial \(Q\) with \(F_i(X)=Q(X)/Q(x_i)\)
in the original coordinates. Thus
\(\mu_i=-x_i Q'(x_i)/Q(x_i)\). Two distinct zero-moment
letters force \(Q'=0\), contrary to the positive moments.
This proves the obstruction at distinct letters without
even using (1).

### Repeated letters

Equal letters have equal moments, so repetitions have
moment zero. If \(x_i=x_j\) for \(i\ne j\), the series
gives \(\partial_{ii}P=2\partial_{ij}P\) there. Both
ordinary second log derivatives vanish since \(u_i=0\).
Subtracting their trace formulas gives
\(\operatorname{tr}(M_i^2)=0\). Thus \(b_i=0\) from
\(\det M_i=-b_i\) and \(a_i=0\) as well. At this letter
\(F_i\equiv1\). At any other zero-moment letter \(x_l\ne x_i\)
the equation \(F_l(x_i)=1\) would force \(b_l=0\) as well.
Then at either positive-moment letter the corresponding
quadratic would equal one at three distinct points, impossible.

Scale the common zero-moment letter to one. Denote the
other two letters by \(x,y\), distinct from each other
and from one. At either, \(F_i(1)=1\) gives
\(u_i=(x_i-1)b_i\), so \(a_i=-b_i\ne0\). At the common
letter \(M_i\) has just a one in the upper right corner.

For \(k\ge2\) put
\[
 R_k=\sum_{j=0}^k(-1)^{k-j} e_{k-j}V_j,\qquad Z=P^{-1}R_k .
\]
Equation (1) equals \((-1)^k Z_1\). Indeed the first two
rows of the shifted Jacobi–Trudi determinant are
\(V_1,\ldots,V_k\). The other rows start with a zero column,
and expansion gives
\(\sum_{j=2}^k(-1)^j e_{k-j}\det(V_1,V_j)\).
The minors in the remaining rows are the elementary functions
by the column Jacobi–Trudi formula.

Differentiating the defining sum for \(R_k\) gives
\[
               \partial_i R_k=(-1)^k e_k(\widehat x_i)
                                                   \partial_i V_0 ,
\]
where the hat deletes the indicated letter. For example,
multiply \(\sum_{j\ge0} V_j t^j\) by
\(\prod_l(1-x_l t)\). Its derivative is
\(\partial_i V_0\prod_{l\ne i}(1-x_l t)\) since
\(\partial_i V_{j+1}=V_j+x_i\partial_i V_j\).
At a common letter, stationarity of \(Z_1=0\) therefore
forces \(Z_2=0\) by \(\partial_i Z=-M_i Z\) there.
At each other letter, stationarity now gives
\(a_i e_k(\widehat x_i)=0\).
But the two elementary functions are
\[
         {N-2\choose k}+{N-2\choose k-1}y,\qquad
         {N-2\choose k}+{N-2\choose k-1}x ,
\]
which cannot both vanish.

For \(k=1\), stationarity at the common letter alone gives
\[
                   h_{B-1}(h_{A+1}-h_A)=0.
\]
Indeed there \(\partial_i V_0=0,\ \partial_i V_1=V_0\)
and \(\partial_i V_2=V_0+V_1\). Differentiate
\(s_{\mu+(1)}=h_{A+1}h_B-h_{A+2}h_{B-1}\) and use
\(\partial_i H=0\). By Euler's identity and \(a_i=-b_i\)
at the two positive letters,
\[
 \operatorname{diag}(A,B-1)V_0
                =\left(\sum_i x_i b_i\right)(V_1-V_0).
\]
If \(h_{A+1}=h_A\), this gives \(h_A=0\), contrary to
\(\det P\ne0\). If \(h_{B-1}=0\), then \(h_B\ne0\) and
the scalar on the right must vanish, again giving \(h_A=0\).
This finishes the theorem.

## 2. The interior E7 attachment

Take \(S=137,\ C=1345\), where \(S\) is the active support
and \(C\) the zero-cost set. Order the chain as \(1,3,4,5\).
The top character is a two-row character on five letters,
with \(A=d_1+d_3,\ B=d_3\), up to a monomial. We check
that at equal height the angular moment must be a vertex.

Use the projection condition (1) of
[the D proof](E7_ALL_LOCAL_D.md). With these three active
labels the outside coefficient matrix \(R\) has rank two,
so an invertible fixed minor of full column size is no
longer available. Enumerate the \(C\)-dominant tuples by
the parent traversal in [the D audit](E7_ALL_LOCAL_D_REVIEW.md).
For \(0<c<1\), each row of \(B_0\) and \(R-B_0\) must have
a positive entry, where \(B_0\) denotes the transformed
outside matrix. The polynomial expressing equality of
any two projected ratios must either vanish identically
or have both positive and negative coefficients. Four tuples
pass these necessary conditions. Each has
\(\det(B_0-cR)\) nonzero as a polynomial in \(c\), and the
simultaneous nullspace test at its rational roots gives
only
\[
                    (d_1,d_3,d_7)\sim(1,4,6),\quad c=2/3 .
\]
This fails the budget. In the displayed scale the active
height is \(20+39+18=77\), but even taking the three
outside costs all equal to one gives just \(27+30+18=75\).

Thus \(c=1\) after the sign normalization, and the angular
moment is a vertex. Node 7 is isolated from the face and
has cost one. By the gap exclusion at least one of nodes
2 and 6 has cost strictly between zero and one. Each
attaches to just the active chain, at positions 3 and
4 respectively. The grade-one factor after division by
the nonzero face and a monomial is (1) with that position
as \(k\). This follows by the single exterior reflection
in the Weyl numerator and the fundamental character of
the attached chain in the denominator. The arrival lemma
requires a stationary zero even if both nodes have the
same cost. Section 1 rules it out.

## 3. Three or more positive labels

Use the path inequalities of [the contact argument](E7_ALL_LOCAL.md),
§9, simultaneously as in the D audit, relaxing positive
costs to nonnegative ones. Each chosen path gives a sum
at most one, and all positive nodes are covered. For each
choice maximize the height difference on that polytope.
If at every vertex all Dynkin-label coefficients are
nonpositive with at least one strict, a positive labeling
cannot realize equality. The checker uses exact vertices
and finds no remaining active chain with at least three
positive labels, after dropping components of rank at most
two by the earlier A tests. For comparison it leaves
39 two-label chain cases, of which seven are on A4.

There is a short direct check of the four three-label
cases surviving the coarser subcover bound. These are
\(567@567,\ 567@1567,\ 567@3567,\ 1567@567\).
Write \(p_i=0\) at zero-cost nodes and \(a_i\) for the
simple-root coefficients of \(\lambda\). In all four
cases \(p_2+p_4\le1\). For \(S=567\) one has
\(p_1+p_3+p_4\le1\). For \(S=1567\) one has \(p_1=1\)
and \(p_3+p_4\le1\), since a positive-cost inactive path
cannot terminate at the isolated active node 1.
Now \(a_1\le a_3\) and
\(\max(a_2+a_3,a_4)<a_5+a_6+a_7\), by the inverse Cartan
columns at \(1,5,6,7\). This excludes the required active
height in each case.

~~~sh
python -B tools/check_e7_all_local_interior.py
~~~

The [checker](tools/check_e7_all_local_interior.py) also
checks the matrix and generating-series identities of §1.
It imports the diagram and exact-polytope routines of the
D audit. These arguments leave other arrival types, in
particular at a chain with two separated positive labels,
to their own tests.
