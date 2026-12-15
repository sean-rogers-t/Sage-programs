# Squarefreeness on the marked hyperplane for every two-cluster rectangle

This is a project deduction about the
[exact two-cluster tangent](A_STRICT_PARITY_FOUR.md), (1).
It removes the rectangle-size restriction from one part of the
[angular obstruction](A_STRICT_ANGULAR_QUADRIC.md).
There is no corresponding removal of the moving-jet order
hypothesis in this note.

## Statement

Use a proper type A face with one zero block. That block has
\(P\) letters at a first value and \(Q\) at another value,
both real, nonzero and distinct. Write its tangent with the
normalization
\[
 F_{r,s}^{P,Q}(X,Y)=
 \sum_{\gamma\subseteq(r^s)}
  \frac{(-1)^{|\gamma|}\,
               s_\gamma(X)s_{\gamma^*}(Y)}
       {(P)_\gamma(Q)_{\gamma^*}},
 \qquad
 \gamma^*=(s-\gamma'_r,\ldots,s-\gamma'_1).
\]
Here \(1\le s\le P,\ 1\le r\le Q\), with
\((P)_\gamma=\prod_{(i,j)\in\gamma}(P+j-i)\).
The \(r\) in this note is the width of the rectangle.
Set \(m=rs\). The leading term of the full face character
differs by a scalar, since its other blocks are units.

Let \(L\) be a regular real weight on all \(n\) letters, with
pairwise distinct coefficients summing to zero, and let
\(K=\ker L\) in the sum-zero space. Work over the complex
numbers for factorization.

**Theorem.** If \(\max(r,s)\ge3\), then the restriction of
\(F_{r,s}^{P,Q}\) to \(K\) is nonzero and squarefree. For
\(m\ge4,\ n\ge6\) this holds for **all** \(r,s\).
For the remaining \(2+2\) rectangle on four active slots
and one outside slot there is a precise exception to
squarefreeness described below. A square of a quadratic
is still impossible there.

The theorem concerns the first homogeneous form at the
limiting face point. At higher multiplicity, lower spatial
Taylor degrees may reappear on the scale of a moving source.
They need their own estimates.

## Removing the inactive coordinates

Before restriction, the tangent is squarefree. Indeed the
initial term of the two-cluster numerator determinant in
log increments is a nonzero scalar times
\(\Delta(X)\Delta(Y)F_{r,s}^{P,Q}\), with Vandermonde factors.
It is an ordinary real homogeneous harmonic polynomial,
since the numerator is a Laplace eigenfunction with
eigenvalue \(\sum M_i^2\) for the shifted frequencies \(M_i\).
A nonzero real homogeneous harmonic polynomial cannot contain
a real square factor. If it were \(A^2 B\) for nonconstant
real homogeneous \(A\), the sphere integral against \(B\)
would be positive rather than zero, contradicting orthogonality
to lower degrees. This orthogonality follows by Green's
formula and induction on the degree of the test polynomial,
as in [the general tangent check](A_STRICT_PARITY_CUBIC.md),
§1, now with weight one. A repeated nonreal factor and
its conjugate would also yield a repeated real factor.

Common translation preserves both \(F_{r,s}^{P,Q}\) and
\(L\), so it suffices to work in independent letters with
only the constraint \(L=0\). If any coefficient outside the
active block is nonzero, eliminating that letter retains all
active variables freely and proves the result. Otherwise
there is exactly one outside letter and its coefficient is
zero, since the face is proper and all coefficients distinct.
Every active coefficient is now nonzero. Write them as
\(a_i\) on \(X\), \(b_j\) on \(Y\). We may discard the
single unused slot.

## A sparse restriction and the remaining row

Suppose first \(s\ge3\). Interchanging the two alphabets
exchanges \(r,s\) up to the common sign \((-1)^{rs}\),
so this will handle either side at least three.

On the plane supported on \(s\) selected first-cluster
slots, all other letters zero and
\(\sum_{i=1}^s a_i X_i=0\), the tangent is
\[
          \frac{(-1)^{rs}}{(P)_{(r^s)}}
                                (X_1\cdots X_s)^r .
\]
This is immediate from the surviving term
\(s_{(r^s)}(X_1,\ldots,X_s)\). It is not identically zero
on the plane. If a nonconstant homogeneous factor occurred
twice on \(K\), its restriction would be nonzero,
nonconstant and a divisor of this monomial in the coordinate
ring of the plane. That ring is polynomial, so the
restriction must vanish on a coordinate hyperplane, say
\(X_s=0\).

Choose a point of this hyperplane with
\(X_i=A_i\ne0\) for \(1\le i<s\). This is possible because
\(s-1\ge2\) and the corresponding coefficients are all
nonzero. At this point the first homogeneous term of the
full polynomial on \(K\) is
\[
    \frac{(-1)^{r(s-1)}\prod_{i<s} A_i^r}
                         {(P)_{(r^{s-1})}}\,
                    F_{r,1}^{P-s+1,Q}(X',Y),                \tag{1}
\]
where \(X'\) denotes the displacements in the remaining
first-cluster slots \(s,\ldots,P\). These displacements
and the \(Y\)'s are unrestricted. Solve the hyperplane
equation for one of the slots with \(A_i\ne0\).

To verify (1), no selected variable of a Schur polynomial
of shape inside \((r^s)\) has degree greater than \(r\),
by strict increase down the columns in semistandard tableaux.
Thus the smallest possible displacement degree is \(r\).
To attain it, all \(s-1\) selected variables must occur with
power \(r\), so every column includes each of the first
\(s-1\) symbols once. The shape is
\((r^{s-1},j)\) with \(0\le j\le r\), and the remaining row
gives the complete homogeneous polynomial \(h_j(X')\).
Its complementary shape is \((1^{r-j})\). The content
denominator splits by the removed rows, giving (1).

The remaining polynomial is nonzero and multiaffine in
the \(Y\)'s. Its pure-\(Y\) part is a nonzero multiple
of \(e_r(Y)\) since \(Q\ge r\). A repeated factor would
have to be independent of every \(Y_j\), by individual
degree. But it would then divide the nonzero constant
coefficient of \(Y_1\cdots Y_r\), impossible. Thus (1)
is squarefree. A repeated factor vanishing at this point
would contribute its own squared first form there, since
homogeneous initial forms multiply. This contradiction
proves the theorem for the larger rectangles.

## The two-by-two rectangle

Here \(P,Q\ge2\). Suppose first \(P+Q\ge5\).
We find a binary restriction on which the quartic itself
has four distinct projective zeros. Any repeated factor on
the full hyperplane would survive this restriction and
give a repeated zero, since the restriction is nonzero and
all factors are homogeneous.

Use just two letters \(X,X'\) from the first cluster and
one \(Y\) from the second, of coefficients \(a,b,c\)
respectively. Up to a nonzero scalar the tangent is
\[
      XX'\big[XX'-\beta(X+X')Y+\gamma Y^2\big],
 \qquad
          \beta=P/Q,\qquad \gamma=P(P+1)/(Q(Q+1)).
\]
This follows directly from \(s_{22},s_{21},s_{11}\)
on the two first-cluster slots. Substitute
\(Y=-(aX+bX')/c\). The quadratic has nonzero endpoint
coefficients and distinct zeros precisely when
\[
 \begin{split}
       c&\notin\{-\gamma a/\beta,-\gamma b/\beta\},\\
       D(c)&=(c+\beta(a+b))^2+4(\gamma-\beta^2)ab\ne0.
 \end{split}                                                  \tag{2}
\]
Indeed its endpoint coefficients are
\(a(\beta c+\gamma a)/c^2\),
\(b(\beta c+\gamma b)/c^2\) and its discriminant is
\(D(c)/c^2\). The first condition excludes at most two
choices of the other alphabet. Put
\[
                 \gamma-\beta^2=\frac{P(Q-P)}{Q^2(Q+1)}.
\]

Assume \(P\ge Q\) by interchanging alphabets as needed.

* If \(P=Q\ge3\), the bad choices for the other slot are
  just \(-a,-b,-a-b\). Thus \(Q\ge4\) suffices. For
  \(P=Q=3\), failure for two pairs \((a,b),(a,d)\)
  would require \(\{a,b,a+b\}=\{a,d,a+d\}\), both sets
  of size three. This is impossible for distinct \(b,d\)
  and \(a\ne0\), for example by comparing sums.
* Suppose \(P>Q\) and two second-cluster coefficients have
  the same sign. Use them as the pair in (2), exchanging
  \(P,Q\) in that calculation. The new
  \(\gamma-\beta^2>0\), so \(D>0\). At most two of the
  \(P\ge3\) available opposite slots are excluded.
* Otherwise \(P>Q=2\) and the second cluster has both
  signs. If the first cluster also has both signs, take
  an opposite-sign pair in it. We may choose one member
  from a sign having at least two representatives so as
  to avoid its unique possible forbidden equality with
  the second-cluster coefficient of the opposite sign.
  Use this second-cluster coefficient for \(c\).
  The other member of the pair has the same sign as \(c\),
  hence is safe. Now \(\gamma-\beta^2<0\) and \(ab<0\),
  so \(D>0\).
* Finally suppose all \(P\ge3\) first-cluster coefficients
  have the same sign. Use the second cluster as the pair
  in (2). At most one first-cluster coefficient is excluded
  by the endpoint condition, and the discriminant can exclude
  at most two more. For \(P=3\) let \(S\) be the sum of
  the first-cluster coefficients. The sum of the two roots
  of \(D(c)\) is \(4S/3\), since now \(\beta=2/3\) and
  \(a+b=-S\). Two first-cluster coefficients cannot have
  this sum since all three have the same sign.

This proves the binary restriction claim. If \(P=Q=2\)
and the inactive coefficient is zero then \(n=5\).
The four factors are the differences \(X_i-Y_j\).
On \(L=0\) two can coincide up to scale exactly when \(L\)
lies in their span. This requires disjoint pairs since all
four active coefficients are nonzero. Equivalently the
two opposite coefficient pairs match after a permutation,
\(b_j=-a_{\pi(j)}\). Two such matchings are impossible
by distinctness. Thus at most one pair coalesces, which
can occur, and the quartic is never a scalar times a square.
For example \((1,2,-1,-2,0)\) yields this single repetition.

## A consequence for the angular scale

In the [adjusted motion](A_STRICT_CONTACT_ADJUSTED.md)
with \(c=1+\rho>1,\ j=0,\ \lambda(w)=0\), suppose the
sole zero block on the leading face has the two-cluster
type considered here, with \(m=rs\ge4,\ n\ge6\).
Assume no bound on the number of odd labels. Write \(C\)
for the largest angular order at fixed \(\epsilon\),
\(J=D^2g(0)\), \(\sigma\) for the excess height and
\(a=\min_{d\ge2}((d-1)C+\nu D^dg(0))\). Then
\[
                        a<(m-1)C-\sigma .                    \tag{3}
\]
Thus a lower spatial Taylor degree must reach the leading
gradient profile strictly before this rectangle. The same
conclusion holds for \(c=1,\ j=0,\ \lambda(w)=0\)
using the angular velocities of the
[second angular chart](A_STRICT_ALTERNATE_FOLD.md).

Here are the details. In the adjusted case \(C>0\).
Otherwise the \(n-3\) independent normalized
angular residues would be the velocities of the unit map.
They annihilate the tangent by differentiating vanishing
derivatives of order \(m-1\). This is impossible here because
within each cluster all leading letter ratios are fixed,
and the ratio of the two values is from a finite set.
Indeed the block character at \(1^P,t^Q\) is a nonzero
Laurent polynomial in \(t\), since it is nonzero at one.
Thus all those velocities are constant on the active block,
a condition of codimension \(P+Q-1\ge3\).
For \(c=1\) positivity of \(C\) is part of that chart.

The upper bound \(a\le(m-1)C-\sigma\) follows from the
\(m\)-jet, and no higher term can reach that same order by
\(C>0\). Also \(a\le C-\rho<1\) by the Hessian estimate
\(J e=\epsilon^{-\rho}(-A\lambda+o(1))\) for \(c>1\),
or by the original radial column for \(c=1\), using
\(\rho=0\). If equality held in the rectangular upper
bound, the leading potential \(H\) at scale \(C\) would
have top homogeneous term a multiple of \(F_{r,s}^{P,Q}\).
It is independent of the angular residues of orders below
\(C\) by the slow differentiation argument of the
[angular proof](A_STRICT_ANGULAR_QUADRIC.md), §1.
Write \(T\subset K\) for their span, \(W=K\cap T^\perp\).
The fastest \(l\ge1\) angular motions give a rank-\(l\)
formal family in \(W\) of dimension \(l+1\), on which
\(\nabla H=0\). This uses just \(a<1\), the fixed radial
parameter, \(U\subset K\) and normalized velocity
independence. It does not require any hypothesis on the
rank of the leading Hessian or membership of \(v\) in \(U\).

Now \(H|_W\) has nonzero squarefree highest term by the
theorem and \(K=T\oplus W\). Its stationary zero set
cannot contain that family. Indeed an irreducible
hypersurface carrying the family would give a repeated
factor of \(H|_W\) and therefore a repeated highest factor.
This proves (3). In particular the same argument would work
for any leading profile whose restriction to \(K\) has
nonzero squarefree top term.

## Verification

Run [the exact checker](tools/check_a_strict_parity_rectangles.py)
from this directory with
`python -B tools/check_a_strict_parity_rectangles.py`.
It checks (1) by twenty-one independent Jacobi–Trudi
interpolations, all with nonzero first terms, including
rectangles of area sixteen. It compares the binary
restriction with the centered quartic for twenty-five
pairs of cluster sizes and verifies the discriminant
symbolically. It finds a binary witness on all 4,208
tested hyperplanes in larger dimensions and counts forty
single repetitions among ninety-six four-active-slot
orientations. The finite list uses disjoint distinct
integer coefficients from \(-5,\ldots,5\) excluding zero,
with total sum zero. These computations check the formulas
and the exception. The argument above covers arbitrary
sizes and real regular coefficients.
