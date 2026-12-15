# The equal-height alternative at a type A ridge

This note removes the power-of-two restriction from the equal-height
part of the [two-singleton contact argument](A_STRICT_CONTACT.md).
It uses generic angular targets of the full ridge. Its conclusion
allows hidden inverses at singular faces of **strictly greater**
height and possible other angular lifts. No parity conclusion from
this note alone is asserted.

## A directional derivative has simple transverse edges

Let \(P\) be a product of type A permutahedra on disjoint coordinate
blocks, each from a strictly dominant integral weight on that block.
Translation by a common rational vector is allowed. Let \(\psi\) be
the corresponding product of Weyl characters, likewise translated
by a monomial, and \(w\) any rational logarithmic vector. Work on
a finite torus cover if needed. If nonzero, then
\[
                            f=D_w\psi
\]
is reduced on the torus.

Here is a proof including cut faces on which the entire leading
character is killed. The support retains all weight terms with
\(w(\nu)\ne0\), with each coefficient multiplied by \(w(\nu)\).
We show that every edge of its hull \(Q\) on which \(w\) varies
has a simple Laurent polynomial, i.e. only simple nonzero roots in
its edge coordinate. It suffices to use the root lattice after
translation, since finite torus covers are étale.

Expose such an edge using a real functional \(p\). First suppose
the exposed face \(P^p\) has a surviving vertex. All surviving
vertices there are on this edge of \(Q\). If there is just one,
and \(w\) varies on the edge, every neighbor in \(P^p\) is killed.
In this case the whole
polygon \(P^p\), if it had dimension at least two, would have a
two-face through that vertex with every other vertex on \(w=0\).
This is impossible. Every two-face of a strict permutahedron
product is a parallelogram or hexagon. Thus \(P^p\) itself is an
edge.

If there are two surviving vertices, they are the only ones
since they are collinear. A two-face through one of them must
also contain the other, for the same reason. At a vertex the
polytope is simple, and the intersection of its incident two-faces
is just that vertex in dimension at least three. The only extra
possibility is a parallelogram with two deleted vertices. If
the deleted vertices are adjacent, the two surviving vertices
have equal \(w\), excluded here. Otherwise the surviving diagonal
joins opposite vertices and both side lengths are one, since
a surviving intermediate side term would leave the diagonal.
Its two-term polynomial is simple.

In the ordinary edge case the polynomial has the form
\[
                  \sum_{j=0}^d (c+j)z^j
\]
up to a scalar and a monomial, with \(d\ge1\). For this assertion
about edge simplicity assume \(w\) is rational, which is the case
needed below. Then \(c\) is rational. The nonzero zeros of
\(\sum_{j=0}^d z^j\) are simple, so none can be a zero of the
weighted polynomial. A repeated nonzero root of the latter
would give a rational critical value of the logarithmic slope
\(g\) from §3 of the contact argument. That calculation forces
the root \(z<0\) itself rational. But the numerator of
\(D_zg/z\), written over \((1+\cdots+z^d)^2\), is
\(\sum_{i<j}(i-j)^2 z^{i+j-1}\), monic with constant one.
So \(z=-1\). For odd \(d\) this was excluded already. For
positive even \(d\), \(D_zg(-1)=d(d+2)/4\ne0\).

Finally suppose \(P^p\) was wholly killed. In each original
block, order the coordinates by \(p\), grouping ties. Then \(w\)
is constant on each tied group by strict dominance. A weight
away from the leading face has a nonnegative integral crossing
number at every cut between groups, measured by its deficit in
the preceding coordinates. Its cost is the sum of these numbers
times the corresponding positive drops of \(p\). To survive
there must be at least one crossing where \(w\) changes.
The least cost is therefore the least \(p\)-drop at such a cut,
and it is attained by a single adjacent lowering. Every
surviving weight at that cost has exactly one crossing at one
such cut. Within each choice \(w\) is constant. Thus a varying
edge joins two choices and has simple binomial polynomial,
since some crossing number changes from zero to one.

Any repeated irreducible factor can now have only edges of
constant \(w\). Indeed any edge direction of a Minkowski summand
is exposed on an edge of the sum by a generic functional in
the relative interior of its normal cone. A square of its edge
polynomial would survive there. Consequently a repeated factor
would be homogeneous for \(w\), up to translation. It would
repeat in the highest or lowest \(w\)-part of \(f\) with a
nonzero extremal value on \(P\). This part is a scalar multiple
of an exposed face of \(\psi\), reduced by its simple edge
strings. This proves the assertion **for rational \(w\)**.

## What equality of heights forces

Use \(n=m+2\ge5\), \(a=\lambda_1,b=-\lambda_n,A=a+b\)
and \(w=(b,0,\ldots,0,a)\) modulo common scalars as in the
[two-singleton construction](A_STRICT_CONTACT.md), §§1 and 6.
Vary the middle angular variables there, so the rescaled leading
output ranges over a dense subset of \(w^\perp\) up to scale.
The limiting normal is \(w\). In particular the scaled target
has a first transverse correction of order one and the pairing
with the actual normal has that same order. The latter follows
by differentiating along the radial parameter, as in §1.

For a strictly dominant competing weight of endpoint difference
\(A'\le A\) giving an actual critical inverse on the same moving
branch, work in a Puiseux extension with generic angular variables.
Let \(p\) be its growth vector and \(H\) its exposed height.
Then \(H\ge A\). If equality holds, the positive simple costs
are at most one by the critical scalar equations from §3, now
in all lowering coordinates. The leading gradient is that of
the exposed face character \(\psi\) at the leading units.
The kernel equation says \(D(D_w\psi)=0\), and \(D_w\psi=0\)
by the leading output. The unit vector varies in dimension at
least \(n-2\) after including independent radial scaling. This
follows from the leading gradient alone. Thus \(D_w\psi\) would
have a hypersurface of singular zeros unless it vanished
identically. The derivative result just proved forces identical
vanishing.

Consequently \(w\) is constant on every growth block and the
leading output lies in the linear span of the exposed face.
Since \(w^\perp\) has dimension \(n-2\), at most two independent
cuts are possible. A single cut would make \(w\) proportional to
\(p\), contradicting the nonzero height. There are exactly two.
If \(a\ne b\), there must be the two singleton blocks and the
entire middle block. When \(a=b\), the only alternative would
keep the singletons together and split the middle into two
blocks. It requires a zero sum of the two weight entries assigned
to the singleton block. This is ruled out when that block is at
an end, since every proper prefix sum of a strictly dominant
sum-zero weight is positive. If it is the middle growth block,
its two assigned weights can indeed sum to zero. This possibility
requires separate attention.

In fact for either arrangement, the leading character at the
generic angular target is nonzero by pairing the gradient with
\(p\), since \(p\) is not proportional to \(w\). The angular maps
on all three blocks are the logarithmic gradients of their
characters after dividing out the radial coordinate. These maps
are dominant and generically finite by positive covariance at the
identity. Thus the angular units are general and the Hessian
complementary to the kernel is nonsingular at leading order.
At the two cuts with costs \(p_1,p_2\), the stripped Hessian
determinant starts up to a unit with
\[
             c_2^2 x L_1+c_1^2 y L_2 ,
\]
where \(c_j\) are the two prefix sums of the ordered weight and
\(L_j\) is the product of one defining and one dual defining
character on the two adjacent angular blocks. This follows by
contracting with the kernel and using the first Weyl denominator
terms, exactly as in §6 of the contact argument. The coefficients
are generically nonzero. Hence the two costs coincide. The
corresponding transverse gradient has order exactly that common
cost by the linear fold equation. The selected order is one,
forcing \(p_1=p_2=1\), \(c_1+c_2=A\).

In the alternative with the two singletons together, write
\(E,D\) for the upper and lower blocks within the original middle.
Take the leading target with the selected singleton entries fixed
and with the other entries of the form \(\tau u_j\), where the
\(u_j\) are general of total sum zero. In particular their sum
on \(E\) is nonzero. The competing radial output \(R\), given
by the sum on \(E\) divided by \(c_1\), is proportional to \(\tau\).
Within \(E,D\) the normalized angular outputs are general and
constant, so their angular preimages are fixed in finite sets.
On the two-singleton block the logarithmic slope tends to infinity.
A two-letter string has finite limiting slopes at zero and infinity,
so the angular letter tends to a nonzero root of the string.
All three angular characters and the adjacent \(L_j\)'s are bounded.

The \(A\)-th power of the transverse coefficient on that graph
is a constant times
\[
            R^{A-1} H_{\rm ang} L_1^{c_1} L_2^{c_2},
\]
where \(H_{\rm ang}\) is the product of the angular characters.
This follows by substituting the linear fold relation in the
radial monomial, or by the calculation in §6 of the contact
argument. Thus the coefficient tends to zero as \(\tau\to0\).
On the selected germ it tends to a nonzero value at angular
identity. The comparison is valid by taking the selected analytic
angular inverse near zero and continuing the algebraic identities
on a general line as above. Every competing lift has the stated
bound. This excludes the alternative.

The two singleton blocks are therefore separate. Each singleton
coordinate has leading output proportional to its assigned
weight entry. The opposite-sign and ratio test in §3 of the
contact argument forces them to be at opposite ends. It follows
that \(A'=A\) and the two ordered endpoints coincide after
possibly dualizing.

## The remaining issue even in this height case

At the same endpoints a common leading sheet identifies the
multivalued functions
\[
           H(z)(\textstyle\sum z_i)^a
               (\textstyle\sum 1/z_i)^b
           \quad\hbox{over}\quad D\log H(z)=g .
\]
If both angular lifts start at the identity then the Taylor
argument in §6 of the contact note recovers the complete weight.
A competing angular lift over \(g=0\) need not a priori be the
identity and could even run to the boundary. The statement here
only forces the two cuts and the two ordered endpoints.
At greater height the leading gradient vanishes and the
derivative lemma alone does not give a dimension contradiction.

## A real angular inverse cannot escape

There is a stronger conclusion for **real** angular inverses. All
angular ratios here must be real, with either sign. Use representatives
\(z_i\in\mathbb R^\times\) with \(\prod|z_i|=1\), writing absolute
values in logarithms and using the centered log coordinates.
For the selected normalized middle character write \(u_\lambda\)
for its scalar log Hessian at identity. The same notation applies
to the competing angular weight. Suppose
\(u_\mu\ge u_\lambda\). Then a real competing equal-height germ
forces the same angular weight and the same angular lift.

Indeed, for the competing normalized angular character set
\[
 f=\log|H_\mu|,\quad g=Df,\quad T=D^2f,\quad
 X=\sum z_i,\quad Y=\sum z_i^{-1},\quad
 p=a\log|X/m|+b\log|Y/m|.
\]
Away from zeros these give real analytic functions. The selected
angular inverse near \(g=0\) gives the analytic function
\(\mathcal R(g)\) of §6 of the contact proof. Put
\(v=D\mathcal R\), \(C=D^2\mathcal R\). The common leading
sheet implies
\[
                       f+p=\mathcal R(g)+\text{constant}        \tag{1}
\]
on an open set of competing lifts. The constant allows the
different scales and initial phases. It suffices to consider
such matching real lifts tending to target \(g=0\). They need
not have a common angular limit in advance. Differentiating
(1) twice gives
\[
                       T v=g+Dp,\qquad
                       D_v T=T+D^2p-T C T.                    \tag{2}
\]
Here \(D_v\) acts only on \(T\). The second equality uses the
symmetry of the third differential.

Work first at distinct \(z_i\), which are generic since the
angular map is dominant and generically finite. Write
\(\rho_{ij}=(z_i+z_j)/(z_i-z_j)\) and \(g_{ij}=g_i-g_j\),
likewise for other vectors. The radial quadratic Casimir identity is
\[
 \operatorname{tr}T+\sum_{i<j}\rho_{ij}g_{ij}
                   =c_\mu-|g|^2,\qquad c_\mu=(m^2-1)u_\mu.
\]
For clarity, apply the centered constant-coefficient Laplacian
to the Weyl alternant for \(\mu+\rho\) and divide by the
denominator alternant. Each alternant is an eigenfunction with
eigenvalue the squared norm of its shifted exponent. Twice
the log derivative of the denominator is the sum of root
vectors weighted by \(\rho_{ij}\), giving the formula. At
identity the repeated-coordinate limit contributes \(2u_\mu\)
per pair in addition to \((m-1)u_\mu\). The defining and dual
defining characters have \(c_{\rm def}=(m^2-1)/m\).

Differentiate the identity along \(v\) and substitute (2).
For \(r=D\log|X|\), \(s=D\log|Y|\), one obtains
\[
\begin{split}
 \operatorname{tr}(T C T)+a|r|^2+b|s|^2
     ={}&c_\mu+(a+b)c_{\rm def}+|g|^2+2g\cdot Dp\\
       &-\sum_{i<j}\frac{2 z_i z_j}{(z_i-z_j)^2}
                              v_{ij}g_{ij}.                 \tag{3}
\end{split}
\]
In particular this uses the full angular Weyl denominator.
Near \(g=0\), \(C\) is uniformly positive definite by the
selected Hessian calculation, and \(v_{ij}g_{ij}\ge0\) by
permutation symmetry and convexity. Thus same-sign pairs in
the final sum contribute nonpositively, even near collisions.
For opposite signs the absolute rational coefficient is at
most \(1/2\). The term \(2g\cdot Dp\) is bounded by a constant
times \(|g|(|r|+|s|)\). Absorbing these linear terms on the
left proves uniform bounds on \(T,r,s\). Now \(Dp\to0\) by
the first equation of (2).

Pass to a subsequence so all \(R_i=z_i/X\) and \(S_i=z_i^{-1}/Y\)
converge. Their limits satisfy
\[
             aR_i-bS_i=(a-b)/m,\qquad
             \sum R_i=\sum S_i=1 .
\]
Escape would give \(|XY|\to\infty\), since bounded ratios give
lower bounds on \(|X|,|Y|\) in terms of the largest respective
individual terms. Then \(R_i S_i\to0\) for every \(i\). Every
nonzero limit \(R_i\) would equal \((a-b)/(ma)<1/m\), impossible.
Thus the angular letters have a finite nonzero limiting ratio.
Neither sum vanishes there. The character stays nonzero by (1).
All identities (1) and (2) extend at the limit by analyticity.

## Exclusion at a finite angular critical point

Write \(v_0=(a+b)/m\) and
\(c=1/u_\lambda+v_0/u_\lambda^2\). At the limit,
\[
                g=Dp=0,\qquad c T^2=T+D^2p.                \tag{4}
\]
The equation \(Dp=0\) gives the same quadratic for each \(z_i\).
If all ratios equal one, the scalar Hessian identity and the
Taylor reconstruction of §6 give identical middle characters.
Assume instead two distinct entries \(R,S\) of multiplicities
\(k,l>0\), \(k+l=m\). They satisfy \(aRSY=-bX\).
In particular \(k\ne l\), since otherwise the nonzero sums
would give \(a=-b\). Order them with \(k>l\).

On the two centered subspaces of equal letters, \(D^2p\) has
scalars \(q=(a+b)/(k-l)\) and \(-q\). On the unit contrast
between the two groups it has scalar
\[
 q_0=mRS\left(\frac{a}{X^2}+\frac{b}{R^2 S^2Y^2}\right)
     =-v_0\frac{m^2/(k-l)^2-(a-b)^2/(a+b)^2}
                 {1-(a-b)^2/(a+b)^2}
     \ \le -v_0 .
\]
The identical three subspaces diagonalize \(T\) by permutations.
Denote the scalars by \(t_1,t_2,t_0\), omitting any zero-dimensional
subspace. Since \(g=0\), the Casimir identity at the limiting
point gives
\[
 (m^2-1)u_\mu=(k^2-1)t_1+(l^2-1)t_2+t_0.                   \tag{5}
\]
Indeed equal-coordinate pairs contribute twice the corresponding
scalar, whereas distinct pairs contribute zero.

By (4) each scalar is at most
\(L(p)=(1+\sqrt{1+4cp})/(2c)\) at its associated scalar of
\(D^2p\). This function is increasing and concave throughout the
real domain in question, including any endpoint. Let
\(W=k^2+l^2-1<m^2-1\). The weighted sum of the three \(p\)-scalars
in (5) is
\((k^2-l^2)q+q_0\le(m^2-1)v_0\). Consequently
\[
 (m^2-1)u_\mu
    \le W L\big((m^2-1)v_0/W\big)
     <(m^2-1)L(v_0)=(m^2-1)u_\lambda .
\]
The strict inequality uses \(L(0)>0\) and concavity. This
contradicts the order assumed on the two angular Hessians.

## Exact remaining alternative for a real parity argument

For positive normalizations, choose the selected branch by
decreasing endpoint spread \(A\), breaking ties at matching
endpoints by increasing \(u_\lambda\). Real angular parameters
near the identity may be taken in any open chamber. At an
equal-height competitor with matching oriented endpoints the
central character has the same order and phase convention.
Indeed the negative lowering ratio in §1 of the contact proof
introduces a phase whose quotient by its conjugate is a central
value. Conjugation followed by this common translation fixes
the selected moving target. A paired packet fixed only by
conjugation composed with inversion would have every root
ratio of modulus one, hence bounded output, excluded by the
pole. Thus at equal height an additional real packet would give
precisely the forbidden competing real lift above.

This reasoning does not alone decide the greater-height case.
In particular, if comparing central orders before matching the
endpoints, the required phase need not act on the competitor.
No parity reduction across unmatched phases is inferred here.
