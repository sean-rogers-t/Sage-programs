# Independent review of the quartic and sign obstructions

I checked [the rank-one quartic](A_STRICT_QUARTIC.md)
and [the sign partition](A_STRICT_SIGN_CYCLES.md)
against the determinant and drift equations, including the omitted
letter. These are project deductions. I found no gap in the two
obstructions under their stated **order hypothesis**. Neither
one proves that hypothesis at a moving pin. The following are
details of the audit.

## Small angular scalar

Normalize the angular order to one. At \(t=0\) the approximation
is \(B=R+J\) from [the pinned calculation](A_STRICT_PINNED_CYCLES.md),
with \(R^2=0\) exactly. A fixed generic recentering, if needed,
preserves the pin orders since each is at most half the displacement
order. It also preserves the leading degree if that degree is at
least two. The omitted leading coordinate of the gradient gains
at least one normalized order. This is true even after recentering
because the full gradient variation has that order. At the
positive-angular-rank scale the same reasoning uses the original
order variable, with the spatial scale at least one.

Let \(s\) count perturbations, \(R_0=u l^t\), and \(M\) denote
the order-\(1/2\) residue of \(J\). The trace of \(B^2\) at order
\(1/2\) gives \(l^tMu=0\). The trace of \(B^3\) at order one
gives \(l^tM^2u=0\), since all cyclic words with two \(R\)'s
vanish before reduction. Thus
\(R_0 M R_0=R_0 M^2 R_0=0\).

In the determinant of exponential columns, a cubic with no
\(J\)'s or a quartic with fewer than two \(J\)'s vanishes
exactly by the two rank-one properties, even before passing
from \(R\) to \(R_0\). This last point prevents subleading
terms of \(R\) or \(J\) from contributing to the claimed orders.
For the mixed cubic on letters \(i,j\), the coefficient of
\(sX_i^2 X_j\) from \(R_0+sM\) is the principal two-row
determinant on
\[
        (M R_0)e_i/2,\quad R_0 e_j .
\]
The term \(R_0 M\) has proportional columns with \(R_0\),
and \(R_0^2=0\). Thus the coefficient is
\(l_i l_j((Mu)_i-(Mu)_j)/2\) on active letters. The denominator
times the normalized ratio has no cubic at order \(1/2\),
since denominator terms in degree \(j\) cost at least \(j/2\)
and nonlinear ratio terms cost at least one. Hence \(Mu\) has
constant active entries.

For the quartic set the omitted letter to zero by translation
invariance. In the restricted determinant the active columns
still involve the full matrix powers. In particular one cannot
drop paths passing through the omitted index. With two \(M\)'s
and two \(R_0\)'s only the column pair \(M^2R_0,R_0\)
contributes. For words in a single column use the identities
above. For two separate \(R_0\)-bearing columns, if both have
at most one preceding \(M\), both reduce to vectors on the
same line on the active rows, even if there are other
nonconstant columns. This gives
\[
  [s^2 Y_i^3Y_j]W_{R_0+sM}
       = l_i l_j ((M^2u)_i-(M^2u)_j)/6
                \quad(i\ne j),
\]
which is exactly equation (2) of the quartic proof.
Neither a denominator term nor a product with a lower ratio
degree can enter this degree at order one. In the divisibility
argument \(l\cdot Y\) is prime and cannot divide
\(\sum l_iY_i^3\), by restricting to two nonzero coefficients
of unequal absolute value. In the positive-angular-rank
argument the derivative in the growth direction of the quartic
is zero by differentiating the degree-two gradient coefficient
in the radial parameter. The coefficient of \(Y_iY_j^2\)
then gives the stated \(w_j-w_h\) test. These tests are
distinct, and neither assumes the vanishing of the quartic
for all perturbation matrices with an omitted letter.

## Higher scalar and opposite-sign chords

For \(1/2\le t<1\) and \(D=1+t\), the degree-four comparison
is strict even for products of two or more short walks.
The possible lengths \(1,1,1,1\), \(1,1,2\), \(2,2\) and
\(1,3\) all cost at least two, using the triangle comparison.
Every higher product of total length at least five likewise
costs \(>D\). In passing from log to determinant ratio,
\(4t>D\), and a term of cost at least \(D\) cannot be
multiplied by a positive-degree term without increasing cost.
Thus all the high-degree contributions are the actual
simple cycles at cost \(D\), at most one per support.
If \(q_0>p\) every active pair costs \(2t<D\), hence
an active chord rules out a cycle of length at least four by
splitting. Every such cycle has an active chord even with an
omitted letter.

For \(q_0\le p\) a low chord is excluded before testing signs,
by the strict chord estimate. A nonlow opposite-sign chord
costs \(2t\) as a pair. At a tie of reference order \(t\)
the pin tends to ratio one, so the reference pair has negative
leading coefficient, with the same sign as the actual leading
linear-coefficient product. Through a nonlow chord a triangle
has at least two nonlow edges and reference cost at least
\(2t+1/2\ge D\), and hence actual cost at least \(D\).
Longer subcycles cost at least \(D\) as well. Splitting on the
opposite-sign chord would therefore give \(2D\le D+2t\),
impossible.

For length at least five the complement of the adjacency
graph on the active vertices is connected. Even in the smallest
case with one omitted letter the complement is a path on
four vertices. On the slice \(X_h=0\) the separated polynomial
\(F_P+F_N\) is divisible by \(L+K\) only when its two
homogeneous summands are multiples of \(L^d\) and \(K^d\).
Their Laplacians cannot cancel. To justify the harmonic
hypothesis, in the differentiated radial equation the drift
derivative costs at worst twice the pin order, while its
nonconstant rescaled variation improves by a strictly positive
order. The other drift times the scalar Hessian is negligible
after scaling. The resulting gradient Laplacian is at most
constant, so the potential degrees at least four are harmonic.

## Mixed four-cycles

For an alternating cycle on four active vertices, the only
bidegree \((2,2)\) term is the full squarefree product with
coefficient \(-1\). Opposite pairs on the cycle have the same
sign, so the two-letter \((2,2)\) exponents instead belong
to a single sign set. Each selected triple has the doubled
exponent on one of the two same-sign letters. A mixed cycle
using the omitted letter has order \(h,i,j,k\) with \(i,k\)
of one sign and \(j\) of the other. Deleting \(h\) by
\(X_h=0\) leaves the gap sequence \(2,1,1\) and gives exactly
(2) of the sign proof. The \((2,2)\) part is thus squarefree
in each set. Its restriction to \(L=K=0\) is injective, since
a squarefree quadratic divisible by a linear form using every
letter has zero coefficients of its linear quotient by testing
pure squares. This justifies removing the alternating cycles,
including the case of one negative letter.

For a shared middle letter, opposite incidence of an endpoint
in the two orientations would remove two pairs of cost at
least one, leaving a four-walk of cost at least \(D\).
For reversed endpoints across different middle letters the
same decomposition uses the two pairs through \(h\). If
the residual walk is not simple it splits into pairs. In
either event \(2+D>2D\). These are the two separate graph
restrictions needed in the proof.

The small-rank reduction uses \(d C\le 2C+\delta\le m_* C\)
for the positive height gap \(\delta\). The left inequality
comes from the degree-\(d\) term realizing the variation
order. The right uses a nonvanishing initial degree-\(m_*\)
coefficient. In the only problematic block of size four
with at least one even label and both signs, (8a) of
[the multiplicity proof](A_STRICT_PARITY_MULTIPLICITY.md)
retains at most a \(2,1\) distribution by reducing a largest
cluster first, giving at most two. In the all-odd case the
root sums have multiplicity at most four, with equality
forcing the top product of four linear factors. This is
incompatible with a regular linear divisor. Thus in the
remaining omitted-letter case the larger sign set has at
least three vertices.

## Coefficients and the one-negative-letter case

For both sign sets of size at least two, the identity
\(LQ_{12}+KQ_{21}=0\) for the cubic quotient is equivalent
to \(Q_{21}=LB,\ Q_{12}=-KB\). In differences of two
normalized columns of \(B\), vanishing of the oriented
coefficient for each pair gives \(2d_i+d_k=0\) or its
reverse. No nonzero real solution exists on three or more
indices with one such equation for every pair. The symmetric
orientation test on the other side then forces \(B=b_*LK\).
The mixed-sign Laplace coefficients in the rewritten polynomial
give \(\mathcal D R_P=aL,\ \mathcal D R_N=-aK\) because
the common derivative of \(L+K\) is zero. In the larger
sign set the disjoint source and receiver sets give a missing
undirected pair. No squarefree triple can contribute to the
mixed coefficient for this pair. Hence the coefficient of
\(L^2\) in the directional derivative vanishes. Each remaining
mixed coefficient tests exactly one possible arrow, forcing
all zero, followed by the pure cubes. The smaller sign set
now needs only this last test, valid even with two vertices.

For just one negative letter \(X\) with coefficient \(l=-S\),
use the notation of (4)–(5) of the sign proof. Direct
comparison gives the incoming sums
\[
 J_i=6l^2\lambda_i(d_i-u/l^3),\qquad
 R_{iii}=-\sum_{k\ne i}R_{iik},\qquad
 [X_i]\mathcal D R=2J_i.
\]
The last equality includes the two copies of the outgoing
sum in \(\partial_{\bf1}^2R\). In particular the pure
positive component of the Laplacian of \((L+lX)R\)
is \(L\mathcal D R+2\partial_{\lambda_P}R\).
For \(L^3 b\) it is \(6T L b+6 B_0L^2\).
After division of a mixed coefficient by
\(2\lambda_i\lambda_k\) the equality is
\[
 r_{ik}+r_{ki}+6S^2(D_i+D_k)
             =3T(d_i+d_k)+6B_0 ,
\]
recovering both factors of three in (5). A vertex that is
not a receiver gives \(D_i=0\). Two such vertices give
\(B_1=0\), and the positive coefficient \(6S^2\) in each
incoming sum rules out all receivers. A unique nonreceiver
would force at least two receivers with the same nonzero
\(D\). For those, \(6S^2+3\beta=6\beta\) would require
\(\beta=2S^2\), whereas \(0<\beta<S^2\). This exhausts
all cases.

The audit establishes the indicated exclusions conditional
on the common moving-family inputs. It does not establish
oddness by itself.
