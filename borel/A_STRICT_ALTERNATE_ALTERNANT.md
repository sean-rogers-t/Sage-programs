# Affine factors of a scaled alternant with a common generator

This is a project deduction for the
[strict type A comparison](A_STRICT_SESSION.md). The argument
uses column lattices, rational normal curves and independent
permutation of roots. It applies before any sign or reality
assumption. The Weyl numerator of the actual character has the
required common generator. All fields have characteristic zero.

## A lattice for the initial determinant

Over a ramified series field, let \(v_1,\ldots,v_n\) be vectors
and \(M\) a linear map of their \(n\)-dimensional space. Assume all
eigenvalues of \(M\) have strictly positive order, allowing zero.
Suppose the series
\[
                 \det[\exp(X_j M)v_j]_{j=1}^n
\]
is nonzero. Give the independent \(X_j\) weight zero. Its
first nonzero coefficient in the valuation is, up to a nonzero
scalar, a polynomial
\[
                D(X)=\det[\exp(X_j B)c_j]_{j=1}^n              \tag{1}
\]
with a **single nilpotent** \(B\) on the residue space.

Indeed take candidates \(M^h v_j\), \(0\le h<n\), in each slot
\(j\). The characteristic equation expresses higher candidates
integrally in terms of these, with coefficients of strictly
positive order. Therefore a choice of one per slot forming a
basis exists. Fix such a choice \(e_j\) of least determinant
order. Give the arrow \(j\to i\) cost the lowest order of the
\(e_i\)-coefficient of any candidate in slot \(j\).

There is no negative directed cycle. Otherwise take a shortest
one and, on its vertices, one of minimum cost \(b<0\) through
all of them. This minimizing cycle is unique up to rotation.
Indeed if two exist, follow a differing arrow and return along
the other cycle to split off a shorter cycle. Split the balanced
remainder into simple cycles. At most one has the original
length, and all shorter ones have nonnegative cost. Thus the
total is at least \(b>2b\), impossible. For a loop the assertion
is immediate. Now replace each basis column on the cycle by a
candidate attaining its arrow cost. The corresponding determinant
in the basis has a unique least term of cost \(b\), since any
other permutation is a more expensive cycle or a product of
shorter cycles. This contradicts the minimum choice of the basis.

Take shortest-path distances \(p_i\) from an added vertex having
zero-cost arrows to every vertex. Each candidate in slot \(j\)
multiplied by \(\epsilon^{p_j}\) belongs to the valuation-ring
lattice with basis \(\epsilon^{p_i}e_i\), by the distance
inequalities. This lattice is stable under \(M\), and its reduction
gives a nilpotent \(B\) by the characteristic equation. Reduce also
the scaled initial columns to \(c_j\). The determinant in (1) is
nonzero by the particular basis choice, looking at the monomial
of the selected orders. This proves the assertion. A change of
uniformizer only changes the initial scalar.

## A linear factor is the whole determinant

Let \(n\ge4\) and \(D\ne0\) as in (1) over an algebraically
closed field. Suppose \(D\) is divisible by
\[
                       a+\sum_j \lambda_j X_j                \tag{2}
\]
with the \(\lambda_j\) pairwise distinct, at most one zero.
Then \(D\) is a constant multiple of (2).

First, simultaneous translation of all \(X_j\) preserves \(D\),
as \(\det\exp(tB)=1\). A moving family of different linear factors
is impossible, so \(\sum\lambda_j=0\).

For a set \(I\) let \(W_I\) be the span of the columns
\(\exp(xB)c_i\), \(i\in I\), as \(x\) varies. Equivalently these
are the cyclic spaces of the columns taken together. The spaces
are \(B\)-stable and \(\dim W_I\ge |I|\) by \(D\ne0\).
If a nonempty proper set has equality, the determinant factors
as the determinant on \(W_I\) times the determinant on the
quotient, using disjoint variable sets. Thus all the nonzero
coefficients of (2) must occur in one part. The other part has
just one slot, and its determinant is constant since a nilpotent
in dimension one is zero. Pass to the part containing the factor.
There are still at least three slots. Now every proper nonempty
subset satisfies
\[
                         \dim W_I\ge |I|+1.                  \tag{3}
\]
In fact when a part has been discarded all surviving coefficients
are nonzero, so no further splitting is possible. Retain \(n\)
for the number of current slots.

Choose \(i\) with \(\lambda_i\ne0\). On the hyperplane (2)
the remaining \(X_j\) are independent, and the corresponding
\(n-1\) columns generically span a hyperplane. Write \(l\) for
its annihilator in the projective dual. **This \(l\) varies
dominantly.** To check it, fix another \(j\ne i\). Modulo the
other \(n-2\) columns, the \(j\)-curve spans a vector space
of dimension two for their general parameters. One needs two
independent representatives in \(W_{\{j\}}\), and one each from
the other \(n-2\) spaces. The dimension conditions are exactly
provided by (3), allowing the \(j\)-space twice. For completeness
the representative criterion follows by induction. A proper
nonempty sublist whose span dimension equals its size is solved
first and the remaining list passed to the quotient. Without
such a sublist take a nonzero vector in the last space and
pass to its quotient, preserving all required inequalities.
Since actual curve values span each space, multilinearity yields
the same independence for general actual parameters. Thus the
projected \(j\)-curve in the projective line is nonconstant.
Its generic derivative is nonzero by separability, so
\(l(\partial_{X_j}\exp(X_jB)c_j)\ne0\). This holds for every
\(j\ne i\). Differentiating the annihilation identities now gives
independent derivatives of the projective covector \(l\).

By divisibility, the final column also belongs to this hyperplane.
We have for a general \(l\) a selection of roots of
\[
                   f_j(x)=l(\exp(xB)c_j)
\]
satisfying (2). If \(m_j\) is the highest index for which
\(B^{m_j}c_j\ne0\), then \(m_j\ge1\) by (3). The curve is
rational normal of degree \(m_j\) in its own projective span.
Indeed its coefficients \(B^h c_j/h!\) are independent up to
that index by nilpotence.

### Independent root exchanges

For every curve of degree at least two the discriminant of its
hyperplane sections is an irreducible hypersurface in the ambient
projective dual. This follows directly by prescribing a double
root and then varying its location. The coefficients of the
binary form of degree \(m_j\) are independent linear coordinates
up to a common projective factor. The general discriminant point
therefore has one simple double root at finite \(x\) and all other
roots simple. It is smooth and its conormal recovers the point
\([\exp(xB)c_j]\), by differentiating \(f_j(x)=0\) with
\(f'_j(x)=0\). Consequently two discriminants agree only if the
two projective curves agree. The locus of a root at infinity is
a hyperplane, different from each nonlinear discriminant by the
varying conormal. A small meridian at a general discriminant
point exchanges just two roots for that curve and acts trivially
on the other distinct curves. Its conjugates give all two-root
exchanges on that curve. Indeed the general binary form gives
the full symmetric group by taking the roots independently and
passing to the elementary symmetric functions. Adjoining the
extra independent linear parameters of \(l\) does not change
this action. Equivalently one may take geometric inertia in
characteristic zero, by the same local simple-double-root
calculation.

When projective curves coincide, their parametrizations here
are translations of one another. Their dense affine orbits
of the common one-parameter group intersect, and a nonconstant
such parametrization is injective. Thus the root labels can
be compared by fixed translations. Any two selected slots with
nonzero \(\lambda_j\) use **distinct** translated roots, since
an equality would impose another affine relation on (2), whose
support has at least three slots. A transposition of two roots
would change the affine sum by a nonzero multiple of their
difference if one is selected with nonzero coefficient and the
other is unselected, or if both are selected with different
coefficients. All such coefficients are distinct, and slots
with zero coefficient can simply be ignored. Hence no slot
with nonzero coefficient has \(m_j\ge2\).

It follows that \(D\) is multiaffine in the variables occurring
in (2). Dividing by that factor leaves a polynomial involving
at most the one omitted variable. Translation invariance makes
it constant, proving the claim.

## Consequence for a zero radial pairing

Use the [primary chart](A_STRICT_ALTERNATE.md) and allow any
positive displacement scale \(b\). Write \(g(X)=\epsilon^A
\Phi(s\exp X)\). The first nonzero coefficient of
\(g(\epsilon^b X)\) is a polynomial \(H\), since the sum of
exponentials is finite. Its product with the initial denominator
Vandermonde is of the form (1), times a scalar. Indeed take
\(M=\epsilon^b\operatorname{diag}(\mu_i+(n+1)/2-i)\) and the
actual initial alternant columns at the competing letters. A
common scalar for all vector letters is immaterial after centering.
The initial denominator is a product of affine linear root forms,
one for each pair whose ratio is one to order at least \(b\).
This follows directly by subtracting the two exponential letters
in each Vandermonde factor. The calculations on sum-zero
displacements extend to all coordinates by translation invariance.

Thus if \(H\) vanishes on **any affine hyperplane of normal
\(\lambda\)**, it is linear and there are no root walls of
order at least \(b\). Here strict dominance supplies the
pairwise distinct entries of \(\lambda\). In particular suppose
the full scaled gradient is bounded at scale \(b\), that
\(\nu g(0)>b\), and that the leading potential on a family
filling the hyperplane \(\lambda X=0\) is constant. Then
the scaled gradient reduces to \(\lambda\) everywhere.
Indeed its value at zero is \(\lambda\), so the potential
first occurs at order \(b\), with zero constant term. This
last test requires that the leading value vanish on the entire
hyperplane, which is an extra condition on a family. The
affine-factor result alone makes no general oddness assertion.
