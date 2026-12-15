# The borderline binary quartic at \(c=1/3\)

This is a project deduction for the
[nonzero pairing test](A_STRICT_ALTERNATE.md). Retain
the real varying critical competitor of greater height.
Suppose \(c=1/3,\ m=2,\ d=3\) in the notation of the
[logarithmic obstruction](A_STRICT_ROUTE_LOG.md).
We show this is impossible. Here the ordinary harmonic
top-degree assertion requires care. We use a mixed
derivative of the **actual** log character instead.

## 1. The unscaled jet

Put \(g(X)=\epsilon^A\Phi(s\exp X)\), \(G=\nabla g\)
as in the primary test. The [scale estimates](A_STRICT_PINNED_CYCLES.md)
give \(p=0\). We have \(g(0)=\Gamma+o(1)\),
\(\Gamma=\lambda(w)/A\ne0\), where
\(w=-\operatorname{res}\dot{\log s}\).
Use independent letter variables extending by common translation.
Write \(L_i\) for the homogeneous part of degree \(i\) in the
formal log
\[
                     L(X)=\log(g(X)/g(0)).
\]
These are **unscaled** variables. The variation estimate on
\(\pi G(\epsilon^{1/3}X)\) gives order at least \(1-i/3\)
for the degree \(i\) part of \(\pi G(X)\), including the
constant term. We claim
\[
    L_1\longrightarrow\lambda(X)/\Gamma,\qquad
    L_2,L_3\longrightarrow0,\qquad L_4\longrightarrow F .
\]
Here limits mean reduction of integral coefficients.
Indeed \(G(0)=\lambda+O(\epsilon)\). Inductively through
\(l=2,3,4\) the degree \(l-1\) part of \(\pi G/g\)
gives \(\pi\nabla L_l\), of order at least \(1-(l-1)/3\)
since the lower scalar coefficients are bounded. Also
\[
   \partial_{-\dot{\log s}}L_l=-\dot L_{l-1}=o(1)
\]
because a bounded Puiseux coefficient has log derivative
of zero residue. Together these give the claim by
\(\lambda(w)\ne0\). In particular \(\partial_w F=0\).
Projection of \(\Gamma\nabla F\) gives the degree-three
part of the reduced transverse map. Thus \(F\ne0\) and
it depends only on the effective plane \(E\subset w^\perp\)
by injectivity of the projection there.

## 2. A mixed fourth derivative

For a determinant of the Weyl numerator with columns
evaluated at \(s_i\exp X_i\), let \(B\) be its unscaled
differentiation matrix in this column frame, so differentiating
column \(j\) expresses it by column \(j\) of \(B\).
Write \(P_{ij}=B_{ij}B_{ji}\) for distinct \(i,j\).
Use a superscript zero for the Weyl denominator.
We have the identities
\[
     L_{,ij}=P^0_{ij}-P_{ij},\qquad
              \partial_i\partial_j\log P_{ij}=2P_{ij}.       \tag{1}
\]
Commas now denote derivatives of the whole formal log.
Indeed the mixed log determinant derivative is \(-P_{ij}\)
by differentiation of the inverse. In Cramer's rule for
\(B_{ij}\) the numerator replaces column \(i\) with the
derivative of column \(j\), so it is independent of \(X_i\).
Likewise the numerator for \(B_{ji}\) is independent of
\(X_j\). Only the two determinant denominators contribute
to the mixed log derivative of the pair product. Log
derivatives in (1) refer to nonzero products. This also
proves the pair identity used in the
[pin analysis](A_STRICT_CHANGE_PAIR.md).

Call two letters tied if \(w_i=w_j\). On a tied pair
\(P^0_{ij}(0)\) is a unit, by the denominator formula
\(-s_i s_j/(s_i-s_j)^2\) and \(p=0\), and all of its
derivatives are bounded. The first identity in (1) and
§1 give equality in residue of the two pair products at
zero and of their first derivatives there. The second
identity for both products then gives equality in
residue of their mixed second derivatives. Consequently
\[
                             F_{,iijj}=0
                         \quad\text{on every tied pair}.       \tag{2}
\]

## 3. Few tied letters

Use the drift
\(D(X)=\sum_{\alpha>0}\alpha
 (s^\alpha e^{\alpha(X)}+1)/(s^\alpha e^{\alpha(X)}-1)\).
Its residue, denoted \(D_*\), is regular in the formal
neighborhood because \(p=0\). Dividing the radial
Weyl equation by the scalar gives
\[
            \Delta L+\nabla L\cdot\nabla L
                         +D\cdot\nabla L=\kappa .
\]
Taking the degree-one and degree-two terms in residue yields
\[
        (D_*'(0))\lambda=0,\qquad
         Q:=\operatorname{Hess}\Delta F
                  =-\Gamma^{-1}\operatorname{Hess}
                       (D_*\cdot\lambda)(0).                 \tag{3}
\]
The untied terms of \(D_*\) are constant. Thus \(Q\)
is supported on equal-growth blocks. The off-diagonal
entry of \(Q\) on a tied pair is a nonzero scalar times
\[
                 (\lambda_i-\lambda_j)z(z+1)/(z-1)^3,
                 \qquad z=\operatorname{res}(s_i/s_j).
\]
It is nonzero unless \(z=-1\). A block of size two is
impossible by the first identity in (3), since the first
derivative of the drift factor never vanishes at such a
ratio. Each larger block has no zero row in \(Q\),
since the initial ratios in each block are distinct,
with at most one opposite for any given letter.

There must be a nonsingleton block, since otherwise the
leading face is a single monomial. Each nonsingleton
block contributes a nonzero real symmetric matrix of
trace zero to \(Q\). Indeed on that block the variable
drift \(D_B\) from the internal positive roots satisfies
\(\Delta D_B=-D_B' D_B\) as for the
[full denominator](A_STRICT_ALTERNATE.md). This follows
by differentiating the Laplace eigenfunction equation
for the block denominator in logarithmic form, using
\(D_B=2\nabla\log\mathcal D_B\). The first equation of
(3) holds on each block, giving the asserted trace.
Hence each such block contributes rank at least two.
Since \(\operatorname{im} Q\subset E\) has dimension
at most two, there is exactly one, and it spans \(E\)
in the sense that its image equals \(E\).

For its indices write \(u_i=\operatorname{pr}_E e_i\).
They are all nonzero by the row calculation, and outside
the block the projections are zero. At most three distinct
projective directions occur. Otherwise for every such \(i\)
the binary quadratic \(\partial_{u_i}^2 F\) vanishes in
at least three distinct directions by (2). Thus it is
identically zero. The squares of any three distinct
directions span the symmetric square of a plane, so
\(F\) would vanish.

Moreover no direction occurs more than twice. If
\(u_i\parallel u_j\) for different indices, (2) gives
\(F_{,iiii}=0\) as well. Therefore \(Q_{ii}=\sum_s
F_{,iiss}=0\), and \(Q_{ij}=0\) by parallelism.
Such a pair must be opposite, so no third index is possible.
The block has size at most six.

## 4. Contradiction

The only nonsingleton block has distinct leading letters.
The [real alternant multiplicity bound](A_STRICT_PARITY_MULTIPLICITY.md)
puts the face multiplicity at most three. But §1 gives
bounded coefficients of the original scalar \(g\) through
degree four, by exponentiation and boundedness of \(g(0)\).
Multiplication by the strictly positive power of \(\epsilon\)
measuring the excess height recovers the face in residue
and kills all these coefficients. This contradiction
excludes the borderline case.
