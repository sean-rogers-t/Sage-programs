# Independent check of the quartic at scale one third

I checked the [borderline binary proof](A_STRICT_SECOND_BINARY.md)
in the [angular comparison](A_STRICT_ALTERNATE.md). The argument
is valid with real leading letter ratios, the nonzero pairing,
and higher competing height as stated. It avoids requiring an
ordinary harmonic quartic at this specific scale. These are
internal project calculations.

## Order and radial control

The [pin bound](A_STRICT_PINNED_CYCLES.md) makes \(p=0\) at
\(c=1/3\). Let \(W=-\epsilon\partial_\epsilon\log s\),
\(w=\operatorname{res}W\), and \(\Gamma=\operatorname{res}g(0)\).
Put \(L=\log(g(X)/g(0))\). With a dot denoting logarithmic
parameter differentiation, the exact identity is
\[
          \dot L(X)=-W\cdot(\nabla L(X)-\nabla L(0)).
\]
Thus for homogeneous degree \(l\ge2\) one has
\(\partial_W L_l=-\dot L_{l-1}\). Inductively the right
side is of positive order, since differentiation preserves
positive powers and kills the constant. Each degree \(j\)
of \(\pi G(X)\) through three has order at least \(1-j/3\).
Division by \(g(X)\) preserves these bounds successively
since its constant is a unit and its lower coefficients are
bounded by the induction. Together \(\pi\) and pairing with
\(W\) have a bounded left inverse because
\(w\cdot\lambda\ne0\). The full log coefficients through
degree four are therefore bounded, the quadratic and cubic
reduce to zero, and \(F=\operatorname{res}L_4\) is killed by
\(\partial_w\).

In degree three, every lower transverse coefficient in the
product \(\pi G=g\pi\nabla L\) has positive order, so
\(\Gamma\pi\nabla F\) is exactly the leading transverse
cubic. Its values lift uniquely into \(w^\perp\). Hence
\(F\) is a nonzero homogeneous quartic on the same effective
plane as the lifted cubic.

## Mixed derivatives

Write \(A\) for the numerator evaluation matrix and
\(P_{ij}\) for the product of the two opposite off-diagonal
entries of its differentiation matrix. Then
\(\partial_i\partial_j\log\det A=-P_{ij}\).
For the differentiation matrix entry in row \(i\), column
\(j\), Cramer's rule replaces column \(i\) by the derivative
of column \(j\). That numerator loses all dependence on
\(X_i\). The opposite numerator loses \(X_j\). Consequently
\[
           \partial_i\partial_j\log P_{ij}=2P_{ij},\qquad
           P_{ij}\partial_i\partial_j P_{ij}
                  =(\partial_i P_{ij})(\partial_j P_{ij})
                                      +2P_{ij}^3 .
\]
The sign and factor two come from the two copies of
\(\det A\) in the denominator. The same equation holds
for the reference matrix. On tied pairs the reference
product is a unit. Vanishing quadratic and cubic log
residues for the character give the same residues for
the two products and their first derivatives. The
displayed equation now gives agreement of mixed second
derivatives and \(F_{,iijj}=0\). No control of a single
off-diagonal matrix entry is required.

## Trace and the support plane

In common-translation invariant coordinates, taking the
linear and quadratic terms of the radial log equation gives
\[
 D_*'(0)\lambda=0,\qquad
      Q=\operatorname{Hess}\Delta F
        =-\Gamma^{-1}\operatorname{Hess}(D_*\cdot\lambda)(0).
\]
This uses vanishing of the quadratic and cubic log residues
also in the differentiated drift terms. A pair of distinct
growths contributes a constant drift. On a tied pair with
ratio \(z\), two log derivatives of \((z+1)/(z-1)\)
give \(2z(z+1)/(z-1)^3\). Thus the off-diagonal \(Q\)
entry is \(2\Gamma^{-1}(\lambda_i-\lambda_j)z(z+1)/(z-1)^3\).
The first derivative \(-2z/(z-1)^2\) excludes a two-slot
block by the first drift equation.

For an internal denominator \(\mathcal D_B\), put
\(L_B=\log\mathcal D_B,\ D_B=2\nabla L_B\).
Differentiating the constant
\(\Delta L_B+\nabla L_B\cdot\nabla L_B\) gives
\(\Delta D_B=-D_B'D_B\). Hence each block's trace in \(Q\)
is zero, since \(D_B'\) is symmetric and kills the restricted
weight. Every block of size at least three has a nonzero
off-diagonal entry in each row, since all leading letters
there are distinct and only one can be opposite to a
given one. Each contributes rank at least two. A higher
competing height requires at least one nonsingleton block
by the exposed face equation. The effective plane
therefore equals the row span of a single such block.

The orthogonal projections of the block coordinate vectors
to this plane are all nonzero. Four distinct projective
directions would make each directional second derivative of
\(F\) along one of them a quadratic vanishing on three
distinct lines. This would kill all second derivatives
by spanning the symmetric square. Moreover a repeated
projective direction makes the pure fourth derivative there
zero by the pair test. Hence the diagonal \(Q\) entry is
zero after summing mixed fourth derivatives, using zero
projections outside the block. Parallelism then gives zero
for the corresponding off-diagonal entry too. This is
possible only for opposite letters, so at most two letters
occupy each direction.

There are at most six slots in that block. The distinct-letter
[real multiplicity bound](A_STRICT_PARITY_MULTIPLICITY.md)
gives multiplicity at most three, and the other blocks
contribute monomial units. But the positive excess-height
power kills all bounded scalar coefficients through degree
four when taking the exposed face. This yields the stated
contradiction.
