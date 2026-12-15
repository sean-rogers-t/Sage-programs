# Independent check of the two singleton proof

This audit covers the [contact theorem](A_STRICT_CONTACT.md) for
\(n=2^k+2,\ k\ge2\). It takes as inputs the project's determinant
and generic alternating theorems and the basic deck classification.
It does not independently redo those earlier theorems.

## Correction during review

The alternant exponents must be \(M_j=\mu_j+(n+1)/2-j\) in
centered coordinates. An earlier version of the text added the
same shift to every \(\mu_j\). That would have given an incorrect
first gap and an incorrect parity in the twisted argument. Both
definitions are corrected. The checker was already using the
shifted gaps. An overall determinant translation cancels after
scalar normalization but an index-dependent shift does not.

## Geometry of the specialization

Label the \(m=2^k\) middle positions by the binary translation
group itself. The full tangent of the chosen fold sheet is the
direct sum of a trivial direction along the curve and one copy
of each nontrivial character. Thus the simultaneous Laurent
parameters in the proof cover the branch in full dimension.

Every value group is a finite-index enlargement of that of
the base, so a symmetry preserving the base valuations fixes
values. An invariant packet either lifts to points permuted by
the group or to a quadratic field. In the latter case inversion
forces all orders to vanish and fixes the residue point,
contradicting the varying target. If the packet splits, any
nontrivial twisting character occurs just once in the coordinates,
with opposite signs on the two halves. Equal ratios within each
half follow from the kernel acting transitively and the untouched
singleton. At any nonzero composite order the leading term has
two block dimensions times the two-letter character stripped of
its monomial. The two-letter factor and derivative have no
common nonzero root, so some coordinate would have a pole.
For an untwisted order, the singleton target functions are
linearly independent over constants, so log residue rules out
escape.

The inverse function theorem at a fold applies to the Jacobian
equation and transverse projection onto the tangent of the
image. These equations identify a unique formal lift, successively
over the Laurent parameters. The full image germ must agree
with the selected graph wherever it contributes. Thus one can
compare angular Taylor coefficients even when there are other
image branches at the special value.

## Checking the competing heights

For ordered blocks of sizes \(1,m,1\) the radial height is
bounded by the endpoint spread when both costs are at most one.
In a different order two top positions of opposite signs would
give absolute ratio greater than \(n-1\), by summing the
remaining strictly smaller entries. Each marked endpoint ratio
lies strictly between \(1/(n-1)\) and \(n-1\). For two top
positions of equal growth the log derivative of the two-letter
string has critical value \(g\) satisfying
\[
 g^2-(d+1-2u)g-du=0,\qquad u=z/(z-1).
\]
Indeed \(D_z u=u(1-u)\) and \(D_z(g+u)=(g+u)(d+1-g-u)\).
A real critical value gives \(0<u<1\), and the polynomial at
\(-1,d+1\) has values \((d+2)(1-u),(d+2)u\). Thus the large
assigned second entry cannot change sign. A zero of the string
gives a nonzero mixed entry and zero radial square, so the
projected Hessian has nonzero determinant there.

At a tied singleton and middle block, take a growing \(t\),
bounded \(s\). Expanding the alternant in the two singleton rows
gives complementary Vandermonde minors. Dividing by the common
Vandermonde in shifted exponents gives coefficients proportional
to \((M_i-M_j)/(V_iV_j)\), \(V_i=\prod_{k\ne i}(M_i-M_k)\).
The deformation in \(t^{-1}\) has cost \(M_1-M_2\) after removing
a unit. Bounded slope and the kernel with nonzero bounded-variable
component kill the first two angular derivatives of the leading
singular term to the orders used in the proof. The radial entry
drops to \(\mu_2-1\). A pole still occurs, so this is positive.
The second entry is \(\mu_1+n-1-(n-2)s/(s-1)\) in the limit.
A real ratio forces a negative real limiting \(s\), by positivity
at positive letters. Thus the second entry is strictly positive too.

## Twisted specialization

Here is a shorter check for a **single weight**. A twisted packet
forces \(a=b\) by its limiting slope. The two singleton derivatives
have orders \(P,P-e\) in the growing half-block letter. Matching
orders requires \(P=eA\). But \(P\) is even as twice the sum of
an even number of half-integral entries, whereas \(e\) is odd
and a self-dual order-two weight has odd \(A=2a\).
The angular argument is needed in comparison to a different
weight, where the selected \(A\) can be even.

For that argument a parity-changing swap is forced. With the
same parity the singleton minor vanishes at opposite letters.
A high odd exchange costs at least \(e\), uniquely at equality,
and similarly on the low side. The dual coefficient has opposite
sign by central inversion. The angular eigenvalues at this
order are opposite and nonzero since the variance change is
an odd sum times \(-e/b_0\). The three scalar directions have
one-dimensional kernel and the cubic along it is nonzero.
This test does not rely on the potentially canceling curvature
coefficient.

After the two implicit eliminations write the residual function
as \(e^{e\ell}J-e^{-e\ell}K\). A flat limiting graph would
require equality of the two summands at stationary points and
constant sum there. Thus \(JK=1\) with the stated normalization.
Setting the lower angular variables to the identity gives
\(C=H^{1-2e/P}\). Comparing highest terms and their nearest
simple lowerings after clearing the denominator gives a
contradiction. The replacement still has all shifted gaps
at least two even if several indices were passed.

At the untwisted fold the middle character is read through
\((f+p)\circ(Df)^{-1}\). Solving for \(f''(0)\) on the
positive half-line is unambiguous, and the multiplier at every
subsequent Taylor degree \(j\) is \(1-j(1+v/u)\ne0\).
Together with the corrected shift this checks all alternatives
in the proof. I reran [the exact comparisons](tools/check_a_strict_contact.py).
The geometric proof establishes uniformity in the labels.
