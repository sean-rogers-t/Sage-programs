# Audit of the positive angular ranks and the unit radial order

This internal audit checks the interfaces between the primary
comparisons and the later exclusions for a real competing family
of greater height in [the second window](A_STRICT_SECOND_SESSION.md).
Here \(r=n-1,\ n\ge7\). Write \(c\) for the largest velocity order,
\(k\) for its multiplicity and \(m=k+1\). The angular-only and
joint definitions of \(c\) are different. Use the angular-only
definition when \(\lambda(w)\ne0\).

## Input from the chart

Use (1) and (2) of [the primary chart](A_STRICT_PARITY.md).
Only the real generic family and the two identities are needed.
Over the real closure of the angular function field, real Puiseux
series with arbitrary common denominator suffice. The root ratios
are real and the letter representatives can be rescaled to be real.
No choice of real simply connected lift is required. The marked
normal determines the image of the projected first target on the
reciprocal sheet \(M\). The Hessian of the weighted product there
is definite modulo the radial line by the positive weighted
variance. This property persists for the formal flows, by using an
ordered iterated Laurent field of parameters.

The finite pole bound for Taylor coefficients follows directly
from the finite list of weights. With the normalization fixed in
the chart, \(g=\epsilon^A\Phi,\ G=Dg,\ W=-\dot{\log s}\) give
\[
 (A-\dot{\ })g(0)=W\cdot G(0),\qquad
 A\partial g(0)=\dot G(0)\cdot\partial\log s
                         +W\cdot\partial G(0).
\]
Consequently \(g(0)\) is bounded, its residue is
\(\lambda(w)/A\), and \(\lambda\cdot\partial\log s=O(\epsilon)\).
Higher pole order of the competing highest monomial puts the
leading units in the singular locus of its exposed face, by the
exposing Euler derivative. The [reduced-face proof](UNIVERSAL_TORUS_DECK_THEOREM.md)
applies since every edge is a simple root string after moving
its endpoint to the highest weight, and remains reduced after
a finite torus cover. Thus that locus has codimension at least
two. The \(\lambda\)-monomial on the leading units is fixed by
the angular identity, taking a power if necessary. When
\(\lambda(w)\ne0\), scaling by \(w\) on the singular locus
varies it. This extra dimension loss is precisely what gives
\(c>0\) for the angular-only velocity matrix.

## Positive angular rank

I rechecked the [angular](A_STRICT_ALTERNATE.md) and
[joint](A_STRICT_ALTERNATE_RADIAL.md) comparisons, including
the [earlier geometric audit](A_STRICT_ALTERNATE_REVIEW.md).
The fast motions have reduced source and full retained output
rank \(k\). The projected rank \(j\) is \(k\) in the first test
and either \(k\) or \(k-1\) in the second. The following checks
use \(j>0\).

* The corrections freezing the displacement plane use coefficients
  of orders at least \(c-\beta_i>0\) on slower derivations of
  orders \(\beta_i\). The displaced parameter has ratio
  \(1+O(\epsilon)\) to the original one. Differentiating its
  log by any original joint derivation gives \(O(\epsilon)\),
  so even the coefficient of the new scaled radial column in
  the chain rule is integral. Comparing below order \(c\)
  preserves the slow span. In the angular-only test include the
  unscaled radial column in that span. The symmetry calculation
  then keeps the output variation in the stated fixed plane.
* If the earliest variation order \(a\) is below one, the reduced
  source family fills a hypersurface because its rank is \(k\)
  and a nonzero polynomial gradient vanishes on it. Its prime
  can be taken real by conjugation. For \(a\le0\) weighted
  spherical orthogonality excludes the resulting real square.
  For \(a>0\) the full gradient reduces to \(\lambda\), hence
  \(c>p\) by the moving wall test. With \(p>0\) the drift bound
  is \(a\le2(c-p)\). With \(p=0\) in the angular-only case
  it is \(a\le3c\), since vanishing first and second drift
  derivatives paired with \(\lambda\) would exclude every tied
  pair. These bounds apply also at \(a=1\). At \(a=3c\) the
  first drift derivative kills \(\lambda\) in residue, so
  \(\Delta d=-(Dd)d\) makes the iterated Laplacian of the
  leading potential zero. This excludes a quartic quadratic
  square. In all cases of earlier variation only a hyperplane
  of multiplicity two or three remains.
* For a nonradial hyperplane normal, the actual conormal
  corrected into the frozen plane has generically nonzero
  last component by curvature. Removing slower columns costs
  \(O(\epsilon^{c-\beta_i})\) on the scaled Jacobian. The
  extra radial correction in the angular-only test costs
  \(O(\epsilon^c)\). Together with the bounded tangent
  derivatives this controls the whole restricted Jacobian.
  Multiplicity two is impossible, and multiplicity three gives
  rational output via the simple lifted root of the last
  diagonal Hessian entry.
* For a radial normal in the joint test the quadratic case uses
  the radial gradient entry instead. For the pure cubic, put
  \(D=1-a\) and shift by the lifted zero of the second radial
  derivative. The shifted radial variable of order \(b\) first
  affects angular outputs at order \(3b\) in the integral
  potential. For \(3b<D\) the residue root is rational by
  cancellation, and the lifted root changes the variable by
  \(O(\epsilon^{D-b})\), harmless against the mixed derivative
  of order at least \(2b\). For \(3b>D\) the outputs are
  polynomial. At equality they are integral in a field of degree
  at most two over the rational parameter field. The reciprocal
  letters are integral units by the differences and product
  identities. At most two divisors above infinity imply
  multiplicative rank at most one modulo constants. This yields
  only a constant or a moving rational curve.

All rational alternatives contradict the regular top form on
\(M\). The family passes through the original generic target,
so dominance over \(\mathbb C\) survives even if a rational
expression has a denominator there, by clearing target identities
in the formal field. When parameters outnumber the angular rank,
a general affine cut to that rank retains dominance by keeping
the cut parameters in the base. The same argument forces the
polynomial map \(P\) at \(a=1\) to have full generic rank.
Its determinant in the \(m\) effective variables vanishes on
the family by the corrected conormal. Hence the family fills
a prime \(S\), since its rank is \(m-1\). Its parameter
differentials span the tangent at the generic point, so the
computed angular rank and curvature apply to \(S\) itself.

## Matching the degree bounds

In [logarithmic projection](A_STRICT_ROUTE_LOG.md), the
normalized normal times the top differential is a wedge of
logarithmic differentials with regular coefficients after
pullback, and is regular at affine divisorial centers by the
reciprocal units. Factoring out the base volume preserves the
logarithmic structure. Indeed one uses the differentials of a
base transcendence basis as part of the residue frame, with the
uniformizer differential \(ds/s\) as the remaining normal
generator. In particular a further wedge with \(dX_\ell\) at a
place of ramification index \(e\) costs at most \(e\) additional
orders, since \(s^eX_\ell\) is regular. This detail is needed
at equality. The trace estimate uses order \(e-1\) of the
pulled-back local volume, so a logarithmic pole traces to at
worst a logarithmic pole. Interpolation in the monic coordinate
then gives the stated polynomial degree bounds, with no
smoothness assumption on the projective closure.

Write \(d=\deg P\). For \(j=k\), applying the transposed
Jacobian to the resulting polynomial numerator contradicts
generic invertibility if \(d\le m\). For \(j=k-1>0\) the
cut gives the same contradiction for \(d<m\). At \(d=m\)
the matrix from the extra wedges has image along the normal
and rows along the tangent kernel line of the angular map.
The two identities (2) of that proof use symmetry only in the
joint test. Their compatibility (3) forces the second constant
map to be scalar on \(K_0\), since the projected normal lines
are dense by curvature. The first map cannot be invertible,
by \(\lambda^t U=0\). Hence \(u^tJ|_{K_0}=0\) for a fixed
nonzero \(u\). One may choose \(u\) real, since this is a
linear system in \(u\) with real coefficients. The harmonic
top gradient in the joint test thus loses a variable.

The [cycle proof](A_STRICT_SECOND_CYCLES.md) gives at least
\(d\) essential variables in the top potential for \(d\ge4\).
I checked the [pinned estimates](A_STRICT_PINNED_CYCLES.md),
the comparison with the full potential and the path exchanges
in the [cycle audit](A_STRICT_ROUTE_CYCLES.md). In particular,
translating at \(t=0\) preserves the top degree, and for the
projected test the full homogeneous gradients in the compared
degrees take values in \(w^\perp\), where projection is
injective. Thus both logarithmic bounds contradict the cycle
bound, including the equality case.

In degree three the logarithmic bounds alone leave only
\(m=2,\ j=k\) and \(m=3,\ j=k-1\). The differentiated drift
makes the cubic harmonic except possibly when
\(\lambda(w)\ne0,\ p=0,\ c=1/3\). In the harmonic case the
binary argument uses a pole of a nonconstant reciprocal
difference. The constant product forces a vanishing letter,
and the reciprocal sum forces at least two of largest positive
order. Their difference cannot vanish identically by dominance.
Its top form has only real projective zeros, incompatible with
the binary critical determinant. The three-variable equality
reduces to that binary argument when \(u\cdot\lambda\ne0\),
and to determinant factors of degree at most two otherwise,
below the regular-form degree bound three. At the exceptional
scale the [mixed fourth derivative](A_STRICT_SECOND_BINARY.md)
and [its audit](A_STRICT_ROUTE_BINARY.md) apply. They only
need the distinct-letter version of the
[real multiplicity theorem](A_STRICT_PARITY_MULTIPLICITY.md).
Thus I found no remaining positive-rank case.

## Zero angular rank at the unit radial order

Assume \(\lambda(w)=0,\ j=0,\ c=1\), and mark at
\(A=A_\lambda\ge A_\mu\). Now \(C\) denotes the largest
order of the pure angular columns. All such orders are
strictly below one, and their normalized residues are
independent of \(w\). Otherwise cancellation with the
scaled radial column would raise a joint order above one.
They are in \(K=\ker\lambda\) by the angular scalar identity.
If \(C=0\), the leading units and scaling by \(w\) would give
a family of rank \(r-1\) in the singular face locus of
dimension at most \(r-2\). Thus \(0<C<1\).
The nonconstant full gradient at displacement scale \(C\)
has order \(a\le C\) by \(D^2g(0)W=A\lambda+O(\epsilon)\).
Write \(\gamma=\nu g(0)>0\), possibly infinite.

**At \(a=C\)** the [second angular contact](A_STRICT_ALTERNATE_FOLD.md)
forces the leading potential to be divisible by \(\lambda X\)
and have degree at least four. Its two implicit equations
have leading determinant \(-\kappa^2\ne0\). The slope
Hessian with nonzero constant determinant would put the
reciprocal letters in an integral extension of degree at most
the angular multiplicity, one too few divisors above infinity
to sustain the required rank. If the determinant is identically
zero, a least-degree relation on the gradient gives an affine line
of constant slope. The two stationary equations have invertible
Jacobian, so the formal branch on a real specialization agrees
with the analytic branch. Constant product on the bounded
chamber continues along the line since an endpoint would retain
all strict inequalities. The eventual average of its vertices
gives positive polynomial signed letters with bounded product,
hence constant letters. This contradicts rank.

The drift gives \(p\le C/2\). For \(\gamma>p\), the
[quartic identity](A_STRICT_QUARTIC.md) rules out degree four
or higher. In the rank-one perturbation at
\(\gamma\ge C\), including a translated center when the original
scalar vanishes, the mixed cubic forces \(MU\) constant on
active rows. One must keep the full \(M^2U\), including paths
through an omitted index. The remaining quartic is killed by
divisibility and the two-letter test. For \(\gamma\le p\)
the [sign partition](A_STRICT_SIGN_CYCLES.md) applies even
at \(\gamma=p=C/2\). At the pair tie the negative reference
sign and the product of opposite-sign linear coefficients
reinforce. I checked the two arrow restrictions with an
omitted letter and the mixed Laplace identity (5), including
the extra \(\partial_{\mathbf1}^2\) in that slice, against
the [sign audit](A_STRICT_SIGN_CYCLES_REVIEW.md). The larger
active sign set has at least three slots in the stated ranks.

**At \(a<C\)** the [earlier pin calculation](A_STRICT_ALTERNATE_PINS.md)
gives \(0<p<C,\ \delta=C-p\le a\le2\delta\). Here the
repeated factor at the earliest order is \((\lambda X)^2\)
since the angular motions together with \(w\) project onto
\(K\). The upper bound comes from the drift derivative.
Below it the leading potential is purely quadratic, giving
the lower bound by the trace equation.

* For \(\gamma>p\), put \(m=\min(C,2\delta,a+1-C)\)
  locally. The lower terms are pure squares by the augmented
  motion and \(a+\gamma>C\). The [omitted-index argument](A_STRICT_OMITTED.md)
  covers the zero entry. In its small-\(t\) case the shifted
  center, when needed, changes that gradient entry by order
  at least \(m\), since lower squares omit it. Thus \(2H_0\le m\)
  suffices for the pair bound, and the two omitted-row products
  can be balanced. In the strict case \(m=2\delta<\min(C,a+1-C)\)
  I checked the correction in (6) there. The \(i,i,j\) derivative
  acquires \((A_i-A_j)B_i/\lambda_i\) after both divisions,
  giving \(A_i f_j-A_j f_i\) modulo single-index terms after
  antisymmetrization. The rank-four diagonal bound leaves at
  least two vanishing \(A_i\)'s. In the final large cluster
  case the \(n-3\) collision roots plus a hypothetical triple
  root at zero exceed the one-slot numerator degree \(n-1\).
  With all entries active the divided differences of the pin
  proof have no correction. In the other threshold cases the
  lift and Schur complement in §4 there preserve the conormal
  estimate since the third derivatives have order strictly
  greater than \(a\) and the substitution error has order
  at least \(1-a\). Both nonzero slopes and the zero slope
  at \(C+\theta=1\) reduce to the previous contact arguments.
* For \(0<\gamma\le p\) the [chord test](A_STRICT_ALTERNATE_CHORDS.md),
  §4, gives the pure quadratic and cubic jet at \(p\).
  In the minimal-order step, all lower coefficients are
  multiples of \(x^2\) for \(x=\lambda X/\|\lambda\|\).
  The projected angular equations and the radial identity
  make the coefficient at the threshold vanish on \(K\).
  For a chord on a longest contributing cycle both swapped
  walks have length at least three, so the strict comparison
  for nonsimple walks forces equal path lengths. At length
  four the two possible orientations of a common triple
  are incompatible by the two-pair bound, justifying the
  use of the [omitted-letter calculation](A_STRICT_CONTACT_CYCLE_FACTOR.md).
  The resulting degree bound three lets the same two Schur
  arguments handle the slope cases. For zero slope before the
  tie, the normal derivative also vanishes on \(K\). This
  either contradicts minimality or gives the required jet at
  \(2\delta\).
* The [moving-matrix identity](A_STRICT_DEFORM_PIN.md)
  uses only this jet through degree three. The commutator
  in (2) gains \(p\) orders on each entry, strictly more than
  \(p-\gamma\), including \(\gamma=p\). For the second weight
  the sum \(BRW+R(BW-WB)+BWR\) expands to
  \(B^3W^2-B^2W^2B\), so diagonal and pair integrality suffice.
  The two real variance moments force constant active growth.
  A remaining isolated zero letter has gap at least \(n/2\)
  by \(A_\lambda\ge A_\mu\), and its shifted frequency gap
  is at least two. Thus the strict [minor exchange](A_STRICT_DEFORM_HEIGHT.md)
  applies at \(C<1\). The initial scalar there is a nonzero
  constant in the displacement variables since
  \(0<\gamma\le p<C\) and the gradient is bounded.
  The predicted gradient sum has initial order
  \(\gamma\in(0,1)\) even after specialization to zero
  displacement, contradicting the prescribed target.

I found no unresolved implication in these ranges. The
height ordering matters in the last step. This audit
does not address \(j=0,\ c>1\), the lifting of packet
permutations, or the global identification of branch divisors.
