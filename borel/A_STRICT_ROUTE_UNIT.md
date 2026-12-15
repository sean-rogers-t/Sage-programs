# A short height test for earlier variation at unit radial order

This project deduction shortens the [unit-order comparison](A_STRICT_ROUTE_INTERFACES.md).
Use a real competing family in the [marked chart](A_STRICT_PARITY.md)
for strictly dominant \(\mathrm{SL}_n\), \(n\ge7\), marking at
height \(A=A_\lambda\ge A_\mu\). Assume competing monomial
height \(H>A\), \(\lambda(w)=0\), and \(j=0,\ c=1\) in the
[joint test](A_STRICT_ALTERNATE_RADIAL.md). Write \(C\in(0,1)\)
for the largest pure angular order and \(p\) for the maximal
pin order. The normalized angular residues are independent of
\(w\), by §1 of [the second contact](A_STRICT_ALTERNATE_FOLD.md).
Let \(g(X)=\epsilon^A\Phi_\mu(s\exp X)\), \(G=\nabla g\) and
\(\gamma=\nu g(0)>0\), allowing infinity. Set
\(W=-\epsilon\partial_\epsilon\log s\), \(w=\bar W\).

## A three-jet contradiction

Suppose \(0<p<C\), \(G(\epsilon^C X)\) is bounded and the
first three positive degrees of the scalar at scale \(p\)
satisfy
\[
 \epsilon^{-p}(g(\epsilon^p X)-g(0))
    =L+\tfrac12 k L^2+\tfrac12 L^2 B(X)+o(1),
                      \qquad L=\lambda X,
\]
through degree three, with \(B\) linear. I claim this is impossible.

By the [weighted comparison](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md),
§5, \(w\) is constant on active slots, those with
\(\lambda_i\ne0\). If \(\gamma>p\), its full pin-scale
boundedness input follows from the [three-derivative bound](A_STRICT_DEFORM_MEETING.md).
Thus there must be one omitted slot \(o\), with \(\lambda_o=0\)
and growth different from the common active growth. Write
\(\Delta=w_i-w_o\ne0\) for active \(i\) and
\(\mu_*=\mu_1\) if \(w_o>w_i\), \(\mu_*=\mu_n\) otherwise.
Then \(H=-\Delta\mu_*\), and the gap \(\alpha=|\Delta|\)
is at least \(n/2\) by marking at greater or equal height,
as in [the minor exchange](A_STRICT_DEFORM_HEIGHT.md), §3.

Keep the **error order** of that exchange in §1 at displacement
scale \(C\). Let \(m_0\) be \(1\) or \(n-1\) according to which
side of the cut has higher growth, and \(d_{m_0}^\mu\) the
corresponding Dynkin label. In the numerator every other product
of minors is later than the ordered split by at least
\((1+d_{m_0}^\mu)\alpha-(n-2)C\). This same bound applies to
the error of the sum of logarithmic derivatives on the high
side relative to the ordered exponent sum. In the denominator
each cross factor has error of order at least \(\alpha\) and
the internal contributions are exact. Taking the complementary
sum if \(o\) is on the low side gives
\[
    \nu\!\left(\frac{G_o(\epsilon^C X)}{g(\epsilon^C X)}
                                 -\mu_*\right)\ge
    \min(\alpha,(1+d_{m_0}^\mu)\alpha-(n-2)C)>2 .
\]
The strict inequality uses \(C<1\) and \(d_{m_0}^\mu\ge1\).
The order here is the quotient valuation at generic \(X\).
The scalar \(g(\epsilon^C X)\) is bounded by integrating its
bounded scaled gradient and using the bounded constant.
Thus its product with the displayed error has all coefficients
of order greater than two. Specialize that product to zero to get
\[
                   G_o(0)=\mu_*g(0)+o(\epsilon).
\]
Since \(Y_o\) is nonconstant by curvature and \(\lambda_o=0\),
the prescribed target forces \(\gamma=1\) and
\(\Gamma=[\epsilon]g(0)=Y_o/\mu_*\).

In particular \(\gamma>p\). The recentered weighted proof in
§5 above applies equally to an ordinary angular derivation
\(\partial\) at fixed \(\epsilon\), replacing \(W\) by
\(-\partial\log s\) **without division by any power**.
Here are the checks. Recenter by a generic constant displacement
at scale \(p+\eta\), \(0<\eta<\min(p,1-p)\). The recentered
scalar has order \(p+\eta\), so \(u\) there is a unit.
The weight has bounded entries, constant in residue on each
maximal pin cluster, and is unchanged by the constant
displacement. Differentiating either evaluation matrix by
\(\partial\) gives the same order gain \(p+\eta>2\eta\)
in its commutator, with no derivative of the scale factor.
All remaining estimates involve only the three Taylor degrees,
the full boundedness at \(p\), and the same gain for the
diagonal expressions with the first and second powers of the
weight. The variance conclusion therefore shows that each
angular velocity has constant residue on active slots.
After centering, this residue is a multiple of \(w\).
Independence of \(w\) from the angular residues forces
\(\partial\log s=o(1)\) for every such derivative.

Differentiating the radial scalar identity as in the
[geometric audit](A_STRICT_ALTERNATE_REVIEW.md) now gives
\[
  A\partial g(0)=\dot G(0)\cdot\partial\log s+
                            W\cdot\partial G(0),\qquad
  A\partial\Gamma=-\Delta\,\partial Y_o .
\]
Take a derivative moving \(Y_o\). Since
\(\Gamma=Y_o/\mu_*\), it follows that
\(A=-\Delta\mu_*=H\), a contradiction.

## Applying the test at every earlier order

Let the first nonconstant gradient order at scale \(C\) be
\(a<C\). Use the [earlier pin argument](A_STRICT_ALTERNATE_PINS.md),
§1, through its estimate \(\delta=C-p\le a\le2\delta\)
and \(0<p<C\). This part allows one omitted weight entry.
In particular the displaced gradient is bounded at \(C\).
For \(0<\gamma\le p\) the [chord proof](A_STRICT_ALTERNATE_CHORDS.md),
§4, gives exactly the forbidden jet.

Let \(\gamma>p\), put \(\eta=1-C\),
\(m=\min(C,2\delta,a+\eta)\) and
\[
         V(X)=\epsilon^{-C}\big(g(\epsilon^C X)-g(0)\big)-L.
\]
The remainder of §1 of the earlier pin argument also applies
with one omitted entry. Every term below \(m\) is a multiple
of \(L^2\). If \(2\delta<\min(C,a+\eta)\), its term at
\(2\delta\) has the same square factor and degree at most
three by the differentiated drift and harmonicity. Regrading
the quadratic and cubic coefficients gives the forbidden
jet at \(p\).

Otherwise \(m=\min(C,a+\eta)\le2\delta\), with
\(a<m\). Only the degree bound three at order \(m\)
is needed before §4 of the earlier pin proof. Put
\(b=C-m/2\ge p\). The first three positive degrees at
scale \(b\) of the normalized scalar difference are bounded.
Indeed the quadratic and cubic have orders at least
\(a-m/2\) and \(m-2(m/2)\) respectively.

* If \(\gamma>b\), the [three-derivative proof](A_STRICT_DEFORM_MEETING.md)
  applies with \(b\) as an upper bound for the maximal pin
  order. Its first-meeting argument at displacements of order
  \(b+\eta'\), \(\eta'>0\), needs only that reference
  entries there cost at least \(\eta'\). This follows from
  \(b\ge p\). It gives boundedness of \(G(\epsilon^b X)\)
  in every degree. Returning to scale \(C\), each degree
  \(i\ge4\) of \(V\) therefore has order at least
  \((i-1)m/2>m\).
* If \(p<\gamma\le b\), use the first paragraph of
  [the omitted-coordinate calculation](A_STRICT_OMITTED.md),
  §2, with or without the omitted slot. Here
  \(m/2\le t=C-\gamma<\delta\le m\).
  Active pairs cost \(2t\), all triangles cost at least
  \(t+m\), and every longer simple cycle has an active
  chord on which to split. Hence each such cycle and
  every product of shorter cycles in degree at least four
  cost strictly more than \(t+m\). Reference determinant
  terms of degree \(i\) cost at least \(i\delta\), so
  dividing out that determinant preserves the bound.

The first angular reaction in §4 of the earlier pin proof
now applies with no restriction on individual weight entries.
In particular when \(C+\theta<1\) the slope there is nonzero
since \(m=C\), and at equality its zero-slope argument also
applies. This excludes all earlier variations, including
\(\gamma=\infty\). The case \(a=C\) uses the separate
[sign and quartic comparison](A_STRICT_SIGN_CYCLES.md).
