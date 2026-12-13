# Independent check of the arbitrary integer tail signs argument

I checked [the mixed-plane proof](INTEGER_MIXED_PLANE.md) from the odd residue field to the final drift obstruction. I found no gap. Below is also a direct determinant derivation of the radial identity that verifies the coefficient of **each** pin block and a shorter way through the last order comparison.

The result is parity of the generic critical count and of the meridian on effective deck orbits. Extra inverses of even total degree are allowed by the argument. The permutation inference in B and C still uses the separate lower bound where known.

## The field and the sheet

The choice of \(\mathbb R((\epsilon))\) as bottom field is significant. The initial plane fold is rational over it, by the invertible first-order equations, integer exponents and the positive-tail coefficient. Ordinary folding gives a local critical section over every transverse formal parameter at once. Each nontrivial symmetry orbit of other field factors has even size. A parity failure in either count therefore leaves a stable odd-degree factor, since the section has both degree and ramification weight one. At each residue step the extension degree stays odd by completeness and residue characteristic zero. The last extension of \(\mathbb R((\epsilon))\) embeds in a real closure and has residue field \(\mathbb R\). Its order group has odd denominator. No assumption that every conjugate is real is needed.

At escape the order vector pairs to zero with the reduced finite target. This is the constant term of a log derivative of the scalar. In a central translation quotient the vector is unaffected by root-of-unity choices, so symmetry would force a planar vector. Its perpendicularity would survive all the way down to the prescribed planar target, impossible. For twisted inverse pairs a nonsplit quadratic lift would have equal and opposite orders by uniqueness of the extended valuation. Thus a genuine exchange of nonzero orientations must occur on split lifts. A symmetry making such an exchange sends the first vector letter \(x\) to \(-1/x\) in the semilinear field action. This identity forces \(x\) to remain a unit at every later step. On the final odd residue extension that symmetry acts trivially by the fixed-field degree theorem. Reduction gives \(x^2=-1\), impossible. This rules out escape throughout the flag.

At the end, the same equation excludes exchange on real lifts of interior pairs, and a non-real conjugate exchange would give \(|x|^2=-1\). In a common-negation quotient the first letter precludes fixing only up to common negation under the tail inversions. Thus the tail letters are signs. Picking the representative with a specified first tail sign where needed gives an actual lift over the odd field, so an even denominator is unavailable even in the quotient cases.

The branch equation \(\mathcal L\) is defined by the specified smooth full sheet. At a general point of any contributing critical divisor its pullback vanishes to order at least two, hence its differential vanishes and its Hessian has rank at most one. The entries use only the conormal and second derivatives of the target graph, regular formal series in the chosen independent coordinates. The same identities specialize on unit torus points even if the competing limit is not itself a fold. This avoids any assumption that each transverse block is invertible. Conversely, landing on an ordinary fold with invertible critical projection fixes the critical inverse of these independent coordinates uniquely by implicit lifting back up the flag. Such a point must have the same full critical graph to contribute.

## Start of the plane comparison

The leading scalar at the positive-tail vertex is the tail character. In the first \(w\)-layer (the \(1/y\) layer) the standard tail character multiplies it. At the positive pin the latter has zero first moment and positive second moment. Consequently the first correction to the tail Hessian has relative multiplier \(1+\eta\) with \(\eta>0\). Substituting the two first-order kernel equations gives the coefficient
\(-[1+(a+b)\eta]/(2a+b-1)\)
of \(\epsilon\) in \(D_v h/h\). In particular the tail curvature coefficient has the exact order claimed. The plane graph curvature is bounded by \(O(\epsilon/U)\) by dividing the derivative of the normal slope by that of the pole-sized plane coordinate. There is no higher-dimensional symmetry assumption needed for a singleton tail block.

At competing signs, linear dependence of the pinned rows really would make all plane outputs zero. For independent rows the two kernel pivot frequencies differ by at least two. After division by \(B\), the two polynomial degrees are \(E_i-\rho_2,E_j-\rho_2\). The top divided difference is a diagonal string, including when the smaller degree is zero. Hence its zeros away from the endpoints are simple. At height equality the two order bounds force the original pivots and both original orders. The first-layer magnitude comparison uses
\(\left|C_{\rm tail}D_{\rm tail}^{a+b}\right|\).
Mixed signs lose strictly on the second factor regardless of equality on the character magnitude. A common negative tail in B loses there too. The comparison with the positive tail then uses the simultaneous negation or the deck identification when available.

I also checked the odd D exception with odd coordinate sum and nonzero last entry. The sine alternant contributes the product of the \(k\) distinct tail log displacements first. Its leading coefficient is nonzero because the signed shifted tail entries are nonzero, from the odd Vandermonde rows versus the even ones in the denominator. Across the two local critical graphs the direct difference in that degree contributes \(2D_vT_*\), and keeping the independent tail outputs fixed contributes \(-2k T_*D_v h/h\), before the common coordinate factors. Indeed the lift of the \(i\)-th output changes by a term of degree \(k-1\), multiplying its linear mixed entry, while the normal kills the planar displacement. This still works for \(k=3\). Stationarity in the remaining free source coordinate removes any same-degree effect from changing the critical section. The multiplier is nonzero by the positive \(\eta\) computation and \(k>1\). Thus agreement on the plane does not give agreement of the ambient sheet.

## Independent check of both drift and row constants

For either alternant form the pinned numerator or denominator matrix \(M\) with the two free evaluations and all the pinned derivative rows. Use exactly the derivative normalization of the paper, including one constant phase per sign where required. Let \(E\) be the frequency list for that matrix. Right multiplication by the diagonal matrix of \(E_j^2\)

* differentiates each free evaluation twice in its own logarithm,
* shifts a pinned row to the next row of that same sign, with no coefficient.

Differentiate the determinant under the infinitesimal column operation. Its derivative is \(\sum E_j^2\) times the determinant by multiplicativity. In the row expansion only the last pinned row of each block survives among the shifted pinned rows, since every earlier shift repeats a row. If \(I_\sigma(M)\) denotes this last-row replacement ratio, then
\[
   \sum E_j^2 =
     \frac{(\partial_1^2+\partial_2^2)\det M}{\det M}
                      +\sum_\sigma I_\sigma(M).
\]
In type D the additional sine part is zero with the tail pinned, including through two tail derivatives since it is odd in each of at least three distinct tail displacements. The argument uses the surviving cosine determinant there.

To compare numerator and denominator, release one pin from a block of size \(m\) with parity \(\eta_\sigma\in\{0,1\}\). The first free Taylor coefficient surviving the other pinned rows has derivative order \(l=2(m-1)+\eta_\sigma\). The next order \(l+2\) is the shifted row. Thus
\[
  I_\sigma(\text{numerator})-I_\sigma(\text{denominator})
       =\frac{(l+1)(l+2)}2\,\frac{T_\sigma}{P}.
\]
The coefficient is \(m(2m-1)\) for even rows and \(m(2m+1)\) for odd rows. This is exactly the asserted \(M_\sigma\) in each case, including different block coefficients for the two B signs. Subtracting the trace identities gives equation (12) directly by the quotient derivative rule. In particular the differentiated sum of block squares uses positive coefficients and a **common** scalar. No cancellation between the two real squared terms is possible.

In the denominator the only free-letter dependence of the relative correction at the released pin is
\(-\sigma/(X-2\sigma)-\sigma/(Y-2\sigma)\),
from the two free Vandermonde factors. Its derivative along the normalized conormal therefore has nonzero limit at finite \(y_0\ne\pm1\). For the numerator one may check the signs in the three-column determinant directly. If the last shifted row in the columns \(f,g,h_\sigma\) is \((a_\sigma,b_\sigma,c)\), expansion gives
\[
       c W + (a_\sigma g(x)-b_\sigma f(x))h_\sigma(y)
                   -h_\sigma(x)(a_\sigma g(y)-b_\sigma f(y)).
\]
This fixes the relative sign independently of the ordering of the pinned rows.

## Audit of the excess-height estimates

After radial escape the two plane outputs have the same pole and nonzero limiting ratio. Differentiating the scalar along the arc gives the claimed scalar pole since the log velocity of the finite angular letter tends to zero. Each Hessian row is determined by its evaluation along that velocity and its exact zero on the moving normal. These give the leading rank-one plane matrix, hence the bounds on the bracket and its first two angular derivatives. If \(L\) also vanished, multiplying those derivative bounds by \(u,u^2\) would force equality of the first and second falling-factorial ratios of distinct positive orders. This is impossible. Consequently \(L\) is a unit, \(m\ge3\), \(u^{m-2}=O(\tau^\delta)\) and the nonzero limiting log slope excludes both pins.

For the next comparison the slope is analytic in \(\tau,u,u^{m-1}/\tau^\delta\) after canceling the common prefactor. Terms of \(\tau\)-order at least one are negligible at the required slope order less than \(1/3\), even under \(uD_2\) and \(D_1\). In (8) the leading coefficients after applying \(uD_v\) are the original ones times \(\ell,m-1\). The two demands, exact slope change and zero normal derivative, force the asserted balance and \(\operatorname{ord}_\epsilon u=1/\ell\). Thus \(\ell\) is odd. The second angular derivative has nonzero leading multiplier proportional to \(\ell(\ell-(m-1))\). This gives order \(u^{\ell-2}\) after the scalar division even at \(\ell=1\). The plane graph term is only \(O(\epsilon)\), so that Hessian block of the pullback really is nonzero. Vanishing mixed blocks and rank at most one now force all the individual transverse equations (11).

By the positive row coefficients just checked and differentiation of the trace identity, the bound on each \(t_\sigma\) is \(O(|\tau|^{-\beta})\) for \(\ell=1\), even \(O(|\tau|^{-\beta/2})\) for \(\ell\ge3\). Hence \(D_v t_\sigma=O(|t_\sigma|)\), and it tends to zero for bounded \(t_\sigma\). The largest frequency in \(h_\sigma\) avoids both pivots by construction. For \(b_\sigma\ne0\) the second numerator term has order \(\zeta=E_j-E_*\), and its derivative cannot be larger in magnitude order. A negative \(\zeta\) would be at most \(-2\), forcing cancellation. The other term would then contain a positive angular vanishing order, since \(E_*\ne E_i\). Its derivative loses \(q\) in order and cannot be canceled. Thus \(\zeta>0\). The first-term angular order must still be positive by the size bound. Its derivative rules out a negative first-term order. The bounded case now needs its derivative to compensate the nonzero denominator drift derivative exactly in order. This gives \(H_*=m-\ell\), as claimed.

One shortcut at the final step uses the second identity of (14) immediately. Its left side has exact order \(m-2\), and every nonzero summand on the right has order \(m-\ell\). This excludes \(\ell=1\) directly. If only one summand were present it would force \(\ell=2\), also excluded. Hence both signs have nonzero \(b_\sigma\), all the transverse ratios are bounded and \(\ell\ge3\). In the differentiated drift equation the second derivative terms of \(K_v/P\) in the sense of (10), with \(P\) dividing **after** differentiation, now tend to zero. The limit leaves \(e D_2R=0\). The first identity of (14) and the high orders \(m-\ell=1+\delta/q>2\) make \(D_2^2 f/f\) constant through first order. Since the log slope of \(L\) is constant through order two, this gives \(D_2^2 R=0\) as well. That double vanishing is impossible for the positive mixed drift
\(A_0\coth(s/2)+B_0\tanh(s/2)\)
at real \(s\ne0\).

The [exact determinant checks](tools/check_integer_mixed_plane.py) in the main note are useful controls. The row trace derivation above does not rely on their sampled frequencies or pinned multiplicities.

