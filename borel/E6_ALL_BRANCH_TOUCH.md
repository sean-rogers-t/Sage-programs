# E6 retained-face and consecutive-leaf audit

This is an internal check of [the incident-edge proof](E6_ALL_TOUCH.md)
and [the consecutive-leaf proof](E6_ALL_BRIDGE.md), using their
notation and equation numbers. Its scope is the displacement,
the pencil at simultaneous arrivals, the second-order obstruction
for a final pair of letters and the reduction across the two
consecutive free nodes. The characteristic-zero arguments below use
the Weyl character formula and the spectral lemmas already cited
in those notes. The new [full numerator checker](tools/check_e6_all_branch_touch.py)
is an independent finite control. No all-label inference relies
on sampling over a finite field.

## Displacements and simultaneous increments

For the Weyl numerator, take minimal representatives of the **left**
cosets by the Weyl group on the retained diagram \(B\) and the
residual angular diagram. If \(w=s_{i_1}\cdots s_{i_l}\) is such a
representative, the deficit is
\[
 \sum_{k=1}^l P_{i_k}\,s_{i_1}\cdots s_{i_{k-1}}\alpha_{i_k}.
\]
Each positive root here meets an exterior active node, since \(w^{-1}\)
takes all retained positive roots to positive roots. A required
active node must occur in the word. Consequently each required
node costs at least its own shifted label in total active degree.
At the sum of those labels there can be no other reflections and
the active set must be independent. Indeed a first interaction
of adjacent reflections would produce a root meeting two active
nodes in this expansion. The remaining sum over the left coset
gives shifted retained characters.

For displacement on a path, setting any intervening active letter
to zero disconnects the terminal letter in the implicit equation.
At minimal cost, divide by the independent-set sum omitting the
first active position. For ordinary consecutive positions the
resulting continued fraction gives coefficient one on the path
product. For a shared A1 the two active endpoints can both
occur. If the first has shifted label \(t\) and the second \(u\),
summing the common angular subsystem once gives \(h_{t+u}\)
in the numerator, with opposite sign in the displacement to the
implicit product \(h_t h_u\). This verifies the subtraction in §4.
Private factors at the first endpoint multiply both terms.
Different children with equal costs cannot add an off-diagonal
term at the arrival cost. Their union would require both terminal
deficits on top of their common previous path. The shared angular
variable contributes to the first pencil and has already been
eliminated at the children's scale.

For (9), one additional active degree allows at most one additional
reflection, at a retained node with shifted label one. Its
transformed root must meet just the terminal node in the active
diagram. In the minimal word it has to be adjacent to this node
and come to its right. Its possible places are the private tail
and the inactive predecessor in \(B\). The latter contributes
\(z_l f_{B,+(t+1)\omega_l-\alpha_l}/B_*\), since reflection at
\(l\) precedes the terminal reflection in time. The former gives
the shifted tail partition \((t,1)\). If a prior active occurs
then no retained predecessor is available. Implicit products
repeating the final position start in degree \(2t\). This also
explains why the altered earlier coefficient in (9) really does
need both the \(C'\) and the \(E\) terms for an inactive predecessor.

## Tangential pivot and second-order comparison

Here is a check on the height correction at arbitrary \(w=f\).
Use the log \(x\)-direction \(e\) and the frame tangent to
\(f=w\). Write \(b=\partial f\), \(g=D\log b\),
\(v=a_{\rm ang}+a_i DX\), with \(D\) tangent log differentiation.
The log Hessian of the character divided by its highest monomial
has blocks
\[
 A=\partial^2 f-2a_i b+a_i^2 w,\quad
 bg+(-b+a_i w)v,\quad -bD^2 X+w vv^t .
\]
Shear the tangent vectors by \(\eta w v\,e\) with
\(1+2\eta(-b+a_i w)+\eta^2w A=0\), taking the branch
\(\eta(0)=1/(2b(0))\). On the exact mixed hyperplane,
\(v=bg/(b-a_i w-\eta w A)\) as covectors. The lower form there
equals
\[
 -bD^2 X+\frac{2\eta w b^2}{b-a_i w-\eta w A}\,gg^t .
\]
Since \(X_w=1/b\), the \(gg^t\) term cancels the corresponding
part of \(-bD^2 X\) to first order, leaving
\(-bD^2 X_0+wD^2\log b(0)+O(w^2)\).
The latter expression before restriction involves only derivatives
of \(X\) and \(b\) in its exterior indices. Thus a remainder with
a free exterior index vanishes at zero exterior letters. In
particular there is no uncharged \(w^2\) contribution even at
cost two. At \(w=\epsilon^{s-1}Z\), an index of cost at least
\(s\) has all mixed orders at least \(s\). A prior pivot at cost
\(s'<s\) can only change that block at order \(2s-s'>s\).
The mixed pivot at order zero and the retained tangential block
satisfy the stronger bound \(2s\). This recovers (6) for a whole
simultaneous block using the **sum** of its arriving contributions.

For a final odd pair \(p,q\) of shifted label \(t\), take
\(p=\tau,\ q=-\tau\) in the directions, and continue the spectral
parameter at degree \(t-1\) in \(\tau\). If \(s'=s-1\), a prior
pivot can contribute in order \(s+1\), but the factors on both
sides then have final degree \(t\). Thus it does not affect the
coefficient of \(\tau^{t+1}\). Higher terms in \(w\) with a free
final index start at \(2s-1>s+1\) for \(s\ge3\). On the adjusted
perpendicular \((a-\epsilon Lq,-a+\epsilon Lp)\), set
\(\tau=1\) after retaining this homogeneous part. Differentiating
\(\sum_{k=0}^t (-1)^{t-k}\exp((2k-t)u)\) gives first and third
moments \(t+1\) and \((t+1)((t+1)^2-3)\). The even second moment
in degree \(m\) is \(m(m+2)\). The resulting corrections are
\[
 \begin{split}
 N_1&=2aLCt(t+1)+a^2 C'(t^2-1)-a^2 E(t+1)(t+3),\\
 D_1&=8a^2g_2+4aL^2,\qquad
 R_0=C(t+1)((t+1)^2-3)/(2L).
 \end{split}
\]
The required vanishing is \(N_1-R_0D_1=0\), exactly (10).
This tests the order where leaving out the height adjustment or
the inactive predecessor would change the answer.

## Angular and consecutive-leaf tests

With two private chains, specializing the private A1 to its
identity keeps the allowed coefficient units. The scalar branch
with pole \(h_t(V)/h_1(V)\) cannot be part of *any* monic
selection, even if another branch has a compensating pole in the
trace. A root of a monic polynomial over a discrete valuation
ring must have nonnegative valuation. The centered three-letter
contrast test still has the full local variables needed for
irreducibility. The two independent trace-free directions and
the spectral parameter give the three diagonal variables by an
invertible linear change. For the shared A1, eliminate the child
kernel of projection to the parent variables. The child-only
quadratic form is scaled by \(\tau\) as a whole, so its Schur
complement is still linear in \(\tau\). It is positive semidefinite
at positive data. Its only possible remaining kernel is a private
angular line, which fails the first mixed derivative test by the
factor \(t\) in §4. Distinct child arrival costs only affect the
later pencil, as the order comparison above shows.

For a free consecutive pair 1 and 3 at a shared root, the A2
numerator with shifted labels \(N,P_3\) vanishes identically
on \(x=\zeta\). At \(y=0\) this is the simple edge root. After
removing its linear factor the \(yy\) entry of the log Hessian
starts with \(y(1+x)\), so the stripped leading determinant has
exact order \(1+3=4\) in \(x-\zeta\) and no other local component.
Angular variables are disjoint from both free nodes. The parabolic
Weyl element carrying \(\alpha_1\) to \(\alpha_3\) transfers the
edge obstruction to 3 by Weyl invariance of the centered product.
For an unshared root the first arrival has no private angles.
At angular identity the mixed angular derivatives vanish and
the single-arrival reciprocal denominator has at least one
independent later mass. This specialization is allowed by the
edge-unit argument. Subsequent simultaneous displacements in
134, 1346 and 12346 have the common nonzero first-path multiplier
and give precisely the two angular tests above. The diagram
involution gives the reverse-end cases.

## Independent full-determinant control

Run from this directory with either Python and NumPy, or

~~~sh
sage -python tools/check_e6_all_branch_touch.py
~~~

The script constructs all 51,840 differences
\(D_w=C^{-1}(I-w)\) using the simple reflections, with \(C\)
the Cartan matrix here. It forms the signed Weyl numerator
\(A\) with exponents \(D_w(P_j)_j\) and denominator \(R\)
with exponents \(D_w{\bf1}\). It works on the original simple
roots, without replacing any tail by independent letters. To
extract the prescribed path monomials, each nonzero exterior
exponent is at least the respective shifted label, so neither
that label nor its successor can split into two positive
exponents. A square-zero algebra per exponent therefore computes
these implicit displacement coefficients directly from \(A=0\).

For the full Hessian control solve \(A=wR\) in powers of
\(\epsilon\) at each scale for several values of \(Z\). All
log derivatives below are taken on the original six roots before
substitution. With \(B=DA-wDR\), \(V=DR+Ra\), use the actual
six by six matrix
\[
 R(D^2 A-wD^2 R)-BV^t-VB^t+wR^2 aa^t .
\]
This is the character Hessian divided by the highest monomial
and multiplied by \(R^2\). Compute its determinant by subsets
of columns, so no Hessian pivot is used on this side. For
exterior costs \(s_j\), the predicted initial order at scale
\(s\) is \(\sum_j\min(s,s_j)-s\). The script checks vanishing
below that order and proportionality at that order to the
predicted bordered pencil across the sampled spectral parameters.
On an odd terminal pair it then interpolates the next determinant
coefficient in \(\tau\) on \(p=\tau,\ q=-\tau\) and compares the
term of degree \(t+1\) with \(B_*(N_1-R_0D_1)\) using the same
unit after removing \(R(0)^{12}\).

The samples use \(\mathbb F_{10009}\) and five shifted-label
assignments per marked configuration. The first three use
\((N,t)=(3,2),(3,3),(4,5)\) with common exterior label \(t\).
The last two vary labels with depth and at a shared child.
For the retained face the test uses a simple zero with denominator
nonzero in the finite field. It need not belong to a particular
analytic branch of the complex moving root. Fixed seeds give
nondegenerate data. No test of a simple zero here certifies
nonvanishing for all complex parameters.

| Comparison | Count |
| --- | ---: |
| Incident cases, 100 marked positions times five assignments | 500 |
| Consecutive free nodes, shared root checked in both directions on A2 | 6 |
| Consecutive free nodes, unshared root | 24 |
| Minimal path coefficients | 1,142 |
| Of these, shared-angle corrections | 56 |
| Pair corrections, with and without the inactive predecessor | 100 + 50 |
| Full leading Hessian pencils | 829 |
| Of these, simultaneous arrivals of distinct active positions | 262 |
| Of these simultaneous arrivals, unequal final shifted labels | 16 |
| Scales separating the two children at a shared A1 | 32 |
| Next-order odd-pair determinant comparisons | 20 |

All comparisons passed. I found no missing simultaneous or
consecutive-leaf correction in these arguments. This audit does
not test the other free-node patterns, the complementary width
sieve or the passage from a divisor to group monodromy.
